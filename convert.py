"""Generate scalar WOMBAT ecosystem substeps from a local GFDL checkout."""

import argparse
import ast
import hashlib
import re
from pathlib import Path


def statements(lines, start=1):
    """Join free-form continuations and retain the first physical line number."""
    pending = ""
    for number, raw in enumerate(lines, start):
        code = raw.partition("!")[0].strip()
        if not code:
            continue
        if not pending:
            first = number
        pending += code.lstrip("&").rstrip("&")
        if code.endswith("&"):
            continue
        for part in pending.split(";"):
            if part.strip():
                yield first, part.strip()
        pending = ""
    if pending:
        raise ValueError(f"Unfinished continuation on line {first}")


def routine(lines, name):
    start = next(i for i, s in enumerate(lines)
                 if re.match(rf"\s*subroutine\s+{name}\b", s, re.I))
    end = next(i for i in range(start + 1, len(lines))
               if re.match(r"\s*end\s*subroutine\b", lines[i], re.I))
    return statements(lines[start:end], start + 1)


def expression(code):
    code = code.lower()
    for old, new in {".true.": "True", ".false.": "False", ".not.": " not ",
                     ".and.": " and ", ".or.": " or ", "/=": "!="}.items():
        code = code.replace(old, new)
    code = re.sub(r"(?<=\d)d([+-]?\d+)\b", r"e\1", code)
    code = re.sub(r"\(\s*i\s*,\s*j\s*(?:,\s*k\s*(?:,\s*tau\s*)?)?\)", "", code)
    # A local fescaven and the field wombat%fescaven can coexist.
    code = code.replace("wombat%p_", "tr_").replace("wombat%", "w_")
    return code.strip()


def registrations(lines):
    params = {}
    for number, code in routine(lines, "user_add_params"):
        if re.match(r"call\s+g_tracer_add_param\b", code, re.I):
            match = re.fullmatch(
                r"call\s+g_tracer_add_param\s*\(\s*'(\w+)'\s*,\s*wombat%(\w+)\s*,\s*(.+)\)",
                code, re.I)
            if not match:
                raise ValueError(f"Unsupported parameter at {number}: {code}")
            key, field, value = match.groups()
            params["w_" + field.lower()] = (key, expression(value))

    for line in lines:
        switch = re.match(r"\s*logical\s*::\s*(do_\w+)\s*=\s*(\.\w+\.)", line, re.I)
        if switch:
            name, value = switch.groups()
            params[name.lower()] = (name, expression(value))

    tracers, optional, sediments = [], [], []
    for number, code in routine(lines, "user_add_tracers"):
        if not re.match(r"call\s+g_tracer_add\s*\(", code, re.I):
            continue
        name = re.search(r"\bname\s*=\s*'(\w+)'", code, re.I)[1]
        if name.endswith("_sediment"):
            sediments.append(name)
        elif re.search(r"\bprog\s*=\s*\.false\.", code, re.I):
            continue
        elif "do_tracer_" + name in params:
            optional.append(name)
        else:
            tracers.append(name)
    return params, tracers, optional, sediments


def ecosystem(lines):
    """Select the inside of the spatial loop before the mass budget checks."""
    outer = next(i for i, s in enumerate(lines)
                 if re.match(r"\s*do\s+tn\s*=\s*1,\s*ts_npzd", s, re.I))
    start = next(i for i in range(outer, len(lines))
                 if re.search(r";\s*do\s+i\s*=\s*isc", lines[i], re.I)) + 1
    end = next(i for i in range(start, len(lines))
               if "check for conservation of mass by" in lines[i].lower())
    return statements(lines[start:end], start + 1)


def translate(lines):
    depth = 0
    body = []
    for number, raw in ecosystem(lines):
        code = expression(raw)
        if re.fullmatch(r"end\s*(if|do)", code):
            depth -= 1
            continue
        if code.startswith("else"):
            depth -= 1
            code = re.sub(r"^else\s*if", "elif", code)
        loop = re.fullmatch(r"do\s+(\w+)\s*=\s*(\d+),\s*(\d+)", code)
        if loop:
            var, lo, hi = loop.groups()
            code = f"for {var} in range({lo}, {int(hi)+1}):"
        elif code == "else":
            code = "else:"
        elif re.match(r"(if|elif)\s*\(", code):
            code = re.sub(r"\)\s*then$", "):", code)
            if not code.endswith(":"):
                code = re.sub(r"\)\s+(\w+\s*=)", r"): \1", code, count=1)
        if depth == 0 and (not body or number - last > 6):
            body.append(f"# Fortran line {number}")
        last = number
        body.append("    " * depth + code)
        if code.endswith(":"):
            depth += 1
    if depth:
        raise ValueError("Unbalanced ecosystem blocks")
    return "\n".join(body)


def tendency_terms(tree):
    """Follow tracer updates back through intermediate calculations."""
    dependencies = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            reads = {n.id for n in ast.walk(node.value) if isinstance(n, ast.Name)}
            for target in node.targets:
                # Include every branch and every use of shared temporaries.
                dependencies.setdefault(target.id, set()).update(reads)

    pending = [name for name in dependencies if name.startswith("tr_")]
    seen = set()
    while pending:
        name = pending.pop()
        if name not in seen:
            seen.add(name)
            pending.extend((dependencies[name] & dependencies.keys()) - seen)
    return {n for n in seen if not n.startswith(("tr_", "w_"))}


def generate(path):
    lines = path.read_text().splitlines()
    params, tracers, optional, sediments = registrations(lines)
    # Collect scalar setup equations that precede the ecosystem loop.
    setup = {}
    initial = {}
    for line in lines:
        if re.match(r"\s*do\s+tn\s*=", line, re.I):
            break
        reset = re.match(r"\s*wombat%(\w+)\(:,:,:\)\s*=\s*([0-9.e+-]+)\s*(?:!.*)?$", line, re.I)
        if reset:
            initial["w_" + reset[1].lower()] = reset[2]
        code = expression(line.partition("!")[0]).split("::")[-1].strip()
        key = code.partition("=")[0].strip()
        if key in {"epsi", "rgas", "mmol_m3_to_mol_kg", "umol_m3_to_mol_kg",
                   "w_phy_mumax", "w_dia_mumax"} and "=" in code:
            setup[key] = code
    body = translate(lines)
    tree = ast.parse("\n".join(setup.values()) + "\n" + body)
    assigned, inputs = set(), set()
    # Variables produced inside the kernel stay local.
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            assigned.update(target.id for target in node.targets)
    reads = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)
             and isinstance(n.ctx, ast.Load)}
    inputs = reads - assigned
    inputs -= {"abs", "min", "max", "range", "exp", "log10", "log", "sqrt", "tanh", "dtsb", "merge", "iter"}
    totals = re.findall(r"^\s*wombat%(\w+)\(i,j,k\)\s*=\s*rdtts\s*\*",
                        "\n".join(lines).lower(), re.M)
    fields = sorted(n for n in assigned if n.startswith("w_"))
    terms = sorted(tendency_terms(tree))
    state = sorted(n for n in inputs | assigned if n.startswith("tr_"))
    env = sorted(inputs - params.keys() - set(state))
    print(f"{path.name} -> {len(params)} parameters and switches, {len(tracers)} tracers")
    out = [f"# Generated from {path.name} by convert.py",
           f"# SHA256 {hashlib.sha256(path.read_bytes()).hexdigest()}",
           "from math import exp, floor, log, log10, nan, sqrt, tanh", "", "params = {"]
    for key, value in params.values():
        out.append(f"    {key!r}: {value},")
    out += ["}", "", "tracers = {"]
    out.extend(f"    {key!r}: 0.0," for key in tracers)
    out += ["}", f"optional_tracers = {optional!r}", f"sediments = {sediments!r}",
            f"required_inputs = {env!r}", "", "",
            "def merge(a, b, mask):", "    return a if mask else b", "", "",
            "def step(tracers, env, params, dt):",
            '    """Advance local reactions with prescribed optical and carbonate fields."""']
    for n in state:
        key = n[3:]
        if key in optional:
            out.append(f"    {n} = tracers[{key!r}] if params['do_tracer_{key}'] else None")
        else:
            out.append(f"    {n} = tracers[{key!r}]")
    for n in env:
        out.append(f"    {n} = env[{n!r}]")
    for n in sorted(inputs & params.keys()):
        out.append(f"    {n} = params[{params[n][0]!r}]")
    out.append("")
    out.extend("    " + line for line in setup.values())
    for name in fields:
        if name in initial and name not in setup:
            out.append(f"    {name} = {initial[name]}")
    out += ["", "    ts_npzd = max(1, floor(dt / params['dt_npzd'] + 0.5))",
            "    dtsb = dt / ts_npzd", "    for tn in range(1, ts_npzd + 1):"]
    # Save the explicit and implicit coefficients before the next tracer
    # reuses their names. These blocks end with a tracer assignment.
    coefficients = set()
    for line in body.splitlines():
        name = line.split("=", 1)[0].strip()
        if name in {"p_expl", "k_loss"}:
            coefficients.add(name)
        if name in state and coefficients:
            for key in sorted(coefficients):
                snapshot = f"{name[3:]}_{key}"
                out.append(f"        {snapshot} = {key}")
                terms.append(snapshot)
            coefficients.clear()
        out.append("        " + line)
    out.append("")
    out.extend(f"    w_{key} = (1.0 / dt) * w_{key}" for key in totals)
    out += ["", "    updated = tracers.copy()"]
    for n in state:
        indent = "    "
        if n[3:] in optional:
            out.append(f"    if params['do_tracer_{n[3:]}']:")
            indent *= 2
        out.append(f"{indent}updated[{n[3:]!r}] = {n}")
    out += ["    values = locals()", "    fields = ("]
    out.extend(f"        {n!r}," for n in fields)
    out += ["    )",
            "    diagnostics = {n[2:]: values[n] for n in fields if n in values}",
            "    # Local intermediates from the last ecosystem substep"]
    out.append("    terms = (")
    out.extend(f"        {name!r}," for name in terms)
    out += ["    )", "    for name in terms:",
            "        key = 'local_' + name if name in diagnostics else name",
            "        diagnostics[key] = values.get(name, nan)"]
    out.append("    return updated, diagnostics")
    source = "\n".join(out) + "\n"
    compile(source, path.name, "exec")
    return source


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, default=Path("wombat0d"))
    args = parser.parse_args()
    folder = args.source
    if (folder / "generic_tracers").is_dir():
        folder /= "generic_tracers"
    modules = {m: generate(folder / f"generic_WOMBAT{m}.F90")
               for m in ("lite", "mid", "full")}
    args.output.mkdir(parents=True, exist_ok=True)
    for name, source in modules.items():
        (args.output / f"{name}.py").write_text(source)
