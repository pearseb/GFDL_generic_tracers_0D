! One-cell interface to ACCESS-NRI/mocsy with GFDL generic tracer defaults.
subroutine mocsy_box(x, y) bind(C, name="mocsy_box")
  use iso_c_binding, only: c_double
  use mocsy_vars, only: vars
  implicit none
  real(c_double), intent(in) :: x(9)
  real(c_double), intent(out) :: y(12)

  call vars(y(1:1), y(2:2), y(3:3), y(4:4), y(5:5), y(6:6), &
            y(7:7), y(8:8), y(9:9), y(10:10), y(11:11), y(12:12), &
            temp=x(1:1), sal=x(2:2), alk=x(3:3), dic=x(4:4), sil=x(5:5), &
            phos=x(6:6), patm=x(7:7), depth=x(8:8), lat=x(9:9), n=1, &
            optCON='mol/kg', optT='Tpot   ', optP='m ', optB='l10', &
            optK1K2='m10', optKf='dg', optGAS='Pinsitu', verbose=.false.)
end subroutine mocsy_box
