module mod_solexacte
    use mod_precision
    implicit none

    public :: T_exacte

    contains

    function T_exacte(T_G, T_D, x, t, D) result(theta)
        real(pr), intent(in) :: T_G, T_D, D, x, t

        real(pr) :: theta
        integer :: n
        theta = x

        do n = 1, 100
            theta = theta + (2.0_pr / (n * pi)) * (-1.0_pr ** n) * exp(-D * (n * pi) ** 2 * t) * sin(n * pi * x)
        end do

        theta = T_G + (T_D - T_G) * theta
    end function T_exacte
    function T1d_axi(t,r,Tinit,Tb,Rmax,D) result(y)

        real(pr), intent(in) :: t, r,Tinit,Tb,Rmax,D
      
        real(pr) :: y
      
        integer :: n
        real(pr), dimension(1:20) :: z, c
      
        !--- zeros de J0
        z = (/ 2.404825558, 5.520078110, 8.653727913, 11.79153444, 14.93091771 &
             & , 18.07106397, 21.21163663, 24.35247153, 27.49347913, 30.63460647 &
             & , 33.77582021, 36.91709835, 40.05842576, 43.19979171, 46.34118837 &
             & , 49.48260990, 52.62405184, 55.76551076, 58.90698393, 62.04846919/)
      
             
        !--- coeff cn
        do n=1,20
           c(n) = 2 * (Tinit - Tb) / ( z(n) * Bessel_JN(1,z(n)) )
        end do
      
        !--- T exacte
        y  = Tb
        do n=1,20
           y = y + c(n) * exp(-z(n)**2 * D/Rmax**2 * t) * Bessel_JN(0,r*z(n)/Rmax)
        end do
      
      end function T1d_axi

      function T_exacte_couronne(r,T_b_ext,T_b_int,R_ext,R_int) result(y)
      real(pr),intent(in)::r
      real(pr)           ::y,ct1,ct2
      real(pr),intent(in)           ::T_b_ext,T_b_int,R_ext,R_int
   

      ct1=(T_b_ext-T_b_int)/log(R_ext/R_int)
      ct2=T_b_ext-ct1*log(R_ext)

      y=ct1*log(r)+ct2




      end function 
end module mod_solexacte
