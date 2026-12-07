MODULE Constants
implicit none
integer, PARAMETER :: WP = KIND(1.0d0)                      !Working precision (real*8), corresponding complex type should be complex*16

!integer, PARAMETER :: WP = selected_real_kind(16, 1000)
!integer, PARAMETER :: WP = selected_real_kind(33, 4931)    !Working precision (real*16), replace complex*16 to complex*32 when using this quadruple precision (needed for size parameters x>4e4)

!Fundamental physical contants (CODATA 2014 values)
!http://physics.nist.gov/cuu/Constants/index.html
!http://arxiv.org/pdf/1507.07956
!All constants are in [cgs]
real(WP), parameter :: clight = 2.99792458e10_WP            !Speed of light            [cm s-1]
real(WP), parameter :: hP     = 6.626070040e-27_WP          !Planck constant           [erg s]
real(WP), parameter :: kB     = 1.38064852e-16_WP           !Boltzmann constant        [erg K-1]
real(WP), parameter :: Gg     = 6.67408e-8_WP               !Graviatational constant   [cm3 g-1 s-2]
real(WP), parameter :: ep     = 4.80320425e-10_WP           !Elementary charge         [statC]
real(WP), parameter :: amu    = 1.660539040e-24_WP          !Atomic mass unit          [g]
real(WP), parameter :: mp     = 1.672621898e-24_WP          !Proton mass               [g]
real(WP), parameter :: me     = 9.10938356e-28_WP           !Electron mass             [g]
real(WP), parameter :: eV     = 1.6021766208e-12_WP         !Electron volt             [erg]
real(WP), parameter :: SBc    = 5.670367e-5_WP              !Stefan-Boltzmann constant [erg cm-2 s-1 K-4]

!Astrophysical constants
!IAU 2012 Resolution B2, IAU 2015 Resolution B3
!IAU Style Manual, G. Wilkins (1989). Tab.6.
real(WP), parameter :: AU     = 1.495978707e13_WP           !Astronomical unit         [cm]
real(WP), parameter :: MSun   = 1.988547e33_WP              !Solar mass                [g]
real(WP), parameter :: RSun   = 6.957e10_WP                 !Solar radius              [cm]
real(WP), parameter :: LSun   = 3.828e33_WP                 !Solar luminosity          [cm]
real(WP), parameter :: year   = 3.15576e7_WP                !Julian year               [s]

!Other constants
real(WP), parameter :: pi     = 3.14159265358979e0_WP       !Pi


END MODULE Constants