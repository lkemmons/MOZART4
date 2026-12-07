
      module mo_params

      implicit none

      integer, parameter :: kz = 100                  ! altitudes
      integer, parameter :: kw = 650                  ! wavelengths
!----------------------------------------------------------------------------
! 	... number of weighting functions
!           wavelength dependent
!----------------------------------------------------------------------------
      integer, parameter :: ks = 60
!----------------------------------------------------------------------------
!  	... wavelength and altitude dependent
!----------------------------------------------------------------------------
      integer, parameter :: kj = 70

!----------------------------------------------------------------------------
!  	... number of photorates to use from tuv
!----------------------------------------------------------------------------
      integer, parameter :: tuv_jmax = 31

!----------------------------------------------------------------------------
! 	... delta for adding points at beginning or end of data grids
!----------------------------------------------------------------------------
      real, parameter :: deltax = 1.e-4
      real, parameter :: radius = 6.371e+3           ! radius earth (km)

      real :: largest
      real :: smallest

      end module mo_params
