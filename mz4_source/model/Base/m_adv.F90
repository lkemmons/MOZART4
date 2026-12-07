
      module m_adv

      use mo_grid, only : plat, plev

      implicit none

      save

!-----------------------------------------------------------------------
!	... parameters
!-----------------------------------------------------------------------
      integer, parameter :: j1 = 3
      integer, parameter :: jlim_north = plat - j1 + 1
      integer, parameter :: igd = 0
      integer, parameter :: kord = 7
      real, parameter    :: umax = 200.     ! max xwind (m/s)
      logical, parameter :: zcross = .true.
      logical, parameter :: fill   = .false.

      integer :: j2
      integer :: iord = 6, jord = 6
      integer :: iml, imh
      integer :: jvan, j1vl, j2vl
      integer :: ndt0 = 0
      integer :: js0, jn0
      integer, allocatable   :: jtt(:,:,:)
      integer, allocatable   :: jtn(:,:,:)
      integer, dimension(10) :: jl, ju
      integer, dimension(13) :: jle, jue
      real    :: rcap
      real    :: dtdy, dtdy5
      integer, dimension(plev) :: js, jn, jwrk
      real, dimension(plev)    :: dap, dbk
      real, allocatable        :: dtdx(:), dtdx5(:)
      real, dimension(plat) :: cosp, cose, acosp
      real, allocatable :: mmr(:,:,:,:)            ! ffsl shape
      logical :: do_pressure_fixer = .false.       ! do pressure fixer
      logical :: mfct = .true.                     ! do mass flux correction
      logical :: large_cap = j1 /= 2
      logical :: has_npole                         ! extended node contains north pole
      logical :: has_spole                         ! extended node contains south pole

      end module m_adv
