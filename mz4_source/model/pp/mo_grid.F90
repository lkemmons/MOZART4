      module mo_grid
!---------------------------------------------------------------------
! ... Basic grid point resolution parameters
!---------------------------------------------------------------------
      implicit none
      save
      integer, parameter :: &
                pcnst = 97 +1, & ! number of advected constituents including cloud water
                pcnstm1 = 97, & ! number of advected constituents excluding cloud water
                plev = 28, & ! number of vertical levels
                plevp = plev+1, & ! plev plus 1
                plevm = plev-1, & ! plev minus 1
                plon = 128, & ! number of longitudes
                plat = 64 ! number of latitudes
      integer, parameter :: &
                pnats = 0 ! number of non-advected trace species
      integer :: nodes ! mpi task count
      integer :: plonl ! longitude tile dimension
      integer :: pplon ! longitude tile count
      integer :: plnplv ! plonl * plev
      end module mo_grid
