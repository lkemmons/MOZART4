
      subroutine ENDRUN()
!----------------------------------------------------------------------
!   	... Abort the simulation
!-----------------------------------------------------------------------

#if defined(USE_MPI) && defined(SGI)
      use MPI
#endif

      implicit none

#if defined(USE_MPI) && ! defined(SGI)
#include <mpif.h>
#endif

      integer :: ierr

#ifdef USE_MPI
      call MPI_ABORT( MPI_COMM_WORLD, 234, ierr )
#else
      stop 'Mozart4 Abort'
#endif

      end subroutine ENDRUN
