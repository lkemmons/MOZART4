
      module mo_mpi

#if defined (USE_MPI)
#if defined (SGI) || defined(IBM)
      use mpi
#endif
#endif

      implicit none

#if defined (USE_MPI) && !defined (SGI) && !defined(IBM)
#include <mpif.h>
#endif

      integer :: thisnode, maxnodes, latspnode, base_lat, mpi_comm_comp, gather_node
#ifdef USE_MPI
      integer :: slab, region, xregion, yslab, yregion
      integer, dimension(8) :: &
                 sreq, rreq, persist_send, persist_recv
      integer, dimension(mpi_status_size,2) :: &
                 status
#endif
      logical :: masternode                          ! master node ?
      logical :: lastnode                            ! last node ?
      logical :: interiornode                        ! interior node ?
      logical :: io_node                             ! i/o node ?
      logical :: comp_node                           ! compute node ?
      logical :: ded_io_node                         ! dedicated i/o node ?

      end module mo_mpi

