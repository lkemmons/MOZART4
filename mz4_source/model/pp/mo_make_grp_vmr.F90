      module mo_make_grp_vmr
      private
      public :: mak_grp_vmr
      contains
      subroutine mak_grp_vmr( vmr, group_ratios, group_vmrs, plonl )
      use mo_grid, only : plev, pcnstm1
      use chem_mods, only : grpcnt
      implicit none
!----------------------------------------------------------------------------
! ... Dummy arguments
!----------------------------------------------------------------------------
      integer, intent(in) :: plonl
      real, intent(in) :: vmr(plonl,plev,pcnstm1)
      real, intent(in) :: group_ratios(plonl,plev,grpcnt)
      real, intent(out) :: group_vmrs(plonl,plev,grpcnt)
!----------------------------------------------------------------------------
! ... Local variables
!----------------------------------------------------------------------------
      integer :: k
      end subroutine mak_grp_vmr
      end module mo_make_grp_vmr
