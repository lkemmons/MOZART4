      module mo_rxt_mod
      private
      public :: rxt_mod
      contains
      subroutine rxt_mod( rate, het_rates, grp_ratios, plnplv )
      use chem_mods, only : rxntot, hetcnt, grpcnt
      implicit none
!---------------------------------------------------------------------------
! ... Dummy arguments
!---------------------------------------------------------------------------
      integer, intent(in) :: plnplv
      real, intent(inout) :: rate(plnplv,rxntot)
      real, intent(inout) :: het_rates(plnplv,hetcnt)
      real, intent(in) :: grp_ratios(plnplv,grpcnt)
      end subroutine rxt_mod
      end module mo_rxt_mod
