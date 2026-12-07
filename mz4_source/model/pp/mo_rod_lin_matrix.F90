      module mo_rod_lin_matrix
      contains
      subroutine rod_linmat( mat, y, rxt, het_rates )
!----------------------------------------------
! ... Linear Matrix entries for Implicit species
!----------------------------------------------
      use mo_grid, only : pcnstm1
      use chem_mods, only : rxntot, hetcnt, rod_nzcnt
      implicit none
!----------------------------------------------
! ... Dummy args
!----------------------------------------------
      real, intent(in) :: y(pcnstm1)
      real, intent(in) :: rxt(rxntot)
      real, intent(in) :: het_rates(hetcnt)
      real, intent(inout) :: mat(rod_nzcnt)
      end subroutine rod_linmat
      end module mo_rod_lin_matrix
