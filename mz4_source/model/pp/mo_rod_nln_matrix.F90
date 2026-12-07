      module mo_rod_nln_matrix
      contains
      subroutine rod_nlnmat( mat, y, rxt, lmat, dti )
      use mo_grid, only : pcnstm1
      use chem_mods, only : rxntot, rod_nzcnt
      implicit none
!----------------------------------------------
! ... Dummy args
!----------------------------------------------
      real, intent(in) :: dti
      real, intent(in) :: lmat(rod_nzcnt)
      real, intent(in) :: y(pcnstm1)
      real, intent(in) :: rxt(rxntot)
      real, intent(inout) :: mat(rod_nzcnt)
      end subroutine rod_nlnmat
      end module mo_rod_nln_matrix
