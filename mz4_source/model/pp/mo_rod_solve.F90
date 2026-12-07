      module mo_rod_solve
      contains
      subroutine rod_lu_slv( lu, b )
      use chem_mods, only : rod_nzcnt, clsze, clscnt5
      implicit none
!-----------------------------------------------------------------------
! ... Dummy args
!-----------------------------------------------------------------------
      real, intent(in) :: lu(rod_nzcnt)
      real, intent(inout) :: b(clscnt5)
      end subroutine rod_lu_slv
      end module mo_rod_solve
