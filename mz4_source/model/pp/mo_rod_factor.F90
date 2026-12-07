      module mo_rod_factor
      contains
      subroutine rod_lu_fac( lu )
      use chem_mods, only : rod_nzcnt, clsze
      implicit none
!-----------------------------------------------------------------------
! ... Dummy args
!-----------------------------------------------------------------------
      real, intent(inout) :: lu(rod_nzcnt)
      end subroutine rod_lu_fac
      end module mo_rod_factor
