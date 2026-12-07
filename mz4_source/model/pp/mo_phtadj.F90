      module mo_phtadj
      private
      public :: phtadj
      contains
      subroutine phtadj( p_rate, inv, m, plnplv )
      use chem_mods, only : nfs, phtcnt
      implicit none
!--------------------------------------------------------------------
! ... Dummy arguments
!--------------------------------------------------------------------
      integer, intent(in) :: plnplv
      real, intent(in) :: inv(plnplv,nfs)
      real, intent(in) :: m(plnplv)
      real, intent(inout) :: p_rate(plnplv,phtcnt)
!--------------------------------------------------------------------
! ... Local variables
!--------------------------------------------------------------------
      real :: im(plnplv)
      im(:) = 1. / m(:)
      p_rate(:, 1) = p_rate(:, 1) * inv(:, 3) * im(:)
      end subroutine phtadj
      end module mo_phtadj
