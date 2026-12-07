






      module mo_rodas_prod_loss

      contains

      subroutine rodas_prod_loss( prod, loss, y, rxt, het_rates )

      use chem_mods, only : clscnt5, rxntot, hetcnt, clsze
      use mo_grid, only : pcnstm1

      implicit none

!--------------------------------------------------------------------
! ... Dummy args
!--------------------------------------------------------------------
      real, dimension(:), intent(out) :: &
            prod, &
            loss
      real, intent(in) :: y(:)
      real, intent(in) :: rxt(:)
      real, intent(in) :: het_rates(:)


      end subroutine rodas_prod_loss

      end module mo_rodas_prod_loss
