






      module mo_exp_prod_loss

      contains

      subroutine exp_prod_loss( prod, loss, y, rxt, het_rates )

      use chem_mods, only : clscnt1, rxntot, hetcnt
      use mo_grid, only : pcnstm1

      implicit none

!--------------------------------------------------------------------
! ... Dummy args
!--------------------------------------------------------------------
      real, dimension(:,:), intent(out) :: &
            prod, &
            loss
      real, intent(in) :: y(:,:)
      real, intent(in) :: rxt(:,:)
      real, intent(in) :: het_rates(:,:)


!--------------------------------------------------------------------
! ... Loss and production for Explicit method
!--------------------------------------------------------------------

      loss(:,1) = (rxt(:,70)* y(:,3) +rxt(:,69)* y(:,12))* y(:,15)
      prod(:,1) = 0.
      loss(:,2) = ((rxt(:,54) +rxt(:,55))* y(:,3) + rxt(:,4))* y(:,4)
      prod(:,2) = 0.
      loss(:,3) = (rxt(:,78)* y(:,12))* y(:,16)
      prod(:,3) = 0.
      loss(:,4) = ( + rxt(:,189))* y(:,93)
      prod(:,4) = 0.
      loss(:,5) = ( + het_rates(:,15))* y(:,94)
      prod(:,5) =rxt(:,189)*y(:,93)
      loss(:,6) = (rxt(:,43)* y(:,3) +rxt(:,44)* y(:,12))* y(:,11)
      prod(:,6) =.050*rxt(:,70)*y(:,15)*y(:,3)
      loss(:,7) = 0.
      prod(:,7) = 0.
      loss(:,8) = 0.
      prod(:,8) = 0.
      loss(:,9) = 0.
      prod(:,9) = 0.

      end subroutine exp_prod_loss

      end module mo_exp_prod_loss
