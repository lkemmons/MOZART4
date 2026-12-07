      module mo_indprd
      private
      public :: indprd
      contains
      subroutine indprd( class, prod, y, extfrc, rxt )
      implicit none
!--------------------------------------------------------------------
! ... Dummy arguments
!--------------------------------------------------------------------
      integer, intent(in) :: class
      real, intent(in) :: y(:,:)
      real, intent(in) :: rxt(:,:)
      real, intent(in) :: extfrc(:,:)
      real, intent(inout) :: prod(:,:)
!--------------------------------------------------------------------
! ... "Independent" production for Explicit species
!--------------------------------------------------------------------
      if( class == 1 ) then
         prod(:,1) =.080*rxt(:,106)*y(:,33)*y(:,1)
         prod(:,2) = 0.
         prod(:,3) = (.500*rxt(:,81)*y(:,22) +.560*rxt(:,106)*y(:,33) + &
                 .300*rxt(:,137)*y(:,50) +.050*rxt(:,149)*y(:,53) + &
                 .200*rxt(:,151)*y(:,54))*y(:,1) + (rxt(:,76)*y(:,19) + &
                 rxt(:,123)*y(:,60) +.220*rxt(:,154)*y(:,55) +rxt(:,171)*y(:,61)) &
                 *y(:,7) + (rxt(:,77)*y(:,19) +rxt(:,102)*y(:,72) +rxt(:,122)*y(:,60)) &
                 *y(:,12) + (.220*rxt(:,152)*y(:,5) +.110*rxt(:,156)*y(:,17) + &
                 .220*rxt(:,157)*y(:,31))*y(:,55) + (rxt(:,170)*y(:,5) + &
                 .400*rxt(:,173)*y(:,17) +rxt(:,174)*y(:,31))*y(:,61) + (rxt(:,11) + &
                 rxt(:,12))*y(:,19) +rxt(:,30)*y(:,26) +rxt(:,14)*y(:,30) &
                  +.700*rxt(:,20)*y(:,53) +.670*rxt(:,19)*y(:,54) +rxt(:,25)*y(:,60) &
                  +.450*rxt(:,32)*y(:,71) +2.000*rxt(:,33)*y(:,72) +rxt(:,27)*y(:,77) &
                  + extfrc(:,2)
         prod(:,4) = 0.
         prod(:,5) = 0.
         prod(:,6) =rxt(:,12)*y(:,19)
         prod(:,7) = 0.
         prod(:,8) = + extfrc(:,4)
         prod(:,9) = 0.
!--------------------------------------------------------------------
! ... "Independent" production for Implicit species
!--------------------------------------------------------------------
      else if( class == 4 ) then
         prod(:,83) = 0.
         prod(:,25) =rxt(:,4)*y(:,4)
         prod(:,52) =2.000*rxt(:,1)
         prod(:,80) = + extfrc(:,1)
         prod(:,81) = 0.
         prod(:,82) = 0.
         prod(:,51) = 0.
         prod(:,38) = 0.
         prod(:,26) = 0.
         prod(:,86) = 0.
         prod(:,87) = 0.
         prod(:,21) = 0.
         prod(:,85) = 0.
         prod(:,34) = 0.
         prod(:,72) = 0.
         prod(:,55) = 0.
         prod(:,28) = 0.
         prod(:,36) = 0.
         prod(:,23) = 0.
         prod(:,40) = 0.
         prod(:,45) = 0.
         prod(:,56) = 0.
         prod(:,14) = 0.
         prod(:,64) = 0.
         prod(:,37) = 0.
         prod(:,69) = 0.
         prod(:,88) = 0.
         prod(:,44) = 0.
         prod(:,68) = 0.
         prod(:,15) = 0.
         prod(:,65) = 0.
         prod(:,29) = 0.
         prod(:,61) = 0.
         prod(:,47) = 0.
         prod(:,60) = 0.
         prod(:,70) = 0.
         prod(:,30) = 0.
         prod(:,16) = 0.
         prod(:,31) = 0.
         prod(:,17) = 0.
         prod(:,63) = 0.
         prod(:,58) = 0.
         prod(:,43) = 0.
         prod(:,59) = 0.
         prod(:,32) = 0.
         prod(:,67) = 0.
         prod(:,76) = 0.
         prod(:,53) = 0.
         prod(:,78) = 0.
         prod(:,77) = 0.
         prod(:,79) = 0.
         prod(:,33) = 0.
         prod(:,84) = 0.
         prod(:,39) = 0.
         prod(:,74) = 0.
         prod(:,73) = 0.
         prod(:,75) = 0.
         prod(:,22) = 0.
         prod(:,57) = 0.
         prod(:,71) = 0.
         prod(:,46) = 0.
         prod(:,19) = 0.
         prod(:,20) = 0.
         prod(:,48) = 0.
         prod(:,41) = 0.
         prod(:,24) = 0.
         prod(:,49) = 0.
         prod(:,35) = 0.
         prod(:,50) = 0.
         prod(:,42) = 0.
         prod(:,54) = 0.
         prod(:,62) = 0.
         prod(:,66) = 0.
         prod(:,18) = + extfrc(:,3)
         prod(:,27) = 0.
         prod(:,1) = 0.
         prod(:,13) = 0.
         prod(:,2) = 0.
         prod(:,3) = 0.
         prod(:,4) = 0.
         prod(:,5) = 0.
         prod(:,6) = 0.
         prod(:,7) = 0.
         prod(:,8) = 0.
         prod(:,9) = 0.
         prod(:,10) = 0.
         prod(:,11) = 0.
         prod(:,12) = 0.
      end if
      end subroutine indprd
      end module mo_indprd
