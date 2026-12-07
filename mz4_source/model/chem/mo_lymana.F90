
      module mo_lymana

      implicit none

      private
      public :: lymana

      integer, parameter :: nla = 2

      contains

      subroutine lymana( o2col, secchi, dto2la, xso2la )
!-----------------------------------------------------------------------------
!   purpose:
!   calculate the effective absorption cross section of o2 in the lyman-alpha
!   bands and an effective o2 optical depth at all altitudes.  parameterized
!   after:  chabrillat, s., and g. kockarts, simple parameterization of the
!   absorption of the solar lyman-alpha line, geophysical research letters,
!   vol.24, no.21, pp 2659-2662, 1997.
!-----------------------------------------------------------------------------
!   parameters:
!   nz      - integer, number of specified altitude levels in the working (i)
!             grid
!   o2col   - real, slant overhead o2 column (molec/cc) at each specified (i)
!             altitude
!   dto2la  - real, optical depth due to o2 absorption at each specified  (o)
!             vertical layer
!   xso2la  - real, molecular absorption cross section in la bands        (o)
!-----------------------------------------------------------------------------

      use mo_params
      use mo_grid, only : plev, plevp

      implicit none

!-----------------------------------------------------------------------------
!	... dummy arguments
!-----------------------------------------------------------------------------
      real, intent(in)  :: o2col(plevp)
      real, intent(in)  :: secchi(plevp)
      real, intent(out) :: dto2la(plev,nla-1)
      real, intent(out) :: xso2la(plevp,nla-1)

!-----------------------------------------------------------------------------
!	... local variables
!-----------------------------------------------------------------------------
      integer :: i, k, kp1
      real, dimension(plevp) :: rm, ro2
      real, save :: b(3), c(3), d(3), e(3)

      data b / 6.8431d-01, 2.29841d-01,  8.65412d-02/, &
           c /8.22114d-21, 1.77556d-20,  8.22112d-21/, &
           d / 6.0073d-21, 4.28569d-21,  1.28059d-20/, &
           e /8.21666d-21, 1.63296d-20,  4.85121d-17/

!-----------------------------------------------------------------------------
! 	... calculate reduction factors at every altitude
!-----------------------------------------------------------------------------
      rm(:)  = 0.
      ro2(:) = 0.
      do k = 1,plevp
        do i = 1,3
          rm(k)  = rm(k) + b(i) * exp( -c(i)*o2col(k) )
          ro2(k) = ro2(k) + d(i) * exp( -e(i)*o2col(k) )
        end do
      end do

!-----------------------------------------------------------------------------
! 	... calculate effective o2 optical depths and effective o2 cross sections
!-----------------------------------------------------------------------------
      do k = 1,plev
         if( rm(k) > 1.e-100 ) then
            kp1 = k + 1
            if( rm(kp1) > 0. ) then
               dto2la(k,1) = log( rm(kp1) )/secchi(kp1) - log( rm(k) )/secchi(k)
            else
               dto2la(k,1) = 1000.
            end if
         else
            dto2la(k,1) = 1000.
         end if
      end do
      do k = 1,plevp
         if( rm(k) > 1.e-100 ) then
            if( ro2(k) > 1.e-100 ) then
               xso2la(k,1) = ro2(k)/rm(k)
            else
               xso2la(k,1) = 0.               
            end if
         else
            xso2la(k,1) = 0.
         end if
      end do

      end subroutine lymana

      end module mo_lymana
