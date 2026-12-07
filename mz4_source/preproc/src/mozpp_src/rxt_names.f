
      subroutine make_rxt_name_mod
!--------------------------------------------------------------------------------
!	... Makes a module of parameter reaction names
!--------------------------------------------------------------------------------

      use RXT_MOD, only : rxtcnt => rxntot, gascnt, phtcnt, rxt_tag, rxt_has_tag
      use IO, only : temp_path

      implicit none

!--------------------------------------------------------------------------------
!	... Local variables
!--------------------------------------------------------------------------------
      integer :: i
      character(len=80) :: buff
      character(len=5)  :: num
      logical :: lexist

!--------------------------------------------------------------------------------
!	... Check mod file existence; remove if found
!--------------------------------------------------------------------------------
      INQUIRE( file = TRIM( temp_path ) // 'rxt_names.mod', exist = lexist )
      if( lexist ) then
         call SYSTEM( 'rm ' // TRIM( temp_path ) // 'rxt_names.mod' )
      end if
      OPEN( unit = 30, file = TRIM( temp_path ) // 'rxt_names.mod' )
             
      buff = ''
      write(30,'(a)') buff
      buff(7:) = 'module M_RXT_ID'
      write(30,'(a)') buff
      buff = ''
      write(30,'(a)') buff
      buff(7:) = 'implicit none'
      write(30,'(a)') buff
      buff = ''
      write(30,'(a)') buff

      do i = 1,rxtcnt
	 if( rxt_has_tag(i) ) then
	    write(buff(7:),'(''integer, parameter :: rid_'',a,1x,''='',1x,i4)') &
	                rxt_tag(i)(:LEN_TRIM(rxt_tag(i))), i
            write(30,'(a)') buff
	 end if
      end do

      if( ANY( rxt_has_tag(:rxtcnt) ) ) then
         buff = ''
         write(30,'(a)') buff
      end if

      do i = 1,rxtcnt
	 if( .not. rxt_has_tag(i) ) then
	    write(num,'(i5)') i+10000
	    if( i <= phtcnt ) then
	       write(buff(7:),'(''integer, parameter :: rid_j'',a,1x,''='',1x,i4)') &
	                   num(2:5), i
	       write(rxt_tag(i)(:5),'(''j'',a)') num(2:5)
	    else
	       write(buff(7:),'(''integer, parameter :: rid_r'',a,1x,''='',1x,i4)') &
	                   num(2:5), i
	       write(rxt_tag(i)(:5),'(''r'',a)') num(2:5)
	    end if
            write(30,'(a)') buff
	 end if
      end do

      buff = ''
      write(30,'(a)') buff
      buff(7:) = 'end module M_RXT_ID'
      write(30,'(a)') buff
      CLOSE(30)

      end subroutine make_rxt_name_mod
