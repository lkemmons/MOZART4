
      module mo_wavelen

      use mo_params, only : kw

      implicit none

      integer :: nw
      real    :: wl(kw), wc(kw), wu(kw)
      real    :: deltaw(kw)
      real    :: delw_bin(kw)
      real    :: sflx(kw)

      end module mo_wavelen
