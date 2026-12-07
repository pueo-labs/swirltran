program scan
  use pm
  implicit none
  integer :: cfg, k, nx, ny, it, kb
  real(wp) :: w, f, r0, best_w
  real(wp), allocatable :: d(:,:), p(:,:), r(:,:)
  integer :: sizes(2,2) = reshape([128,128,160,96],[2,2])
  do cfg = 1, 2
    nx = sizes(1,cfg); ny = sizes(2,cfg)
    allocate(d(nx,ny), p(nx,ny), r(nx,ny))
    call random_number(d); d = d - sum(d)/size(d)
    p = 0; call lap(p, 1.0_wp, r); r0 = nrm(d - r)
    print '(a,i0,a,i0)', '=== ', nx, ' x ', ny
    kb = huge(1)
    do k = 0, 12
      w = 1.80_wp + 0.015_wp*k
      p = 0; it = 0
      do
        call rbsor(p, d, 1.0_wp, w); it = it + 1
        if (mod(it,5) == 0) then
          call lap(p, 1.0_wp, r)
          if (nrm(d - r)/r0 < 1e-4_wp .or. it > 20000) exit
        end if
      end do
      if (it < kb) then; kb = it; best_w = w; end if
      print '(a,f6.3,a,i0)', 'w=', w, ' sweeps to 1e-4: ', it
    end do
    print '(a,f6.3,a,i0)', 'best scanned w=', best_w, ' sweeps=', kb
    p = 0; it = 0
    do
      call jacobi(p, d, 1.0_wp, 1.0_wp); it = it + 1
      if (mod(it,50) == 0) then
        call lap(p, 1.0_wp, r)
        if (nrm(d - r)/r0 < 1e-4_wp .or. it > 200000) exit
      end if
    end do
    print '(a,i0)', 'Jacobi iterations to 1e-4: ', it
    p = 0; it = 0
    do
      call rbsor(p, d, 1.0_wp, 1.0_wp); it = it + 1
      if (mod(it,10) == 0) then
        call lap(p, 1.0_wp, r)
        if (nrm(d - r)/r0 < 1e-4_wp .or. it > 200000) exit
      end if
    end do
    print '(a,i0)', 'RB-GS sweeps to 1e-4: ', it
    deallocate(d,p,r)
  end do
end program
