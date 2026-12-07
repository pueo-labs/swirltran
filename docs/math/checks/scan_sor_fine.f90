program scan2
  use pm
  implicit none
  integer :: cfg, k, nx, ny, it
  real(wp) :: w, r0, best
  real(wp), allocatable :: d(:,:), p(:,:), r(:,:)
  integer :: sizes(2,2) = reshape([128,128,160,96],[2,2])
  real(wp), parameter :: wj(4) = [0.6_wp, 0.8_wp, 0.9_wp, 0.95_wp]
  do cfg = 1, 2
    nx = sizes(1,cfg); ny = sizes(2,cfg)
    allocate(d(nx,ny), p(nx,ny), r(nx,ny))
    call random_number(d); d = d - sum(d)/size(d)
    p = 0; call lap(p, 1.0_wp, r); r0 = nrm(d - r)
    print '(a,i0,a,i0)', '=== ', nx, ' x ', ny
    do k = 0, 6
      w = 1.965_wp + 0.005_wp*k
      p = 0; it = 0
      do
        call rbsor(p, d, 1.0_wp, w); it = it + 1
        if (mod(it,5) == 0) then
          call lap(p, 1.0_wp, r)
          if (nrm(d - r)/r0 < 1e-4_wp .or. it > 20000) exit
        end if
      end do
      print '(a,f6.3,a,i0)', 'SOR w=', w, ' sweeps to 1e-4: ', it
    end do
    do k = 1, 4
      p = 0; it = 0
      do
        call jacobi(p, d, 1.0_wp, wj(k)); it = it + 1
        if (mod(it,50) == 0) then
          call lap(p, 1.0_wp, r)
          if (nrm(d - r)/r0 < 1e-4_wp .or. it > 100000) exit
        end if
      end do
      print '(a,f5.2,a,i0)', 'weighted Jacobi w=', wj(k), ' iterations to 1e-4: ', it
    end do
    deallocate(d,p,r)
  end do
end program
