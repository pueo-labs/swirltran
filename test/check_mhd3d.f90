!> Suite #48: 3D compressible ideal/resistive Flux-CT MHD (Kernel K25).
!>
!> div_h(B)_rel < 1e-14 is a hard bound on every oracle. A uniform field does
!> not prove the CT signs; the Alfven wave and the flux rope do.
program check_mhd3d
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_mhd3d, only: mhd3d_t, mhd3d_diag_t, mhd3d_init, mhd3d_destroy, &
       mhd3d_set_uniform, mhd3d_init_alfven, mhd3d_init_brio, mhd3d_init_blast, &
       mhd3d_init_fluxrope, mhd3d_step, mhd3d_suggest_dt, mhd3d_diagnostics, &
       mhd3d_alfven_exact, mhd3d_render, mhd3d_render_rgb
  implicit none

  integer :: failures
  failures = 0
  write(output_unit, '(a)') 'Suite #48'

  call test_init_rejects()
  call test_uniform()
  call test_alfven()
  call test_oblique_wave()
  call test_brio()
  call test_blast()
  call test_fluxrope()
  call test_render()
  call test_parity()
  call test_dt_guards()
  call test_timing()

  if (failures > 0) then
    write(output_unit, '(a,i0,a)') 'check_mhd3d: ', failures, ' failed'
    error stop 1
  end if
  write(output_unit, '(a)') 'check_mhd3d: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

  subroutine advance_to(sim, t_end, cfl, use_dc)
    type(mhd3d_t), intent(inout) :: sim
    real(dp), intent(in) :: t_end, cfl
    logical, intent(in) :: use_dc
    integer :: nstep
    real(dp) :: dt
    do nstep = 1, 4000
      if (sim%sim_time >= t_end - 1.0e-14_dp) exit
      dt = mhd3d_suggest_dt(sim, cfl)
      if (.not. ieee_is_finite(dt) .or. dt <= 0.0_dp) exit
      if (sim%sim_time + dt > t_end) dt = t_end - sim%sim_time
      call mhd3d_step(sim, dt, use_dc)
    end do
  end subroutine advance_to

  subroutine test_init_rejects()
    type(mhd3d_t) :: sim
    type(status_t) :: st
    real(dp) :: nan
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    call mhd3d_init(sim, 3, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, st)
    call expect(.not. status_is_ok(st), 'mhd3d_init rejects n=3')
    call mhd3d_init(sim, 64, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, st)
    call expect(.not. status_is_ok(st), 'mhd3d_init rejects n=64')
    call mhd3d_init(sim, 8, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, st)
    call expect(.not. status_is_ok(st), 'mhd3d_init rejects gamma=1')
    call mhd3d_init(sim, 8, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 4.0_dp, st)
    call expect(.not. status_is_ok(st), 'mhd3d_init rejects gamma=4')
    call mhd3d_init(sim, 8, 8, 8, nan, 1.0_dp, 1.0_dp, 1.4_dp, st)
    call expect(.not. status_is_ok(st), 'mhd3d_init rejects non-finite length')
  end subroutine test_init_rejects

  subroutine test_uniform()
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg
    type(status_t) :: st
    integer :: s
    real(dp) :: dt, dr, db
    call mhd3d_init(sim, 8, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call expect(status_is_ok(st), 'uniform init succeeds')
    call mhd3d_set_uniform(sim, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, -0.25_dp, 0.125_dp)
    dt = mhd3d_suggest_dt(sim, 0.4_dp)
    do s = 1, 4
      call mhd3d_step(sim, dt, .false.)
    end do
    call mhd3d_diagnostics(sim, dg)
    dr = maxval(abs(sim%u(1, :, :, :) - 1.0_dp))
    db = maxval(abs(sim%bxf - 0.5_dp))
    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3)') &
         '[mhd3d uniform] div_rel=', dg%max_div_b_rel, ' drho=', dr, ' dbxf=', db
    call expect(dr < 1.0e-12_dp .and. db < 1.0e-12_dp, 'uniform state unchanged to 1e-12')
    call expect(dg%max_div_b_rel < 1.0e-14_dp, 'uniform div_rel < 1e-14')
    call mhd3d_destroy(sim)
  end subroutine test_uniform

  subroutine test_alfven()
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg
    type(status_t) :: st
    integer :: i, j, k, im, jm, ncell
    real(dp) :: x, by_ex, bz_ex, vy_ex, vz_ex, by_c, mean_bx
    real(dp) :: s_err, s_ref, rel, mb, me, num, vb, ve, corr
    call mhd3d_init(sim, 32, 4, 4, 1.0_dp, 0.25_dp, 0.25_dp, 5.0_dp / 3.0_dp, st)
    call expect(status_is_ok(st), 'alfven init succeeds')
    call mhd3d_init_alfven(sim)
    call advance_to(sim, 0.18_dp, 0.4_dp, .false.)
    call mhd3d_diagnostics(sim, dg)
    ncell = sim%nx * sim%ny * sim%nz
    mean_bx = 0.0_dp
    s_err = 0.0_dp
    s_ref = 0.0_dp
    mb = 0.0_dp
    me = 0.0_dp
    do k = 1, sim%nz
      do j = 1, sim%ny
        jm = merge(sim%ny, j - 1, j == 1)
        do i = 1, sim%nx
          im = merge(sim%nx, i - 1, i == 1)
          mean_bx = mean_bx + 0.5_dp * (sim%bxf(im, j, k) + sim%bxf(i, j, k))
          by_c = 0.5_dp * (sim%byf(i, jm, k) + sim%byf(i, j, k))
          x = (real(i, dp) - 0.5_dp) * sim%dx
          call mhd3d_alfven_exact(x, sim%sim_time, sim%lx, by_ex, bz_ex, vy_ex, vz_ex)
          s_err = s_err + (by_c - by_ex) * (by_c - by_ex)
          s_ref = s_ref + by_ex * by_ex
          mb = mb + by_c
          me = me + by_ex
        end do
      end do
    end do
    mean_bx = mean_bx / real(ncell, dp)
    mb = mb / real(ncell, dp)
    me = me / real(ncell, dp)
    rel = sqrt(s_err / max(1.0e-30_dp, s_ref))
    num = 0.0_dp
    vb = 0.0_dp
    ve = 0.0_dp
    do k = 1, sim%nz
      do j = 1, sim%ny
        jm = merge(sim%ny, j - 1, j == 1)
        do i = 1, sim%nx
          by_c = 0.5_dp * (sim%byf(i, jm, k) + sim%byf(i, j, k))
          x = (real(i, dp) - 0.5_dp) * sim%dx
          call mhd3d_alfven_exact(x, sim%sim_time, sim%lx, by_ex, bz_ex, vy_ex, vz_ex)
          num = num + (by_c - mb) * (by_ex - me)
          vb = vb + (by_c - mb) * (by_c - mb)
          ve = ve + (by_ex - me) * (by_ex - me)
        end do
      end do
    end do
    corr = num / sqrt(max(1.0e-30_dp, vb * ve))
    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3,a,es10.3)') &
         '[mhd3d alfven] relL2=', rel, ' corr=', corr, ' div_rel=', dg%max_div_b_rel, &
         ' meanBx=', mean_bx
    call expect(dg%max_div_b_rel < 1.0e-14_dp, 'alfven div_rel < 1e-14')
    call expect(abs(mean_bx - 1.0_dp) < 1.0e-8_dp, 'alfven mean Bx stays at 1')
    call expect(rel < 0.03_dp .and. corr > 0.999_dp, &
         '2nd-order MUSCL-CT alfven By rel L2 < 0.03 and correlation > 0.999')
    call mhd3d_destroy(sim)

    ! Negative control: 1st-order Godunov (lim_theta = 0) must have > 3x larger error.
    call mhd3d_init(sim, 32, 4, 4, 1.0_dp, 0.25_dp, 0.25_dp, 5.0_dp / 3.0_dp, st)
    call mhd3d_init_alfven(sim)
    sim%lim_theta = 0.0_dp
    call advance_to(sim, 0.18_dp, 0.4_dp, .false.)
    s_err = 0.0_dp; s_ref = 0.0_dp
    do k = 1, sim%nz
      do j = 1, sim%ny
        jm = merge(sim%ny, j - 1, j == 1)
        do i = 1, sim%nx
          by_c = 0.5_dp * (sim%byf(i, jm, k) + sim%byf(i, j, k))
          x = (real(i, dp) - 0.5_dp) * sim%dx
          call mhd3d_alfven_exact(x, sim%sim_time, sim%lx, by_ex, bz_ex, vy_ex, vz_ex)
          s_err = s_err + (by_c - by_ex)**2
          s_ref = s_ref + by_ex**2
        end do
      end do
    end do
    call expect(sqrt(s_err / max(1.0e-30_dp, s_ref)) > 3.0_dp * rel, &
         '1st-order lim_theta=0 control has > 3x larger error than 2nd-order MUSCL-CT')
    call mhd3d_destroy(sim)
  end subroutine test_alfven

  ! One cycle along each side of a 3 x 1.5 x 1.5 periodic box. The face
  ! averages are exact integrals of the wave, so their discrete divergence
  ! vanishes by the divergence theorem, including across periodic seams.
  subroutine test_oblique_wave()
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg
    type(status_t) :: st
    ! The last mesh doubles the two short axes after x reaches the 48-cell cap.
    ! Report orders only for uniform refinements.
    integer, parameter :: sizes(4) = [6, 12, 24, 48]
    real(dp), parameter :: pi = acos(-1.0_dp), stop_time = 0.25_dp
    real(dp), parameter :: axis(3) = [1,2,2]/3.0_dp
    real(dp), parameter :: e(3) = [-2,1,0]/sqrt(5.0_dp), g(3) = [-2,-4,5]/sqrt(45.0_dp)
    real(dp) :: dphi(3), sinc(3), area(3), theta, face(3), field(3), v(3), b(3)
    real(dp) :: error(size(sizes)), gain, phase, div0, order, wrong, prev
    integer :: l, n, nx, i, j, k

    prev = 0.0_dp
    do l = 1, size(sizes)
      n = sizes(l)
      nx = min(2*n,48)
      call mhd3d_init(sim, nx, n, n, 3.0_dp, 1.5_dp, 1.5_dp, 5.0_dp/3, st)
      call expect(status_is_ok(st), 'oblique wave grid allocated')
      if (.not. status_is_ok(st)) return
      dphi = pi * axis * [sim%dx,sim%dy,sim%dz]
      sinc = sin(dphi)/dphi
      area = product(sinc)/sinc
      do k = 1,n
        do j = 1,n
          do i = 1,nx
            theta = dot_product(dphi, real([2*i-1,2*j-1,2*k-1],dp))
            face = theta + dphi
            field = axis + 0.1_dp * area * (e*cos(face) + g*sin(face))
            sim%bxf(i,j,k) = field(1)
            sim%byf(i,j,k) = field(2)
            sim%bzf(i,j,k) = field(3)
            v = -0.1_dp * product(sinc) * (e*cos(theta) + g*sin(theta))
            ! Cell B is the average of the two bounding faces. Set energy
            ! from this same discrete B so the recovered pressure is 0.1.
            b = axis + 0.1_dp * area * cos(dphi) * (e*cos(theta) + g*sin(theta))
            sim%u(1,i,j,k) = 1.0_dp
            sim%u(2:4,i,j,k) = v
            sim%u(5,i,j,k) = 0.1_dp/(sim%gamma-1.0_dp) + 0.5_dp*(dot_product(v,v)+dot_product(b,b))
            sim%u(6:8,i,j,k) = b
          end do
        end do
      end do
      call mhd3d_diagnostics(sim, dg)
      div0 = dg%max_div_b_rel
      call wave_error(sim, 0.0_dp, wrong, gain, phase)
      call expect(div0 < 1.e-14_dp .and. wrong < 1.e-13_dp, 'integrated faces match independent initial wave')
      call advance_to(sim, stop_time, 0.35_dp, .true.)
      call mhd3d_diagnostics(sim, dg)
      call wave_error(sim, stop_time, error(l), gain, phase)
      write(output_unit,'(a,i0,a,f9.6,a,f9.6,a,f9.6,a,f10.6,a,es10.3)') &
           '[oblique] n=',n,' t=',sim%sim_time,' relL2=',error(l),' gain=',gain,' phase=',phase,' div=',dg%max_div_b_rel
      call expect(abs(sim%sim_time-stop_time) < 1.e-13_dp .and. sim%floor_repairs == 0, 'wave reaches target without repairs')
      call expect(dg%max_div_b_rel < 1.e-14_dp .and. dg%min_p > 0.0_dp, 'oblique CT and pressure')
      if (l > 1) then
        if (nx == 2*n) then
          order = log(prev/max(error(l),tiny(1.0_dp)))/log(2.0_dp)
          write(output_unit,'(a,f7.4)') '[oblique] observed order ',order
        end if
        call expect(error(l) < prev, 'oblique error decreases on refinement')
      end if
      prev = error(l)
      if (l == size(sizes)) then
        call expect(error(l) < 0.25_dp .and. abs(phase) < 0.05_dp .and. abs(gain-1.0_dp) < 0.15_dp, &
             'fine wave transports amplitude and phase')
        ! A half-cycle rotation preserves divergence and amplitude. The
        ! component-wise propagation oracle must still reject the field.
        sim%bxf = 2*axis(1)-sim%bxf
        sim%byf = 2*axis(2)-sim%byf
        sim%bzf = 2*axis(3)-sim%bzf
        call mhd3d_diagnostics(sim, dg)
        call wave_error(sim, stop_time, wrong, gain, phase)
        write(output_unit,'(a,f9.6,a,es10.3)') '[oblique] wrong sign relL2=',wrong,' div=',dg%max_div_b_rel
        call expect(dg%max_div_b_rel < 1.e-14_dp .and. wrong > 1.0_dp, 'divergence alone misses reversed perturbation')
      end if
      call mhd3d_destroy(sim)
    end do
  end subroutine test_oblique_wave

  ! Reference in fractional box coordinates, independent of the initializer.
  ! Form the in-phase and quadrature templates at positive faces and project
  ! the numerical perturbation onto both to recover gain and phase lag.
  subroutine wave_error(sim, t, rel, gain, phase)
    type(mhd3d_t), intent(in) :: sim
    real(dp), intent(in) :: t
    real(dp), intent(out) :: rel, gain, phase
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: a, b, x, y, z, theta(3), scale(3), ref(3), quad(3), num(3)
    real(dp) :: err2, norm2, proj, cross
    integer :: i, j, k

    a = sin(pi/sim%nx)*sim%nx/pi
    b = sin(pi/sim%ny)*sim%ny/pi
    scale = 0.1_dp*[b*b,a*b,a*b]/sqrt(5.0_dp)
    err2 = 0.0_dp; norm2 = 0.0_dp; proj = 0.0_dp; cross = 0.0_dp
    do k = 1,sim%nz
      z = (k-0.5_dp)/sim%nz
      do j = 1,sim%ny
        y = (j-0.5_dp)/sim%ny
        do i = 1,sim%nx
          x = (i-0.5_dp)/sim%nx
          theta = 2*pi*([real(i,dp)/sim%nx+y+z, x+real(j,dp)/sim%ny+z, x+y+real(k,dp)/sim%nz]-t)
          ref = scale * ([-2,1,0]*cos(theta) + [-2,-4,5]*sin(theta)/3)
          quad = scale * ([-2,1,0]*sin(theta) - [-2,-4,5]*cos(theta)/3)
          num = [sim%bxf(i,j,k),sim%byf(i,j,k),sim%bzf(i,j,k)] - [1,2,2]/3.0_dp
          err2 = err2 + dot_product(num-ref,num-ref)
          norm2 = norm2 + dot_product(ref,ref)
          proj = proj + dot_product(num,ref)
          cross = cross + dot_product(num,quad)
        end do
      end do
    end do
    rel = sqrt(err2/norm2)
    gain = sqrt(proj**2+cross**2)/norm2
    phase = atan2(cross,proj)
  end subroutine wave_error

  subroutine test_brio()
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg
    type(status_t) :: st
    integer :: i, j, k, im
    real(dp) :: rmin, rmax, mean_bx, span
    call mhd3d_init(sim, 32, 4, 4, 1.0_dp, 0.25_dp, 0.25_dp, 2.0_dp, st)
    call expect(status_is_ok(st), 'brio init succeeds')
    call mhd3d_init_brio(sim)
    call advance_to(sim, 0.06_dp, 0.4_dp, .false.)
    call mhd3d_diagnostics(sim, dg)
    rmin = minval(sim%u(1, :, :, :))
    rmax = maxval(sim%u(1, :, :, :))
    span = rmax - rmin
    mean_bx = 0.0_dp
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          im = merge(sim%nx, i - 1, i == 1)
          mean_bx = mean_bx + 0.5_dp * (sim%bxf(im, j, k) + sim%bxf(i, j, k))
        end do
      end do
    end do
    mean_bx = mean_bx / real(sim%nx * sim%ny * sim%nz, dp)
    write(output_unit, '(a,es10.3,a,es10.3,a,f8.4)') &
         '[mhd3d brio] div_rel=', dg%max_div_b_rel, ' span_rho=', span, ' meanBx=', mean_bx
    call expect(dg%min_rho > 0.0_dp .and. dg%min_p > 0.0_dp, 'brio stays positive')
    call expect(span > 0.4_dp, 'brio density range > 0.4')
    call expect(abs(mean_bx - 0.75_dp) < 1.0e-3_dp, 'brio mean Bx stays at 0.75')
    call expect(dg%max_div_b_rel < 1.0e-14_dp, 'brio div_rel < 1e-14')
    call mhd3d_destroy(sim)
  end subroutine test_brio

  subroutine test_blast()
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg0, dg1
    type(status_t) :: st
    real(dp) :: dm
    call mhd3d_init(sim, 16, 16, 16, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call expect(status_is_ok(st), 'blast init succeeds')
    call mhd3d_init_blast(sim)
    call mhd3d_diagnostics(sim, dg0)
    call advance_to(sim, 0.05_dp, 0.3_dp, .false.)
    call mhd3d_diagnostics(sim, dg1)
    dm = abs(dg1%mass - dg0%mass) / max(1.0e-12_dp, abs(dg0%mass))
    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3)') &
         '[mhd3d blast] div_rel=', dg1%max_div_b_rel, ' dM/M=', dm, ' max_speed=', dg1%max_speed
    if (dg1%min_rho > 1.0e-8_dp) then
      call expect(dm < 1.0e-8_dp, 'blast mass conserved to 1e-8')
    end if
    call expect(dg1%min_p > 0.0_dp, 'blast min p > 0')
    call expect(dg1%max_div_b_rel < 1.0e-14_dp, 'blast div_rel < 1e-14')
    call expect(dg1%max_speed > 0.01_dp, 'blast max speed > 0.01')
    call mhd3d_destroy(sim)
  end subroutine test_blast

  subroutine test_fluxrope()
    type(mhd3d_t) :: ideal, resist
    type(mhd3d_diag_t) :: dgi, dgr, dg0
    type(status_t) :: st
    integer :: s
    real(dp) :: dt, dt_adv, dt_diff, eta
    eta = 0.5_dp
    call mhd3d_init(ideal, 16, 16, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call expect(status_is_ok(st), 'fluxrope init succeeds')
    call mhd3d_init_fluxrope(ideal)
    call mhd3d_diagnostics(ideal, dg0)
    call expect(dg0%max_div_b_rel < 1.0e-14_dp, 'fluxrope initial div_rel < 1e-14')
    call mhd3d_init(resist, 16, 16, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call mhd3d_init_fluxrope(resist, eta=eta)
    dt_adv = mhd3d_suggest_dt(ideal, 0.4_dp)
    dt_diff = 0.15_dp * ideal%dx * ideal%dx / eta
    dt = min(dt_adv, dt_diff)
    do s = 1, 8
      call mhd3d_step(ideal, dt, .false.)
      call mhd3d_step(resist, dt, .false.)
    end do
    call mhd3d_diagnostics(ideal, dgi)
    call mhd3d_diagnostics(resist, dgr)
    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3)') &
         '[mhd3d fluxrope] div_ideal=', dgi%max_div_b_rel, ' div_eta=', dgr%max_div_b_rel, &
         ' max|J|=', dgi%max_abs_j
    write(output_unit, '(a,es10.3,a,es10.3,a,f4.2)') &
         '[mhd3d fluxrope] Emag_ideal=', dgi%magnetic, ' Emag_resist=', dgr%magnetic, ' eta=', eta
    call expect(dgi%max_abs_j > 0.0_dp, 'fluxrope max|J| > 0')
    call expect(dgi%max_div_b_rel < 1.0e-14_dp, 'fluxrope ideal div_rel < 1e-14')
    call expect(dgr%magnetic < dgi%magnetic, 'resistive fluxrope loses magnetic energy')
    call expect(dgr%max_div_b_rel < 1.0e-14_dp, 'resistive fluxrope div_rel < 1e-14')
    call mhd3d_destroy(ideal)
    call mhd3d_destroy(resist)
  end subroutine test_fluxrope

  subroutine test_render()
    type(mhd3d_t) :: sim
    type(status_t) :: st
    integer, allocatable :: rgb(:, :, :)
    integer :: ic, jc
    call mhd3d_init(sim, 16, 16, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call mhd3d_init_fluxrope(sim)
    allocate(rgb(3, sim%nx, sim%ny))
    call mhd3d_render(sim, rgb)
    ic = sim%nx / 2
    jc = sim%ny / 2
    write(output_unit, '(a,i0,a,i0)') '[mhd3d render] Gcenter=', rgb(2, ic, jc), ' Gcorner=', rgb(2, 1, 1)
    call expect(rgb(2, ic, jc) > rgb(2, 1, 1), 'flux rope center is brighter than a corner')
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'render channels in 0..255')
    call expect(maxval(rgb(1, :, :)) == 0, 'render red channel is 0')
    deallocate(rgb)
    call mhd3d_destroy(sim)
  end subroutine test_render

  subroutine test_parity()
    type(mhd3d_t) :: a, b
    type(mhd3d_diag_t) :: da, db
    type(status_t) :: st
    real(dp) :: diff, dt
    call mhd3d_init(a, 8, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call mhd3d_init(b, 8, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call mhd3d_init_blast(a)
    call mhd3d_init_blast(b)
    dt = mhd3d_suggest_dt(a, 0.3_dp)
    call mhd3d_step(a, dt, .true.)
    call mhd3d_step(b, dt, .false.)
    diff = maxval(abs(a%u - b%u))
    diff = max(diff, maxval(abs(a%bxf - b%bxf)))
    diff = max(diff, maxval(abs(a%byf - b%byf)))
    diff = max(diff, maxval(abs(a%bzf - b%bzf)))
    call mhd3d_diagnostics(a, da)
    call mhd3d_diagnostics(b, db)
    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3)') &
         '[mhd3d parity] diff=', diff, ' div_dc=', da%max_div_b_rel, ' div_serial=', db%max_div_b_rel
    call expect(diff <= 1.0e-12_dp, 'do concurrent and serial step agree')
    call expect(da%max_div_b_rel < 1.0e-14_dp .and. db%max_div_b_rel < 1.0e-14_dp, &
         'parity paths keep div_rel < 1e-14')
    call mhd3d_destroy(a)
    call mhd3d_destroy(b)
  end subroutine test_parity

  subroutine test_dt_guards()
    type(mhd3d_t) :: sim
    type(status_t) :: st
    real(dp) :: dt, rho0, bx0, nan
    call mhd3d_init(sim, 8, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call mhd3d_set_uniform(sim, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.2_dp, 0.0_dp, 0.0_dp)
    dt = mhd3d_suggest_dt(sim, 0.4_dp)
    write(output_unit, '(a,es10.3)') '[mhd3d suggest_dt] dt=', dt
    call expect(ieee_is_finite(dt) .and. dt > 0.0_dp, 'suggest_dt returns a positive finite dt')
    rho0 = sim%u(1, 1, 1, 1)
    bx0 = sim%bxf(1, 1, 1)
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    call mhd3d_step(sim, 0.0_dp, .false.)
    call mhd3d_step(sim, -1.0_dp, .true.)
    call mhd3d_step(sim, nan, .false.)
    call expect(abs(sim%u(1, 1, 1, 1) - rho0) <= 0.0_dp .and. abs(sim%bxf(1, 1, 1) - bx0) <= 0.0_dp, &
         'non-positive dt does not step')
    call mhd3d_destroy(sim)
  end subroutine test_dt_guards

  subroutine test_timing()
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg
    type(status_t) :: st
    integer :: s, c1, c2, crate
    real(dp) :: elapsed, dt
    call mhd3d_init(sim, 8, 8, 8, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    call mhd3d_init_blast(sim)
    dt = mhd3d_suggest_dt(sim, 0.3_dp)
    call system_clock(c1, crate)
    do s = 1, 4
      call mhd3d_step(sim, dt, .true.)
    end do
    call system_clock(c2)
    if (crate > 0) then
      elapsed = real(c2 - c1, dp) / real(crate, dp)
    else
      elapsed = 0.0_dp
    end if
    call mhd3d_diagnostics(sim, dg)
    write(output_unit, '(a,es10.3,a,es10.3)') '[mhd3d timing] elapsed=', elapsed, ' div_rel=', dg%max_div_b_rel
    call expect(elapsed >= 0.0_dp, 'bench-style elapsed time is non-negative')
    call expect(dg%max_div_b_rel < 1.0e-14_dp, 'timing run div_rel < 1e-14')
    block
      integer :: vol_rgb(3, 64, 48)
      call mhd3d_render_rgb(sim, vol_rgb, 64, 48)
      call expect(maxval(vol_rgb) > 60 .and. minval(vol_rgb) >= 0 .and. maxval(vol_rgb) <= 255, &
           'mhd3d_render_rgb produces non-trivial bounded volumetric RGB image')
    end block
    call mhd3d_destroy(sim)
  end subroutine test_timing

end program check_mhd3d
