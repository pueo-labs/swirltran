!> Paired full SSP-RK2 benchmark, same clocks and initial fields on each target.
program faces
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: i64, sp, dp
  use swirltran_euler, only: euler_bench_ldx, euler_bench_init_sp, euler_bench_step_sp
  use swirltran_euler3d, only: euler3d_bench_ldx, euler3d_bench_init_sp, euler3d_bench_step_sp
  implicit none
  integer, parameter :: steps = 4, reps = 5

  call measure2(512)
  call measure3(96)

contains

  subroutine measure2(n)
    integer, intent(in) :: n
    integer :: ldx, step, pass, variant, trial
    integer(i64) :: start, finish, rate
    real(sp), allocatable :: u(:,:,:), ref(:,:,:), flux(:,:,:,:)
    real(sp), allocatable :: stage(:,:,:), w(:,:,:), sx(:,:,:), sy(:,:,:)
    real(dp) :: times(2,reps), error(2)

    ldx = euler_bench_ldx(n)
    allocate(u(ldx,4,n), ref(ldx,4,n), flux(ldx,4,n,2))
    allocate(stage(ldx,4,n), w(ldx,4,n), sx(ldx,4,n), sy(ldx,4,n))
    call system_clock(count_rate=rate)
    if (rate <= 0_i64) error stop 'No clock'
    call euler_bench_init_sp(ref,n,n,ldx,1.4_sp)
    do step = 1,steps
      call euler_bench_step_sp(ref,stage,w,sx,sy,n,n,ldx,1.4_sp,0.08_sp,.false.)
    end do
    ! Alternate order after an untimed warm-up for both variants.
    do trial = 0,reps
      do pass = 1,2
        variant = merge(pass,3-pass,mod(trial,2)==0)
        call euler_bench_init_sp(u,n,n,ldx,1.4_sp)
        call system_clock(start)
        do step = 1,steps
          if (variant == 1) then
            call euler_bench_step_sp(u,stage,w,sx,sy,n,n,ldx,1.4_sp,0.08_sp,.true.)
          else
            call euler_bench_step_sp(u,stage,w,sx,sy,n,n,ldx,1.4_sp,0.08_sp,.true.,flux)
          end if
        end do
        call system_clock(finish)
        error(variant) = sqrt(sum((real(u(1:n,:,:),dp)-real(ref(1:n,:,:),dp))**2) / &
             sum(real(ref(1:n,:,:),dp)**2))
        if (.not. ieee_is_finite(error(variant)) .or. error(variant) > 1.e-5_dp) error stop 'Euler parity failed'
        if (trial > 0) times(variant,trial) = real(finish-start,dp)/real(rate,dp)
      end do
    end do
    call report(2,n,times,error)
  end subroutine measure2

  subroutine measure3(n)
    integer, intent(in) :: n
    integer :: ldx, step, pass, variant, trial
    integer(i64) :: start, finish, rate
    real(sp), allocatable :: u(:,:,:,:), ref(:,:,:,:), flux(:,:,:,:,:)
    real(sp), allocatable :: stage(:,:,:,:), w(:,:,:,:), sx(:,:,:,:), sy(:,:,:,:), sz(:,:,:,:)
    real(dp) :: times(2,reps), error(2)

    ldx = euler3d_bench_ldx(n)
    allocate(u(ldx,5,n,n), ref(ldx,5,n,n), flux(ldx,5,n,n,3))
    allocate(stage(ldx,5,n,n), w(ldx,5,n,n), sx(ldx,5,n,n), sy(ldx,5,n,n), sz(ldx,5,n,n))
    call system_clock(count_rate=rate)
    if (rate <= 0_i64) error stop 'No clock'
    call euler3d_bench_init_sp(ref,n,n,n,ldx,1.4_sp)
    do step = 1,steps
      call euler3d_bench_step_sp(ref,stage,w,sx,sy,sz,n,n,n,ldx,1.4_sp,0.04_sp,.false.)
    end do
    ! Alternate order after an untimed warm-up for both variants.
    do trial = 0,reps
      do pass = 1,2
        variant = merge(pass,3-pass,mod(trial,2)==0)
        call euler3d_bench_init_sp(u,n,n,n,ldx,1.4_sp)
        call system_clock(start)
        do step = 1,steps
          if (variant == 1) then
            call euler3d_bench_step_sp(u,stage,w,sx,sy,sz,n,n,n,ldx,1.4_sp,0.04_sp,.true.)
          else
            call euler3d_bench_step_sp(u,stage,w,sx,sy,sz,n,n,n,ldx,1.4_sp,0.04_sp,.true.,flux)
          end if
        end do
        call system_clock(finish)
        error(variant) = sqrt(sum((real(u(1:n,:,:,:),dp)-real(ref(1:n,:,:,:),dp))**2) / &
             sum(real(ref(1:n,:,:,:),dp)**2))
        if (.not. ieee_is_finite(error(variant)) .or. error(variant) > 1.e-5_dp) error stop 'Euler parity failed'
        if (trial > 0) times(variant,trial) = real(finish-start,dp)/real(rate,dp)
      end do
    end do
    call report(3,n,times,error)
  end subroutine measure3

  subroutine report(dim,n,times,error)
    integer, intent(in) :: dim,n
    real(dp), intent(in) :: times(2,reps), error(2)
    real(dp) :: rate(reps), value
    integer :: mode,i,j
    do mode = 1,2
      if (minval(times(mode,:)) <= 0) error stop 'Timer has insufficient resolution'
      rate = real(n**dim,dp)*steps*1.e-6_dp/times(mode,:)
      do i = 2,reps
        value = rate(i)
        j = i
        do while (j > 1)
          if (rate(j-1) <= value) exit
          rate(j) = rate(j-1)
          j = j-1
        end do
        rate(j) = value
      end do
      write(output_unit,'(i1,a,i4,1x,a,a,3f11.3,a,es11.4)') dim,'D n=',n,merge('cell','face',mode==1), &
           ' MCUPS min median max ',rate(1),rate(3),rate(5),' relative L2 ',error(mode)
    end do
  end subroutine report
end program faces
