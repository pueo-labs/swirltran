!> Compare complete interactive states across builds. Run in an empty
!> directory, then use cmp on the two streams. No rendering I/O is timed.
program trajectory
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_euler3d, only: euler3d_sim_t, euler3d_init, euler3d_destroy, &
       euler3d_init_blast, euler3d_init_sod, euler3d_step_cfl, EULER3D_BC_OUTFLOW
  implicit none
  integer, parameter :: sizes(4) = [20,28,36,40], reps = 5, steps = 4
  integer :: l, n, r, k, icase, unit, ios, bc
  integer(i64) :: t0, t1, rate
  real(dp) :: dt, times(reps), temp
  type(euler3d_sim_t) :: sim
  type(status_t) :: st
  logical :: exists

  inquire(file='trajectory.bin',exist=exists)
  if (exists) error stop 'Choose an empty directory'
  open(newunit=unit,file='trajectory.bin',access='stream',form='unformatted',status='new',action='write',iostat=ios)
  if (ios /= 0) error stop 'Cannot create trajectory.bin'
  call system_clock(count_rate=rate)
  if (rate <= 0) error stop 'No clock'
  bc = EULER3D_BC_OUTFLOW
  do l = 1,size(sizes)
    n = sizes(l)
    call euler3d_init(sim,n,n,n,1.0_dp,1.0_dp,1.0_dp,1.4_dp,bc,bc,bc,st)
    if (.not. status_is_ok(st)) error stop 'Initialization failed'
    do icase = 1,2
      do r = 0,reps
        if (icase == 1) then
          call euler3d_init_blast(sim)
        else
          call euler3d_init_sod(sim,3)
        end if
        call system_clock(t0)
        do k = 1,steps
          call euler3d_step_cfl(sim,dt)
          if (r == 0) write(unit) sim%rho,sim%mx,sim%my,sim%mz,sim%en,dt,sim%sim_time,sim%step_count,sim%floor_repairs
        end do
        call system_clock(t1)
        if (r == 0) cycle
        temp = 1000.0_dp*real(t1-t0,dp)/real(rate,dp)/steps
        k = r
        do while (k > 1)
          if (times(k-1) <= temp) exit
          times(k) = times(k-1)
          k = k-1
        end do
        times(k) = temp
      end do
      write(output_unit,'(a,i3,a,3f11.4)') merge('blast','Sod Z',icase==1),n,' ms/step min median max ', &
           times(1),times(3),times(5)
    end do
    call euler3d_destroy(sim)
  end do
  close(unit)
end program trajectory
