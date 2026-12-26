! Main program for the serial Barnes-Hut N-body simulation with leapfrog integrator
! using modules kinds, geometry, particle and barnes_hut

program ex2
  use kinds, only: dp
  use geometry, only: vector3d, operator(+), operator(*)
  use particle, only: particle3d
  use barnes_hut, only: theta, eps, compute_accelerations
  implicit none

  integer :: i, n, step, n_steps, out_every
  integer :: u_in, u_out, ios, nargs
  real(dp) :: dt, dt_out, t_end, half_dt
  real(dp) :: theta_val, eps_val
  character(len=256) :: input_file
  character(len=64)  :: arg_buf

  type(particle3d), allocatable :: bodies(:)
  type(vector3d), allocatable :: a(:)

  ! Read the simulation setup from a file given as a command-line argument
  ! Optional 2nd and 3rd arguments let us override theta and eps (e.g. 0.0 0.0 to check against ex1)
  nargs = command_argument_count()
  if (nargs < 1 .or. nargs > 3) then
    print *, "Usage: ./ex2 <input_file> [theta] [eps]"
    stop 1
  end if
  call get_command_argument(1, input_file)

  theta_val = theta
  eps_val   = eps
  if (nargs >= 2) then
    call get_command_argument(2, arg_buf)
    read(arg_buf, *, iostat=ios) theta_val
    if (ios /= 0) then
      print *, "Error parsing theta argument: ", trim(arg_buf)
      stop 1
    end if
  end if
  if (nargs == 3) then
    call get_command_argument(3, arg_buf)
    read(arg_buf, *, iostat=ios) eps_val
    if (ios /= 0) then
      print *, "Error parsing eps argument: ", trim(arg_buf)
      stop 1
    end if
  end if

  open(newunit=u_in, file=trim(input_file), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    print *, "Error opening input file: ", trim(input_file)
    stop 1
  end if

  read(u_in, *) dt
  read(u_in, *) dt_out
  read(u_in, *) t_end
  read(u_in, *) n

  allocate(bodies(n), a(n))

  do i = 1, n
    read(u_in, *) bodies(i)%m, bodies(i)%p%x, bodies(i)%p%y, bodies(i)%p%z, &
                  bodies(i)%v%x, bodies(i)%v%y, bodies(i)%v%z
  end do
  close(u_in)

  open(newunit=u_out, file='output.dat', status='replace', action='write')

  n_steps   = nint(t_end / dt)
  out_every = max(1, nint(dt_out / dt))
  half_dt   = 0.5_dp * dt

  ! Initial accelerations calculation
  call compute_accelerations(bodies, a, theta_in=theta_val, eps_in=eps_val)

  ! Leapfrog integration loop using overloaded operators instead of component-wise math
  do step = 1, n_steps
    ! 1. kick using overloaded + and *
    do i = 1, n
      bodies(i)%v = bodies(i)%v + a(i) * half_dt
    end do

    ! 2. drift using sumpv and mulvr
    do i = 1, n
      bodies(i)%p = bodies(i)%p + bodies(i)%v * dt
    end do

    ! 3. force, accelerations from new positions using the Barnes-Hut octree
    call compute_accelerations(bodies, a, theta_in=theta_val, eps_in=eps_val)

    ! 4. kick again using overloaded + and *
    do i = 1, n
      bodies(i)%v = bodies(i)%v + a(i) * half_dt
    end do

    ! Write output in the same format as exercise 1: t p1x p1y p1z p2x p2y p2z ... pnx pny pnz
    if (mod(step, out_every) == 0) then
      write(u_out, '(f12.6)', advance='no') step * dt
      do i = 1, n
        write(u_out, '(3(1x, es15.7))', advance='no') bodies(i)%p%x, bodies(i)%p%y, bodies(i)%p%z
      end do
      write(u_out, *) "" ! Move to the next line
    end if
  end do

  close(u_out)
  deallocate(bodies, a)

end program ex2
