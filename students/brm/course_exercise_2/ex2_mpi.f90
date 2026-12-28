! main program for the distributed Barnes-Hut N-body simulation with MPI
! uses the same modules as ex2 (kinds, geometry, particle and barnes_hut)
! each rank builds the whole tree but only updates its own block of particles

program ex2_mpi
  use mpi_f08
  use kinds, only: dp
  use geometry, only: point3d, vector3d, operator(+), operator(*)
  use particle, only: particle3d
  use barnes_hut, only: theta, eps, compute_accelerations
  implicit none

  integer :: rank, n_ranks, r
  integer :: i, j, n, step, n_steps, out_every
  integer :: base, rem, p_count, offset
  integer :: local_n, i_start, i_end
  integer :: u_in, u_out, ios, nargs
  real(dp) :: dt, dt_out, t_end, half_dt
  real(dp) :: theta_val, eps_val
  character(len=256) :: input_file
  character(len=64)  :: arg_buf

  type(particle3d), allocatable :: bodies(:)
  type(vector3d), allocatable   :: a_local(:)
  ! arrays to pack positions as (3, n) before calling MPI_Allgatherv
  real(dp), allocatable :: r_local(:,:), r_all(:,:)
  integer,  allocatable :: recv_counts(:), displs(:)

  ! start MPI and get this process rank and total number of ranks
  call mpi_init()
  call mpi_comm_rank(MPI_COMM_WORLD, rank)
  call mpi_comm_size(MPI_COMM_WORLD, n_ranks)

  ! read simulation file from command line (optional theta and eps at the end)
  nargs = command_argument_count()
  if (nargs < 1 .or. nargs > 3) then
    if (rank == 0) print *, "Usage: mpirun -np <ranks> ./ex2_mpi <input_file> [theta] [eps]"
    call mpi_finalize()
    stop 1
  end if
  call get_command_argument(1, input_file)

  theta_val = theta
  eps_val   = eps
  if (nargs >= 2) then
    call get_command_argument(2, arg_buf)
    read(arg_buf, *, iostat=ios) theta_val
    if (ios /= 0) then
      if (rank == 0) print *, "Error parsing theta argument: ", trim(arg_buf)
      call mpi_finalize()
      stop 1
    end if
  end if
  if (nargs == 3) then
    call get_command_argument(3, arg_buf)
    read(arg_buf, *, iostat=ios) eps_val
    if (ios /= 0) then
      if (rank == 0) print *, "Error parsing eps argument: ", trim(arg_buf)
      call mpi_finalize()
      stop 1
    end if
  end if

  ! every rank reads the input and keeps all particles
  open(newunit=u_in, file=trim(input_file), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    if (rank == 0) print *, "Error opening input file: ", trim(input_file)
    call mpi_finalize()
    stop 1
  end if

  read(u_in, *) dt
  read(u_in, *) dt_out
  read(u_in, *) t_end
  read(u_in, *) n

  allocate(bodies(n))
  do i = 1, n
    read(u_in, *) bodies(i)%m, bodies(i)%p%x, bodies(i)%p%y, bodies(i)%p%z, &
                  bodies(i)%v%x, bodies(i)%v%y, bodies(i)%v%z
  end do
  close(u_in)

  ! split particles into consecutive blocks (first rem ranks get 1 extra if n is not divisible)
  ! counts and displs are multiplied by 3 because each particle has x, y, z
  allocate(recv_counts(0:n_ranks - 1), displs(0:n_ranks - 1))
  base   = n / n_ranks
  rem    = mod(n, n_ranks)
  offset = 0
  do r = 0, n_ranks - 1
    p_count        = base + merge(1, 0, r < rem)
    recv_counts(r) = 3 * p_count
    displs(r)      = 3 * offset
    offset         = offset + p_count
  end do

  local_n = recv_counts(rank) / 3
  i_start = displs(rank) / 3 + 1
  i_end   = i_start + local_n - 1

  allocate(a_local(local_n))
  allocate(r_local(3, local_n), r_all(3, n))

  ! only rank 0 writes output.dat
  if (rank == 0) then
    open(newunit=u_out, file='output.dat', status='replace', action='write')
  end if

  n_steps   = nint(t_end / dt)
  out_every = max(1, nint(dt_out / dt))
  half_dt   = 0.5_dp * dt

  ! initial accelerations for this rank's block
  if (local_n > 0) then
    call compute_accelerations(bodies, a_local, i_start=i_start, i_end=i_end, &
                               theta_in=theta_val, eps_in=eps_val)
  end if

  ! leapfrog integration loop
  do step = 1, n_steps
    ! 1. kick and drift only our own particles using overloaded operators
    do i = i_start, i_end
      bodies(i)%v = bodies(i)%v + a_local(i - i_start + 1) * half_dt
      bodies(i)%p = bodies(i)%p + bodies(i)%v * dt
    end do

    ! 2. copy our updated positions to r_local(3, local_n) and gather all with MPI_Allgatherv
    do i = i_start, i_end
      j = i - i_start + 1
      r_local(1, j) = bodies(i)%p%x
      r_local(2, j) = bodies(i)%p%y
      r_local(3, j) = bodies(i)%p%z
    end do

    call mpi_allgatherv(r_local, 3 * local_n, MPI_DOUBLE_PRECISION, &
                        r_all, recv_counts, displs, MPI_DOUBLE_PRECISION, &
                        MPI_COMM_WORLD)

    ! copy gathered positions back into bodies so every rank can build the same tree
    do i = 1, n
      bodies(i)%p = point3d(r_all(1, i), r_all(2, i), r_all(3, i))
    end do

    ! 3. build the whole tree and compute accelerations only for our block
    if (local_n > 0) then
      call compute_accelerations(bodies, a_local, i_start=i_start, i_end=i_end, &
                                 theta_in=theta_val, eps_in=eps_val)
    end if

    ! 4. kick again for our own particles
    do i = i_start, i_end
      bodies(i)%v = bodies(i)%v + a_local(i - i_start + 1) * half_dt
    end do

    ! rank 0 writes output in the same format as ex1: t p1x p1y p1z ... pnx pny pnz
    if (rank == 0 .and. mod(step, out_every) == 0) then
      write(u_out, '(f12.6)', advance='no') step * dt
      do i = 1, n
        write(u_out, '(3(1x, es15.7))', advance='no') bodies(i)%p%x, bodies(i)%p%y, bodies(i)%p%z
      end do
      write(u_out, *) "" ! next line
    end if
  end do

  if (rank == 0) close(u_out)
  deallocate(bodies, a_local, r_local, r_all, recv_counts, displs)
  call mpi_finalize()

end program ex2_mpi
