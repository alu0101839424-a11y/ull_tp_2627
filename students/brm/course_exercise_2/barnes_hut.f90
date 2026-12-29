! This barnes_hut module implements the Barnes-Hut octree algorithm to compute gravitational
! accelerations in O(N log N) time using the geometry and particle modules from exercise 1.

module barnes_hut
  use kinds, only: dp
  use geometry, only: point3d, vector3d, distance, &
                      operator(+), operator(-), operator(*), operator(/)
  use particle, only: particle3d
  implicit none
  private

  ! Default simulation parameters given in the exercise
  real(dp), parameter, public :: theta = 0.5_dp  ! opening angle
  real(dp), parameter, public :: eps   = 0.01_dp ! softening length
  integer,  parameter         :: max_depth = 50  ! limit for the tree depth

  ! We only expose the node type, default parameters, and tree procedures needed by the main programs
  public :: node
  public :: compute_accelerations
  public :: build_tree, compute_masses, add_acceleration, delete_children

  ! A node of the octree representing a cube in 3D space
  type :: node
    type(point3d) :: centre = point3d(0.0_dp, 0.0_dp, 0.0_dp) ! centre of the cube
    real(dp)      :: size = 0.0_dp                             ! side length of the cube
    integer       :: n_particles = 0                           ! number of particles in the cube
    integer       :: particle = 0                              ! particle index when the node is a leaf
    real(dp)      :: mass = 0.0_dp                             ! total mass of the particles inside
    type(point3d) :: com = point3d(0.0_dp, 0.0_dp, 0.0_dp)     ! centre of mass of the particles inside
    type(node), pointer :: parent => null()
    type(node), pointer :: children(:,:,:) => null()           ! 2x2x2 children, or null in a leaf
  end type node

contains

  ! Computes the accelerations for particles i_start..i_end (or all particles if omitted).
  ! Optional i_start/i_end let the MPI version reuse this exact same subroutine for its own block,
  ! and optional theta_in/eps_in make it easy to test theta=0, eps=0 against exercise 1.
  subroutine compute_accelerations(bodies, a, i_start, i_end, theta_in, eps_in)
    type(particle3d), intent(in) :: bodies(:)
    type(vector3d), intent(out) :: a(:)
    integer, intent(in), optional :: i_start, i_end
    real(dp), intent(in), optional :: theta_in, eps_in

    type(node), pointer :: root
    integer :: i, first_idx, last_idx
    real(dp) :: theta_val, eps_val

    first_idx = 1
    last_idx  = size(bodies)
    if (present(i_start)) first_idx = i_start
    if (present(i_end))   last_idx  = i_end

    theta_val = theta
    eps_val   = eps
    if (present(theta_in)) theta_val = theta_in
    if (present(eps_in))   eps_val   = eps_in

    ! 1. Build the octree and compute total mass and centre of mass of each node
    call build_tree(root, bodies)
    call compute_masses(root, bodies)

    ! 2. walk the tree for each particle in the requested range
    ! each thread writes to its own a(i - first_idx + 1) so there is no race condition
    ! schedule(runtime) lets us compare static vs dynamic via OMP_SCHEDULE without recompiling
    !$omp parallel do default(shared) private(i) schedule(runtime)
    do i = first_idx, last_idx
      a(i - first_idx + 1) = vector3d(0.0_dp, 0.0_dp, 0.0_dp)
      call add_acceleration(root, i, bodies, a(i - first_idx + 1), theta_val, eps_val)
    end do
    !$omp end parallel do

    ! 3. Free all tree memory before returning
    call delete_children(root)
    deallocate(root)
  end subroutine compute_accelerations


  ! Creates a root cube that contains all particles and inserts them one by one
  subroutine build_tree(root, bodies)
    type(node), pointer, intent(out) :: root
    type(particle3d), intent(in) :: bodies(:)

    type(point3d) :: p_min, p_max
    type(vector3d) :: box
    integer :: i

    ! Find the opposite corners of the bounding box containing all particles
    p_min = point3d(minval(bodies%p%x), minval(bodies%p%y), minval(bodies%p%z))
    p_max = point3d(maxval(bodies%p%x), maxval(bodies%p%y), maxval(bodies%p%z))
    box   = p_max - p_min

    allocate(root)
    root%centre = p_min + 0.5_dp * box
    ! Make the cube slightly larger than needed so no particle lies right on its surface
    root%size   = max(1.001_dp * max(box%x, box%y, box%z), tiny(1.0_dp))

    do i = 1, size(bodies)
      call insert_particle(root, i, bodies, 0)
    end do
  end subroutine build_tree


  ! Inserts particle i into the subtree starting at node nd:
  ! - An empty node takes the particle directly
  ! - A leaf that already has a particle is divided into 8 children and both particles move down
  ! - An internal node forwards the particle to the child containing its position
  recursive subroutine insert_particle(nd, i, bodies, depth)
    type(node), target, intent(inout) :: nd
    integer, intent(in) :: i, depth
    type(particle3d), intent(in) :: bodies(:)

    integer :: k(3)

    if (nd%n_particles == 0) then
      nd%particle = i
    else
      if (.not. associated(nd%children)) then
        ! Stop if two particles are almost on top of each other to avoid infinite subdivision
        if (depth >= max_depth) error stop 'Two particles are too close to each other.'
        call subdivide(nd)
        k = child_index(nd, bodies(nd%particle)%p)
        call insert_particle(nd%children(k(1), k(2), k(3)), nd%particle, bodies, depth + 1)
        nd%particle = 0
      end if
      k = child_index(nd, bodies(i)%p)
      call insert_particle(nd%children(k(1), k(2), k(3)), i, bodies, depth + 1)
    end if
    nd%n_particles = nd%n_particles + 1
  end subroutine insert_particle


  ! Divides node nd into eight child cubes with half its side length
  subroutine subdivide(nd)
    type(node), target, intent(inout) :: nd
    integer :: ix, iy, iz
    real(dp) :: half_size
    type(vector3d) :: offset

    half_size = 0.5_dp * nd%size
    allocate(nd%children(2, 2, 2))
    do iz = 1, 2
      do iy = 1, 2
        do ix = 1, 2
          offset = vector3d(real(ix, dp) - 1.5_dp, real(iy, dp) - 1.5_dp, real(iz, dp) - 1.5_dp)
          nd%children(ix, iy, iz)%size   = half_size
          nd%children(ix, iy, iz)%centre = nd%centre + offset * half_size
          nd%children(ix, iy, iz)%parent => nd
        end do
      end do
    end do
  end subroutine subdivide


  ! Returns the indices (1 or 2 along x, y, z) of the child octant of nd that contains pos
  pure function child_index(nd, pos) result(k)
    type(node), intent(in) :: nd
    type(point3d), intent(in) :: pos
    integer :: k(3)

    k(1) = merge(2, 1, pos%x > nd%centre%x)
    k(2) = merge(2, 1, pos%y > nd%centre%y)
    k(3) = merge(2, 1, pos%z > nd%centre%z)
  end function child_index


  ! Computes total mass and centre of mass of every node starting from the leaves.
  ! We convert positions to vectors relative to the origin so we can use our overloaded vector operators.
  recursive subroutine compute_masses(nd, bodies)
    type(node), intent(inout) :: nd
    type(particle3d), intent(in) :: bodies(:)

    type(point3d), parameter :: origin = point3d(0.0_dp, 0.0_dp, 0.0_dp)
    type(vector3d) :: com_sum
    integer :: ix, iy, iz

    if (nd%n_particles == 0) return

    if (.not. associated(nd%children)) then
      nd%mass = bodies(nd%particle)%m
      nd%com  = bodies(nd%particle)%p
    else
      nd%mass = 0.0_dp
      com_sum = vector3d(0.0_dp, 0.0_dp, 0.0_dp)
      do iz = 1, 2
        do iy = 1, 2
          do ix = 1, 2
            associate (child => nd%children(ix, iy, iz))
              call compute_masses(child, bodies)
              nd%mass = nd%mass + child%mass
              com_sum = com_sum + child%mass * (child%com - origin)
            end associate
          end do
        end do
      end do
      if (nd%mass > 0.0_dp) then
        nd%com = origin + com_sum / nd%mass
      end if
    end if
  end subroutine compute_masses


  ! Adds the gravitational acceleration caused by node nd on particle i into acc
  recursive subroutine add_acceleration(nd, i, bodies, acc, theta_val, eps_val)
    type(node), intent(in) :: nd
    integer, intent(in) :: i
    type(particle3d), intent(in) :: bodies(:)
    type(vector3d), intent(inout) :: acc
    real(dp), intent(in) :: theta_val, eps_val

    integer :: ix, iy, iz
    real(dp) :: dist

    if (nd%n_particles == 0) return

    if (.not. associated(nd%children)) then
      ! Leaf node: single particle, skip if it is particle i itself
      if (nd%particle /= i) then
        dist = distance(nd%com, bodies(i)%p)
        acc  = acc + point_mass_acceleration(nd%mass, nd%com - bodies(i)%p, dist, eps_val)
      end if
    else
      dist = distance(nd%com, bodies(i)%p)
      if (nd%size < theta_val * dist) then
        ! Distant enough node (s / d < theta): treat as a single point mass at its centre of mass
        acc = acc + point_mass_acceleration(nd%mass, nd%com - bodies(i)%p, dist, eps_val)
      else
        ! Too close: visit its eight children
        do iz = 1, 2
          do iy = 1, 2
            do ix = 1, 2
              call add_acceleration(nd%children(ix, iy, iz), i, bodies, acc, theta_val, eps_val)
            end do
          end do
        end do
      end if
    end if
  end subroutine add_acceleration


  ! Softened acceleration m * d / (dist^2 + eps^2)^(3/2) using geometry's distance and scalar-vector *
  pure function point_mass_acceleration(mass, d, dist, eps_val) result(acc)
    real(dp), intent(in) :: mass, dist, eps_val
    type(vector3d), intent(in) :: d
    type(vector3d) :: acc

    real(dp) :: r2, r3

    r2  = dist**2 + eps_val**2
    r3  = r2 * sqrt(r2)
    acc = (mass / r3) * d
  end function point_mass_acceleration


  ! Frees the memory of all descendants of node nd recursively
  recursive subroutine delete_children(nd)
    type(node), intent(inout) :: nd
    integer :: ix, iy, iz

    if (.not. associated(nd%children)) return
    do iz = 1, 2
      do iy = 1, 2
        do ix = 1, 2
          call delete_children(nd%children(ix, iy, iz))
        end do
      end do
    end do
    deallocate(nd%children)
  end subroutine delete_children

end module barnes_hut
