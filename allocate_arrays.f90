      
      subroutine allocate_arrays(av,g,bcs,p)

!     Allocate memory for all arrays in the grid and bcs datatype, this has been
!     completed for the basic solver. If you add further arrays to the code in
!     the extensions you will need to allocate them here.

!     Explicitly declare the required variables
      use types
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), dimension(av%nn), intent(inout) :: g
      type(t_bconds), intent(inout) :: bcs
      type(t_match), allocatable, intent(out) :: p(:)
      integer :: ni, nj, m, n

      do n=1,av%nn

      !     Copy the mesh size to the grid datatype
            ni = g(n)%ni; nj = g(n)%nj;

      !     Wall flag array
            allocate(g(n)%wall(ni,nj))

      !     Node coordinates in the mesh
            allocate(g(n)%x(ni,nj),g(n)%y(ni,nj))

      !     Cell areas and projected side lengths at the centre of each respectively
            allocate(g(n)%area(ni-1,nj-1),g(n)%lx_i(ni,nj-1),g(n)%ly_i(ni,nj-1), &
            g(n)%lx_j(ni-1,nj),g(n)%ly_j(ni-1,nj))
            allocate(g(n)%l_min(ni-1,nj-1),g(n)%dt_total(ni-1,nj-1),g(n)%dt(ni-1,nj-1))

      !     Primary flow variables in the mesh
            allocate(g(n)%ro(ni,nj),g(n)%rovx(ni,nj),g(n)%rovy(ni,nj),g(n)%roe(ni,nj))
            allocate(g(n)%cor_ro(ni,nj),g(n)%cor_rovx(ni,nj),g(n)%cor_rovy(ni,nj),g(n)%cor_roe(ni,nj))

      !     Cell centred primary increments
            allocate(g(n)%dro(ni-1,nj-1),g(n)%drovx(ni-1,nj-1), &
            g(n)%drovy(ni-1,nj-1),g(n)%droe(ni-1,nj-1),g(n)%t_stag_cell(ni-1,nj-1))

      !     Secondary variables stored at the nodes for convenience
            allocate(g(n)%p(ni,nj),g(n)%hstag(ni,nj),g(n)%vx(ni,nj),g(n)%vy(ni,nj))

            allocate(g(n)%dnodero(ni,nj),g(n)%dnoderovx(ni,nj),&
            g(n)%dnoderovy(ni,nj),g(n)%dnoderoe(ni,nj))
            allocate(g(n)%mass_i(g(n)%ni,g(n)%nj-1),g(n)%flux_i(g(n)%ni,g(n)%nj-1),&
            g(n)%mass_j(g(n)%ni-1,g(n)%nj),g(n)%flux_j(g(n)%ni-1,g(n)%nj))

      end do

!     Arrays to store static conditions at the inlet plane
      allocate(bcs%ro(g(bcs%n_in)%nj),bcs%p(g(bcs%n_in)%nj))

      do m=1,av%nm
            allocate(p(m)%i_1(p(m)%nk),p(m)%j_1(p(m)%nk),p(m)%i_2(p(m)%nk), &
            p(m)%j_2(p(m)%nk))
      end do

      end subroutine allocate_arrays

! -----------------------------------------------------------------------------

      subroutine allocate_single_mesh(g)

!     Allocate memory for all arrays in the grid and bcs datatype, this has been
!     completed for the basic solver. If you add further arrays to the code in
!     the extensions you will need to allocate them here.

!     Explicitly declare the required variables
      use types
      implicit none
      type(t_grid), intent(inout) :: g
      integer :: ni, nj

!     Get the size of the mesh and store locally for convenience

      ni = g%ni; nj = g%nj;

!     Copy the mesh size to the grid datatype
      g%ni = ni; g%nj = nj;

!     Wall flag array
      allocate(g%wall(ni,nj))

!     Node coordinates in the mesh
      allocate(g%x(ni,nj),g%y(ni,nj))

!     Cell areas and projected side lengths at the centre of each respectively
      allocate(g%area(ni-1,nj-1),g%lx_i(ni,nj-1),g%ly_i(ni,nj-1), &
          g%lx_j(ni-1,nj),g%ly_j(ni-1,nj))

!     Primary flow variables in the mesh
      allocate(g%ro(ni,nj),g%rovx(ni,nj),g%rovy(ni,nj),g%roe(ni,nj))
      allocate(g%cor_ro(ni,nj),g%cor_rovx(ni,nj),g%cor_rovy(ni,nj),g%cor_roe(ni,nj))

!     Cell centred primary increments
      allocate(g%dro(ni-1,nj-1),g%drovx(ni-1,nj-1), &
          g%drovy(ni-1,nj-1),g%droe(ni-1,nj-1))

!     Secondary variables stored at the nodes for convenience
      allocate(g%p(ni,nj),g%hstag(ni,nj),g%vx(ni,nj),g%vy(ni,nj))

      allocate(g%l_min(ni-1,nj-1),g%dt_total(ni-1,nj-1),g%dt(ni-1,nj-1),g%t_stag_cell(ni-1,nj-1))

      end subroutine allocate_single_mesh


