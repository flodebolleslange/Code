      
      subroutine generate_mesh(geom,g)

!     Create cells of the mesh to cover the domain defined by geometry curves,
!     the values of the node coordinates, x(i,j) and y(i,j) are stored in "g"

!     Explicitly declare the required variables
      use types
      use routines
      implicit none
      type(t_geometry), intent(in) :: geom
      type(t_grid), intent(inout) :: g
      real :: si_a(geom%ni_a), si_b(geom%ni_b), si(g%ni)
      integer :: ni, nj, n

!     Get the size of the mesh and store locally for convenience
      ni = g%ni; nj = g%nj;

!     find non-dimensional distances along the wall
      call dist(geom%x_a,geom%y_a,1,si_a)
      call dist(geom%x_b,geom%y_b,1,si_b)
      call linspace(0.0,1.0,si)

!     rescale the non-dimensional boundaries to the mesh scale
      call interp(si_a,geom%x_a,si,g%x(:,1))
      call interp(si_a,geom%y_a,si,g%y(:,1))
      call interp(si_b,geom%x_b,si,g%x(:,nj))
      call interp(si_b,geom%y_b,si,g%y(:,nj))

!     Calculate the coordinates of all the intermediate points within the mesh.
!     Create a new vector of non-dimensional spacings in the j-direction using 
!     "linspace", loop over the mesh in the i-direction and calculate the
!     intermediate coordinates from a weighted sum of the two boundaries
      do n=1,ni
            call linspace(g%x(n,1),g%x(n,nj),g%x(n,1:nj))
            call linspace(g%y(n,1),g%y(n,nj),g%y(n,1:nj))
      end do

!     In all of the test cases for the basic solver the the "j = 1" and "j = nj"
!     boundaries are walls, for the extensions you may need to return to this
!     and communicate the position of the walls to the solver in a more 
!     flexible way. The "wall" variable is an "ni * nj" logical array where 
!     "true" indicates the node is on a wall.
      g%wall = .false.
      g%wall(:,[1,g%nj]) = .true.

!     Print that the mesh has been created
      ! write(6,*) 'Interpolated mesh from the bounding geometry curves'
      ! write(6,*) g%x(5,:)

      end subroutine generate_mesh

! -----------------------------------------------------------------------------
      subroutine weighted_mesh(wi, wj, geom, g)

      use types
      use routines
      implicit none
      real, intent(in) :: wi(:), wj(:)
      type(t_geometry), intent(in) :: geom
      type(t_grid), intent(inout) :: g
      real :: si_a(geom%ni_a), si_b(geom%ni_b)
      integer :: ni, nj, n

      ni = g%ni; nj = g%nj;

      ! get boundaries
      call dist(geom%x_a,geom%y_a,1,si_a)
      call dist(geom%x_b,geom%y_b,1,si_b)

      ! map boundaries onto new grid
      call interp(si_a,geom%x_a,wi,g%x(:,1))
      call interp(si_a,geom%y_a,wi,g%y(:,1))
      call interp(si_b,geom%x_b,wi,g%x(:,nj))
      call interp(si_b,geom%y_b,wi,g%y(:,nj))

      do n=1,ni
            g%x(n,:) = g%x(n,1) + wj*(g%x(n,1)-g%x(n,nj))
            g%y(n,:) = g%y(n,1) + wj*(g%y(n,1)-g%y(n,nj))
            ! call linspace(g%x(n,1),g%x(n,nj),g%x(n,1:nj))
            ! call linspace(g%y(n,1),g%y(n,nj),g%y(n,1:nj))
      end do

      g%wall = .false.
      g%wall(:,[1,g%nj]) = .true.

      end subroutine weighted_mesh

! -----------------------------------------------------------------------------
  
      subroutine regen_mesh(av1, av2, bcs, bcs2, geom, g1, g2, k)
      ! takes the current mesh and downsizes the cells
      ! g1 is the current mesh, g2 is the future mesh
      use types
      use routines
      implicit none
      type(t_appvars), intent(in) :: av1
      type(t_appvars), intent(out) :: av2
      type(t_bconds), intent(in) :: bcs
      type(t_bconds), intent(out) :: bcs2
      type(t_geometry), intent(in) :: geom
      type(t_grid), intent(in) :: g1
      type(t_grid), intent(out) :: g2
      integer, intent(in) :: k
      real, dimension(g1%ni) :: wi
      real, dimension(g1%nj) :: wj
      real, dimension(g1%ni*av1%mesh_ref) :: si
      real, dimension(g1%nj*av1%mesh_ref) :: sj
      real :: si_a(geom%ni_a), si_b(geom%ni_b)
      integer mesh_ref, n, n2, m, ni, nj, ni2, nj2
      real wi_sum, wj_sum, wi_cum, wj_cum, target_weight, frac, weight

      mesh_ref = av1%mesh_ref
      av2 = av1
      weight = 3

!     set grid size in av2
      av2%ni = av1%ni * mesh_ref
      av2%nj = av1%nj * mesh_ref
      ni = av1%ni
      nj = av1%nj
      ni2 = av2%ni
      nj2 = av2%nj

!         Now the size of the grid is known, the space in memory can be allocated
!         within the grid type. This also ensures the new ni, nj are stored in g2
      call allocate_single_mesh(g2)

!         Set up the mesh coordinates, interpolated between the geometry curves
      ! gen mesh is linear, this is getting recreated with an adaptive mesh

      ! find max residual for each column and row
      do n=1,ni-1
            wi(n+1) = maxval(abs(g1%dro(n,:)))
      end do
      do n=1, nj-1
            wj(n+1) = maxval(abs(g1%dro(:,n)))
      end do

      ! weight residuals to prevent aggressive clustering
      ! this gives the distance in old cells per new cell
      wi(1) = 0
      wi = (1+weight*(wi/maxval(wi))**0.5)
      wi(1) = 0
      wi_sum = sum(wi)
      wi_cum = 0
      do n=1,ni-1
            wi_cum = wi_cum + wi(n+1)
            wi(n+1) = wi_cum/wi_sum
      end do
      n=1
      do n2=1,ni2
            ! how far through the sequence are we?
            target_weight = real(n2)/real(ni2)

            ! if we've reached the target weight, move to the next old cell
            do while (wi(n)<target_weight .and. n<ni)
                  n = n+1
            end do
            if (n<ni) then
                  ! find out what fraction of the old cell the current weight takes up
                  frac = (target_weight - wi(n)) / (wi(n+1) - wi(n))
                  ! assign grid position
                  si(n2) = frac*((real(n+1)-real(n))/real(ni))+real(n)/real(ni)
            else
                  si(n2) = 1.0
            end if
      end do
      write(6,*) wi

      wj(1) = 0
      wj = (1+weight*(wj/maxval(wj))**0.5)
      wj(1) = 0
      wj_sum = sum(wj)
      wj_cum = 0
      do n=1,nj-1
            wj_cum = wj_cum + wj(n+1)
            wj(n+1) = wj_cum/wj_sum
      end do
      write(6,*) wj

      n=1
      do n2=1,nj2
            ! how far through the sequence are we?
            target_weight = real(n2)/real(nj2)

            ! if we've reached the target weight, move to the next old cell
            do while (wj(n)<target_weight .and. n<nj)
                  n = n+1
            end do
            ! find out what fraction of the old cell the current weight takes up
            frac = (target_weight - wj(n)) / (wj(n) - wj(n-1))
            ! assign grid position
            sj(n2) = frac*((real(n+1)-real(n))/real(nj))+real(n)/real(nj)
      end do

      do n=1,ni2
            g2%x(n,:) = g2%x(n,1) + sj*(-g2%x(n,1)+g2%x(n,nj2))
            g2%y(n,:) = g2%y(n,1) + sj*(-g2%y(n,1)+g2%y(n,nj2))
            ! write(6,*) g2%y(n,:)
            ! call linspace(g%x(n,1),g%x(n,nj),g%x(n,1:nj))
            ! call linspace(g%y(n,1),g%y(n,nj),g%y(n,1:nj))
      end do

      ! get boundaries
      call dist(geom%x_a,geom%y_a,1,si_a)
      call dist(geom%x_b,geom%y_b,1,si_b)

      ! map boundaries onto new grid
      call interp(si_a,geom%x_a,si,g2%x(:,1))
      call interp(si_a,geom%y_a,si,g2%y(:,1))
      call interp(si_b,geom%x_b,si,g2%x(:,nj2))
      call interp(si_b,geom%y_b,si,g2%y(:,nj2))

      g2%wall = .false.
      if (all(g1%wall(1,:))) then
            g2%wall(1,:)=.true.
      end if
      if (all(g1%wall(ni,:))) then
            g2%wall(ni2,:)=.true.
      end if
      if (all(g1%wall(:,1))) then
            g2%wall(:,1)=.true.
      end if
      if (all(g1%wall(:,nj))) then
            g2%wall(:,nj2)=.true.
      end if

      call calc_areas(g2)
      call check_mesh(g2)

!          g2 is now an empty mesh that needs populating with interpolated
!          values from g1
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%ro,g2%ro)
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%roe,g2%roe)
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%rovx,g2%rovx)
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%rovy,g2%rovy)

!     Optional output call to inspect the mesh you have generated
      ! call write_output(av2,g2,1)

      call set_secondary(av2,g2)
      call set_timestep(av2,g2,bcs)
      call write_output(av2,g2,1)
      
      end subroutine regen_mesh

!     -------------------------------------------------------------------------

      subroutine generate_multigrid_mesh(av,av2,bcs,bcs2,geom,g)

      use types
      use routines
      implicit none
      type(t_appvars), intent(inout) :: av
      type(t_appvars), intent(out) :: av2
      type(t_bconds), intent(in) :: bcs
      type(t_bconds), intent(out) :: bcs2
      type(t_geometry), intent(in) :: geom
      type(t_grid), dimension(:), intent(inout) :: g
      type(t_grid) :: g2
      real :: si_a(geom%ni_a), si_b(geom%ni_b)
      integer :: n
      
      do n=1,av%nn
      call regen_mesh(av, av2, bcs, bcs2, geom, g(n), g2, n)
            g(n) = g2
      end do
!     bcs2 has been created fresh to enable input condition size to change.
!     other bconds have not so need to be loaded in
      bcs2%pstag = bcs%pstag
      bcs2%tstag = bcs%tstag
      bcs2%alpha = bcs%alpha
      bcs2%rfin = bcs%rfin
      bcs2%rostag = bcs%rostag
      bcs2%p_out = bcs%p_out
      bcs2%n_in = bcs%n_in
      bcs2%n_out = bcs%n_out
!     Arrays to store static conditions at the inlet plane
      allocate(bcs2%ro(g(bcs%n_in)%nj),bcs2%p(g(bcs%n_in)%nj))

      av%nstepmesh = 1
      ! finer mesh should get lower dmax
      av%d_max = av%d_max_final * av%mesh_ref ** (av%nmeshmax-av%nmesh)
      av%d_avg = av%d_avg_final * av%mesh_ref ** (av%nmeshmax-av%nmesh)
      ! cfl_scale = av%mesh_ref*2
      ! av%sfac = av%sfac/(cfl_scale)
      ! av%cfl = av%cfl/(cfl_scale)

      end subroutine generate_multigrid_mesh