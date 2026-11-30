      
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
  
      subroutine regen_mesh(av1, av2, bcs, bcs2, geom, g1, g2)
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
      integer mesh_ref

      mesh_ref = av1%mesh_ref
      av2 = av1

!     set grid size in av2
      av2%ni = av1%ni * mesh_ref
      av2%nj = av1%nj * mesh_ref

!         Now the size of the grid is known, the space in memory can be allocated
!         within the grid type. This also ensures the new ni, nj are stored in g2
      call allocate_arrays(av2,g2,bcs2)

!           bcs2 has been created fresh to enable input condition size to change
!           other bconds have not so need to be loaded in
      bcs2%pstag = bcs%pstag
      bcs2%tstag = bcs%tstag
      bcs2%alpha = bcs%alpha
      bcs2%rfin = bcs%rfin
      bcs2%rostag = bcs%rostag
      bcs2%p_out = bcs%p_out

!         Set up the mesh coordinates, interpolated between the geometry curves
      call generate_mesh(geom,g2)

!          g2 is now an empty mesh that needs populating with interpolated
!          values from g1
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%ro,g2%ro)
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%roe,g2%roe)
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%rovx,g2%rovx)
      call interp2D(g1%x,g1%y,g2%x,g2%y,g1%rovy,g2%rovy)
      ! call interp2D(g1%x,g1%y,g2%x,g2%y,g1%dro,g2%dro)
      ! call interp2D(g1%x,g1%y,g2%x,g2%y,g1%droe,g2%droe)
      ! call interp2D(g1%x,g1%y,g2%x,g2%y,g1%drovx,g2%drovx)
      ! call interp2D(g1%x,g1%y,g2%x,g2%y,g1%drovy,g2%drovy)

      call calc_areas(g2)

!     Optional output call to inspect the mesh you have generated
      ! call write_output(av2,g2,1)

!     Check that the areas and projected lengths are correct
      call check_mesh(g2)
      call set_timestep(av2,g2,bcs2)
      
      end subroutine regen_mesh
