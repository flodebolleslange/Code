
!       subroutine euler_iteration(av,g)

! !     This subroutine calculates the fluxes into each cell and then sums them to
! !     update the primary flow properties

! !     Explicitly declare the required variables
!       use types
!       use flux_stencil
!       use smooth_stencil
!       implicit none
!       type(t_appvars), intent(in) :: av
!       type(t_grid), intent(inout) :: g
!       real, dimension(g%ni,g%nj-1) :: mass_i, flux_i
!       real, dimension(g%ni-1,g%nj) :: mass_j, flux_j
!       integer :: ni, nj

! !     Get the block size and store locally for convenience
!       ni = g%ni; nj = g%nj

! !     Setup the continuity equation by calculating the mass flow through
! !     the facets in both the i and j-directions. Store these values in
! !     "mass_i" and "mass_j"
!       mass_i = (g%rovx(:,1:nj-1)+g%rovx(:,2:nj))*g%ly_i/2.0 - (g%rovy(:,1:nj-1)+g%rovy(:,2:nj))*g%lx_i/2.0
!       mass_j = -(g%rovx(1:ni-1,:)+g%rovx(2:ni,:))*g%ly_j/2.0 + (g%rovy(1:ni-1,:)+g%rovy(2:ni,:))*g%lx_j/2.0

! !     Apply the wall boundary condition by checking that two nodes at the
! !     end of a facet are both on a wall, if so then the appropriate mass
! !     flow array is set to have zero flow through that facet
!       where(g%wall(1:ni-1,:) .and. g%wall(2:ni,:)) mass_j = 0.0
!       where(g%wall(:,1:nj-1) .and. g%wall(:,2:nj)) mass_i = 0.0

!       g%ro = g%ro_start
!       g%roe = g%roe_start
!       g%rovx = g%rovx_start
!       g%rovy = g%rovy_start

! !     Update the density with mass fluxes by calling "sum_fluxes"
!       call sum_fluxes(av,mass_i,mass_j,g%area,g%ro,g%dro,g%dt)

! !     Setup the conservation of energy equation by calculating the enthalpy flux
! !     and storing the values in "flux_i" and "flux_j", you will need "mass_i"
! !     and "mass_j" from before
!       flux_i = 0.5 * (g%hstag(:,1:nj-1) + g%hstag(:,2:nj)) * mass_i
!       flux_j = 0.5 * (g%hstag(1:ni-1,:) + g%hstag(2:ni,:)) * mass_j
!       call sum_fluxes(av,flux_i,flux_j,g%area,g%roe,g%droe,g%dt)

! !     Setup the x-momentum equation including momentum flux and pressure forces
!       flux_i = (g%vx(:,1:nj-1)+g%vx(:,2:nj))*mass_i/2.0 + (g%p(:,1:nj-1)+g%p(:,2:nj))*g%ly_i/2.0
!       flux_j = (g%vx(1:ni-1,:)+g%vx(2:ni,:))*mass_j/2.0 - (g%p(1:ni-1,:)+g%p(2:ni,:))*g%ly_j/2.0
!       call sum_fluxes(av,flux_i,flux_j,g%area,g%rovx,g%drovx,g%dt)

! !     Setup the y-momentum equation including momentum flux and pressure forces
!       flux_i = (g%vy(:,1:nj-1)+g%vy(:,2:nj))*mass_i/2.0 - (g%p(:,1:nj-1)+g%p(:,2:nj))*g%lx_i/2.0
!       flux_j = (g%vy(1:ni-1,:)+g%vy(2:ni,:))*mass_j/2.0 + (g%p(1:ni-1,:)+g%p(2:ni,:))*g%lx_j/2.0
!       call sum_fluxes(av,flux_i,flux_j,g%area,g%rovy,g%drovy,g%dt)

! !     Add artificial viscosity by smoothing all of the primary flow variables
!       call smooth_array(av,g%ro, g%cor_ro)
!       call smooth_array(av,g%roe, g%cor_roe)
!       call smooth_array(av,g%rovx, g%cor_rovx)
!       call smooth_array(av,g%rovy, g%cor_rovy)
      
!       end subroutine euler_iteration

! -----------------------------------------------------------------------------

      subroutine multigrid_euler(av,g,bcs,p)
      use types
      use flux_stencil
      use smooth_stencil
      use bconds
      use routines
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), dimension(:), intent(inout) :: g
      type(t_match), intent(in) :: p(:)
      type(t_bconds), intent(inout) :: bcs
      type(t_grid) :: g1, g2
      integer, allocatable, dimension(:) :: i1, i2, j1, j2
      real, allocatable, dimension(:) :: g1dnodero, g2dnodero, g1dnoderovx, g2dnoderovx,&
       g1dnoderovy, g2dnoderovy, g1dnoderoe, g2dnoderoe
      integer :: m, n, step, n1, n2, nn1, nn2, n2_next, ni, nj
      real :: s, x1, y1, x2, y2, x2_next, y2_next, d_curr, d_next

      do n=1,av%nn
      !     Get the block size and store locally for convenience
            ni = g(n)%ni; nj = g(n)%nj
            ! allocate arrays for fluxes

      !     Setup the continuity equation by calculating the mass flow through
      !     the facets in both the i and j-directions. Store these values in
      !     "mass_i" and "mass_j"
            g(n)%mass_i = (g(n)%rovx(:,1:nj-1)+g(n)%rovx(:,2:nj))*g(n)%ly_i/2.0&
            - (g(n)%rovy(:,1:nj-1)+g(n)%rovy(:,2:nj))*g(n)%lx_i/2.0
            g(n)%mass_j = -(g(n)%rovx(1:ni-1,:)+g(n)%rovx(2:ni,:))*g(n)%ly_j/2.0&
            + (g(n)%rovy(1:ni-1,:)+g(n)%rovy(2:ni,:))*g(n)%lx_j/2.0

      !     Apply the wall boundary condition by checking that two nodes at the
      !     end of a facet are both on a wall, if so then the appropriate mass
      !     flow array is set to have zero flow through that facet
            where(g(n)%wall(1:ni-1,:) .and. g(n)%wall(2:ni,:)) g(n)%mass_j = 0.0
            where(g(n)%wall(:,1:nj-1) .and. g(n)%wall(:,2:nj)) g(n)%mass_i = 0.0

            g(n)%ro = g(n)%ro_start
            g(n)%roe = g(n)%roe_start
            g(n)%rovx = g(n)%rovx_start
            g(n)%rovy = g(n)%rovy_start

      !     Update the density with mass fluxes by calling "sum_fluxes"
            call sum_fluxes(av,g(n)%mass_i,g(n)%mass_j,g(n)%area,g(n)%ro,g(n)%dro,g(n)%dnodero,g(n)%dt)

      !     Setup the conservation of energy equation by calculating the enthalpy flux
      !     and storing the values in "flux_i" and "flux_j", you will need "mass_i"
      !     and "mass_j" from before
            g(n)%flux_i = 0.5 * (g(n)%hstag(:,1:nj-1) + g(n)%hstag(:,2:nj)) * g(n)%mass_i
            g(n)%flux_j = 0.5 * (g(n)%hstag(1:ni-1,:) + g(n)%hstag(2:ni,:)) * g(n)%mass_j
            call sum_fluxes(av,g(n)%flux_i,g(n)%flux_j,g(n)%area,g(n)%roe,g(n)%droe,g(n)%dnoderoe,g(n)%dt)

      !     Setup the x-momentum equation including momentum flux and pressure forces
            g(n)%flux_i = (g(n)%vx(:,1:nj-1)+g(n)%vx(:,2:nj))*g(n)%mass_i/2.0&
            + (g(n)%p(:,1:nj-1)+g(n)%p(:,2:nj))*g(n)%ly_i/2.0
            g(n)%flux_j = (g(n)%vx(1:ni-1,:)+g(n)%vx(2:ni,:))*g(n)%mass_j/2.0&
            - (g(n)%p(1:ni-1,:)+g(n)%p(2:ni,:))*g(n)%ly_j/2.0
            call sum_fluxes(av,g(n)%flux_i,g(n)%flux_j,g(n)%area,g(n)%rovx,g(n)%drovx,g(n)%dnoderovx,g(n)%dt)

      !     Setup the y-momentum equation including momentum flux and pressure forces
            g(n)%flux_i = (g(n)%vy(:,1:nj-1)+g(n)%vy(:,2:nj))*g(n)%mass_i/2.0&
            - (g(n)%p(:,1:nj-1)+g(n)%p(:,2:nj))*g(n)%lx_i/2.0
            g(n)%flux_j = (g(n)%vy(1:ni-1,:)+g(n)%vy(2:ni,:))*g(n)%mass_j/2.0&
            + (g(n)%p(1:ni-1,:)+g(n)%p(2:ni,:))*g(n)%lx_j/2.0
            call sum_fluxes(av,g(n)%flux_i,g(n)%flux_j,g(n)%area,g(n)%rovy,g(n)%drovy,g(n)%dnoderovy,g(n)%dt)
            call apply_bconds(av,g,bcs,p)
      end do

      do n=1,av%nn
!     Update the solution by adding the changes at the nodes "dnode" to the flow
!     property "prop"
            g(n)%ro = g(n)%ro + g(n)%dnodero
            g(n)%rovx = g(n)%rovx + g(n)%dnoderovx
            g(n)%rovy = g(n)%rovy + g(n)%dnoderovy
            g(n)%roe = g(n)%roe + g(n)%dnoderoe
      end do

      do n=1,av%nn
! !     Add artificial viscosity by smoothing all of the primary flow variables
            call smooth_array(av,g(n)%ro, g(n)%cor_ro)
            call smooth_array(av,g(n)%roe, g(n)%cor_roe)
            call smooth_array(av,g(n)%rovx, g(n)%cor_rovx)
            call smooth_array(av,g(n)%rovy, g(n)%cor_rovy)
      end do

      end subroutine multigrid_euler


