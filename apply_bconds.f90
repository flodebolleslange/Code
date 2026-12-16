module bconds
contains
      
      subroutine apply_bconds(av,g,bcs,p)

!     This subroutine applies both the inlet and outlet boundary conditions, as
!     it modifies both the primary and secondary flow variables they must be
!     calculated first
!     also applies sub-mesh boundary conditions i.e. patching blocks together

!     Explicitly declare the required variables
      use types
      use routines
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), dimension(:), intent(inout) :: g
      type(t_bconds), intent(inout) :: bcs
      type(t_match), intent(in) :: p(:)
      type(t_grid) :: g1, g2
      integer, allocatable, dimension(:) :: i1, i2, j1, j2
      real, allocatable, dimension(:) :: g1ro, g2ro, g1rovx, g2rovx, g1rovy, g2rovy, g1roe, g2roe
      real, allocatable, dimension(:) :: g1dnodero, g2dnodero, g1dnoderovx, g2dnoderovx,&
       g1dnoderovy, g2dnoderovy, g1dnoderoe, g2dnoderoe
      integer :: m, n, step, n1, n2, nn1, nn2, n2_next
      real :: s, x1, y1, x2, y2, x2_next, y2_next, d_curr, d_next

!     At the inlet boundary the change in density is driven towards "rostag",
!     which is then used to obtain the other flow properties to match the
!     specified stagnation pressure, temperature and flow angle. 
      bcs%rostag = bcs%pstag / (av%rgas * bcs%tstag)

!     To help prevent instabilities forming at the inlet boundary condition the 
!     changes in inlet density are relaxed by a factor "rfin" normally set to 
!     0.25 but it can be reduced further.

!     It is also worth checking if "ro" is greater than "rostag" and limiting 
!     the values to be slightly less than "rostag". This can prevent the solver 
!     crashing during severe transients.
      if(av%nstepmesh == 1) then
          bcs%ro = g(bcs%n_in)%ro(1,:)
      else
          bcs%ro = bcs%rfin * g(bcs%n_in)%ro(1,:) + (1 - bcs%rfin) * bcs%ro
      !     write(6,*) bcs%ro
      endif
      bcs%ro = min(bcs%ro,0.9999 * bcs%rostag)

! !     Calculate "p(1,:)", "rovx(1,:)", "rovy(1,:)" and "roe(1,:)" from the inlet 
! !     "ro(:)", "pstag", "tstag" and "alpha". Also set "vx(1,:)", "vy(1,:)" and 
! !     "hstag(1,:)"

      g(bcs%n_in)%hstag(1,:) = av%cp * bcs%tstag

      g(bcs%n_in)%vx(1,:) = sqrt( max(0.0, 2.0 * av%cp * bcs%tstag * (1.0 - (bcs%ro / bcs%rostag)**(av%gam - 1.0))) )
      g(bcs%n_in)%vy(1,:) = g(bcs%n_in)%vx(1,:) * sin(bcs%alpha)
      g(bcs%n_in)%vx(1,:) = g(bcs%n_in)%vx(1,:) * cos(bcs%alpha)
      
      g(bcs%n_in)%ro(1,:) = bcs%ro
      g(bcs%n_in)%rovx(1,:) = bcs%ro * g(bcs%n_in)%vx(1,:)
      g(bcs%n_in)%rovy(1,:) = bcs%ro * g(bcs%n_in)%vy(1,:)
      g(bcs%n_in)%roe(1,:)  = (av%cv*bcs%tstag*(bcs%ro/bcs%rostag)**(av%gam-1.0)&
       + 0.5 * (g(bcs%n_in)%vx(1,:)**2 + g(bcs%n_in)%vy(1,:)**2))*bcs%ro
      
      ! get pressure from ideal gas equation
      ! g(bcs%n_in)%p(1,:) = bcs%ro * av%rgas * bcs%tstag * (bcs%ro / bcs%rostag)**(av%gam - 1.0)
      
      ! Outlet static pressure
      g(bcs%n_out)%p(g(bcs%n_out)%ni,:) = bcs%p_out
      ! set roe so that apply bconds doesn't overwrite the pressure value
      g(bcs%n_out)%roe(g(bcs%n_out)%ni,:) = bcs%p_out / (av%gam - 1.0) + &
      0.5 * (g(bcs%n_out)%rovx(g(bcs%n_out)%ni,:)**2 + g(bcs%n_out)%rovy(g(bcs%n_out)%ni,:)**2)&
      / g(bcs%n_out)%ro(g(bcs%n_out)%ni,:)

      ! ensure that mesh boundaries have consistent properties
      ! this is effectively cross-mesh smoothing
      do m=1,av%nm
            i1 = p(m)%i_1
            j1 = p(m)%j_1
            i2 = p(m)%i_2
            j2 = p(m)%j_2
            g1 = g(p(m)%n_1)
            g2 = g(p(m)%n_2)
            allocate(g1ro(size(i1)))
            allocate(g2ro(size(i2)))
            allocate(g1rovx(size(i1)))
            allocate(g2rovx(size(i2)))
            allocate(g1rovy(size(i1)))
            allocate(g2rovy(size(i2)))
            allocate(g1roe(size(i1)))
            allocate(g2roe(size(i2)))

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%ro,g1ro)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%ro,g2ro)
            do n=1,size(i1)
                  g1%ro(i1(n),j1(n)) = 0.5*g1%ro(i1(n),j1(n))+0.5*g1ro(n)
            end do
            do n=1,size(i2)
                  g2%ro(i2(n),j2(n)) = 0.5*g2%ro(i2(n),j2(n))+0.5*g2ro(n)
            end do

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%rovx,g1rovx)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%rovx,g2rovx)
            do n=1,size(i1)
                  g1%rovx(i1(n),j1(n)) = 0.5*g1%rovx(i1(n),j1(n))+0.5*g1rovx(n)
            end do
            do n=1,size(i2)
                  g2%rovx(i2(n),j2(n)) = 0.5*g2%rovx(i2(n),j2(n))+0.5*g2rovx(n)
            end do

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%rovy,g1rovy)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%rovy,g2rovy)
            do n=1,size(i1)
                  g1%rovy(i1(n),j1(n)) = 0.5*g1%rovy(i1(n),j1(n))+0.5*g1rovy(n)
            end do
            do n=1,size(i2)
                  g2%rovy(i2(n),j2(n)) = 0.5*g2%rovy(i2(n),j2(n))+0.5*g2rovy(n)
            end do

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%roe,g1roe)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%roe,g2roe)
            do n=1,size(i1)
                  g1%roe(i1(n),j1(n)) = 0.5*g1%roe(i1(n),j1(n))+0.5*g1roe(n)
            end do
            do n=1,size(i2)
                  g2%roe(i2(n),j2(n)) = 0.5*g2%roe(i2(n),j2(n))+0.5*g2roe(n)
            end do

            g(p(m)%n_1) = g1
            g(p(m)%n_2) = g2

            deallocate(g1ro)
            deallocate(g2ro)
            deallocate(g1rovx)
            deallocate(g2rovx)
            deallocate(g1rovy)
            deallocate(g2rovy)
            deallocate(g1roe)
            deallocate(g2roe)
      end do

      do m=1,av%nm
            i1 = p(m)%i_1
            j1 = p(m)%j_1
            i2 = p(m)%i_2
            j2 = p(m)%j_2
            g1 = g(p(m)%n_1)
            g2 = g(p(m)%n_2)
            allocate(g1dnodero(size(i1)))
            allocate(g2dnodero(size(i2)))
            allocate(g1dnoderovx(size(i1)))
            allocate(g2dnoderovx(size(i2)))
            allocate(g1dnoderovy(size(i1)))
            allocate(g2dnoderovy(size(i2)))
            allocate(g1dnoderoe(size(i1)))
            allocate(g2dnoderoe(size(i2)))

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%dnodero,g1dnodero)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%dnodero,g2dnodero)
            do n=1,size(i1)
                  g1%dnodero(i1(n),j1(n)) = 0.5*g1%dnodero(i1(n),j1(n))+0.5*g1dnodero(n)
            end do
            do n=1,size(i2)
                  g2%dnodero(i2(n),j2(n)) = 0.5*g2%dnodero(i2(n),j2(n))+0.5*g2dnodero(n)
            end do

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%dnoderovx,g1dnoderovx)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%dnoderovx,g2dnoderovx)
            do n=1,size(i1)
                  g1%dnoderovx(i1(n),j1(n)) = 0.5*g1%dnoderovx(i1(n),j1(n))+0.5*g1dnoderovx(n)
            end do
            do n=1,size(i2)
                  g2%dnoderovx(i2(n),j2(n)) = 0.5*g2%dnoderovx(i2(n),j2(n))+0.5*g2dnoderovx(n)
            end do

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%dnoderovy,g1dnoderovy)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%dnoderovy,g2dnoderovy)
            do n=1,size(i1)
                  g1%dnoderovy(i1(n),j1(n)) = 0.5*g1%dnoderovy(i1(n),j1(n))+0.5*g1dnoderovy(n)
            end do
            do n=1,size(i2)
                  g2%dnoderovy(i2(n),j2(n)) = 0.5*g2%dnoderovy(i2(n),j2(n))+0.5*g2dnoderovy(n)
            end do

            call mesh_patch(i1,i2,j1,j2,g1,g2,g2%dnoderoe,g1dnoderoe)
            call mesh_patch(i2,i1,j2,j1,g2,g1,g1%dnoderoe,g2dnoderoe)
            do n=1,size(i1)
                  g1%dnoderoe(i1(n),j1(n)) = 0.5*g1%dnoderoe(i1(n),j1(n))+0.5*g1dnoderoe(n)
            end do
            do n=1,size(i2)
                  g2%dnoderoe(i2(n),j2(n)) = 0.5*g2%dnoderoe(i2(n),j2(n))+0.5*g2dnoderoe(n)
            end do

            g(p(m)%n_1) = g1
            g(p(m)%n_2) = g2

            deallocate(g1dnodero)
            deallocate(g2dnodero)
            deallocate(g1dnoderovx)
            deallocate(g2dnoderovx)
            deallocate(g1dnoderovy)
            deallocate(g2dnoderovy)
            deallocate(g1dnoderoe)
            deallocate(g2dnoderoe)
      end do

      end subroutine apply_bconds

end module bconds

! -----------------------------------------------------------------------------