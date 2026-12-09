      
      subroutine set_secondary(av,g)

!     This subroutine calculates the secondary flow variables from the primary
!     ones at every node

      use types
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), intent(inout) :: g
      integer :: ni, nj

!     The primary flow variables are "ro", "roe", "rovx" and "rovy", these are 
!     the conserved quantities within the Euler equations. Write the code to
!     calculate the secondary flow variables which are the velocity components
!     "vx" and "vy", the static pressure "p" and the stagnation enthalpy
!     "hstag". These are needed at every timestep, there is no need for any 
!     loops as the operations can be performed elementwise, although you may
!     wish to define some intermediate variables to improve readability.

      ni = g%ni; nj = g%nj
      g%vx = g%rovx / g%ro
      g%vy = g%rovy / g%ro
      g%hstag = (g%roe/g%ro - 0.5*(g%vx**2+g%vy**2))/av%cv*av%cp+0.5*(g%vx**2+g%vy**2)
      g%p = g%ro * av%rgas * (g%roe/g%ro - 0.5*(g%vx**2+g%vy**2))/av%cv
      ! prevent unphysical flow in the case of strong transient
      g%p = max(g%p,0.0)
      g%ro = max(g%ro,0.0)
      g%t_stag_cell = (g%hstag(1:ni-1,1:nj-1)+g%hstag(2:ni,1:nj-1)+&
      g%hstag(1:ni-1,2:nj)+g%hstag(2:ni,2:nj))/4.0/av%cp

      end subroutine set_secondary