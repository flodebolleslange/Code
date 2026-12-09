      
      subroutine set_timestep(av,g,bcs)

!     This subroutine sets a single value for the time step based on the 
!     stagnation speed of sound and the minimum length scale of any element

!     Explicitly declare the required variables
      use types
      implicit none
      type(t_appvars), intent(inout) :: av
      type(t_grid), intent(inout) :: g
      type(t_bconds), intent(in) :: bcs
      integer n

!     Calculate the stagnation speed of sound from the inlet stagnation
!     temperature and gas constants

!     Assume that the maximum flow speed is also equal to "astag". This will 
!     be pessimistic for subsonic flows but may be optimistic for supersonic 
!     flows. In the latter case the length of the time step as determined by 
!     may need to be reduced by improving this routine or varying the CFL number

!     Calculate the timestep using the CFL number and store it in "av%dt"
      g%dt_total = av%cfl*g%l_min/(2*(av%gam*av%rgas*g%t_stag_cell)**0.5)
      !+(g%vx**2+g%vy**2)**0.5
      
!     Print the calculated timestep and some intermediate values
      ! write(6,*) "timestep"

      end subroutine set_timestep


