
      subroutine check_stop(av,g)
      use types
      implicit none
      type(t_appvars), intent(in) :: av
      type(t_grid), dimension(:), intent(inout) :: g
      integer :: ifstop, n

      interface
          subroutine write_output(av,g,outtype)
            use types
            implicit none
            type(t_appvars), intent(in) :: av
            type(t_grid), dimension(:), intent(in) :: g
            integer, intent(in) :: outtype
          end subroutine write_output
      end interface

!     This subroutine checks for divergence in the calculation by the presence
!     of NaNs in the density field

!     Explicitly declare the required variables

!     Check the stop file
      open(unit=11,file='stopit')
      read(11,*) ifstop; close(11);

!     Check for NaNs in the density
      do n=1,av%nn
      if(isnan(sum(g(n)%ro))) then
          ifstop = 2
          write(6,*) 'NaN detected, stopping the solver'
      end if
      end do
     
!     Write output file if stop file is not zero
      if(ifstop > 1) then
          write(6,*) '"ifstop" modified, writing an output'
          call write_output(av,g,3)
      end if
 
!     Finish the calculation if stop file equals 2
      if(ifstop == 2) then
          write(6,*) 'Solver stopped prematurely'
          stop
      end if

!     Reset the stop file      
      ifstop = 0
      open(unit=11,file='stopit')      
      write(11,*) ifstop; close(11);

      end subroutine check_stop


