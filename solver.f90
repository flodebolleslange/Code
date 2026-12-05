
      program solver

!     The main body of the CFD solver, calls all subroutines to march towards a
!     flow solution

!     Change to the directory you want to run your case within and execute with
!     "path_to_solver/solver.x < input_casename.txt" to run with screen output
!     or "path_to_solver/solver.x < input_casename.txt > log_casename.txt &" to
!     run in the background

!     Use derived data types defined in a separate module
      use types

!     Don't use historical implicit variable naming
      implicit none

!     Explicitly declare the required variables
      type(t_appvars) :: av, av2
      type(t_bconds) :: bcs, bcs2
      type(t_match) :: p
      type(t_geometry) :: geom
      type(t_grid), allocatable, dimension(:) :: g
      type(t_grid), allocatable :: g2
      real :: d_max = 1, d_avg = 1, cfl_scale
      integer :: nstep, nconv = 10, ncheck = 10, nrkuts, nrkut, n

!     Read in the data on the run settings
      call read_settings(av,bcs)

!     Read in the case geometry
      call read_geom(av,geom)

!     Determine whether to generate the mesh within this Fortran program or read
!     it directly from a binary file written in Python
      if(av%ni /= -1) then

!         Now the size of the grid is known, the space in memory can be 
!         allocated within the grid type
          ! not updated
          call allocate_arrays(av,g,bcs)

!         Set up the mesh coordinates, interpolated between the geometry curves
          ! not updated
          call generate_mesh(geom,g)

      else 

!         Read the mesh coordinates directly from file - used for extension
          call read_mesh(av,g,bcs,p)

      end if

      do n=1,av%nn
            call calc_areas(g(n))
            call check_mesh(g(n))
      end do

!     Optional output call to inspect the mesh you have generated
      ! call write_output(av,g,1)

!     Calculate the initial guess of the flowfield in the domain. There are two
!     options that can be chosen with the input argument "guesstype":
!         1. Uniform flow properties when "guesstype = 1", this is completed
!            for you already, it will allow you to get the solver started but
!            convergence will take more iterations.
!         2. A 1D varying flowfield when "guesstype = 2", assuming isentropic
!            flow in the i-direction allows a calculation of a better
!            approximation to the converged flowfield and so the time to
!            solution will be reduced. You will need to complete this option.

      ! flow guess to do
      call flow_guess(av,g,bcs,2)
      ! set secondary not updated
      do n=1,av%nn
      call set_secondary(av,g(n))
      end do

!     Optional output call to inspect the initial guess of the flowfield
      ! write output to do
      call write_output(av,g,3)

!     Set the length of the timestep, initially this is a constant based on a 
!     conservative guess of the mach number
      ! set timestep not updated
      do n=1,av%nn
      call set_timestep(av,g(n),bcs)
      end do

!     Open file to store the convergence history. This is human readable during
!     a long run by using "tail -f conv_example.csv" in a terminal window
      open(unit=3,file='conv_' // av%casename // '.csv')

!     Initialise the "stopit" file, during long runs you can request an output
!     is written by setting the value to 1, or to terminate the calculation if
!     set to 2
      open(unit=11,file='stopit')
      write(11,*) 0; close(11);

!     Start the time stepping do loop for "nsteps". This is now the heart of the
!     program, you should aim to program anything inside this loop to operate as
!     efficiently as you can.

!     set corrections to 0
      do n=1,av%nn
      g(n)%cor_ro = 0
      g(n)%cor_roe = 0
      g(n)%cor_rovx = 0
      g(n)%cor_rovy = 0
      end do
      nrkuts = 4
      av%nstepmesh = 1
      do nstep = 1, av%nsteps
            av%nstep = nstep
            do n=1,av%nn
            g(n)%ro_start = g(n)%ro
            g(n)%roe_start = g(n)%roe
            g(n)%rovx_start = g(n)%rovx
            g(n)%rovy_start = g(n)%rovy
            end do
            av%nstepmesh = av%nstepmesh + 1
            do nrkut = 1,nrkuts
                  do n=1,av%nn
                        g(n)%dt = g(n)%dt_total / (1 + nrkuts - nrkut)
                  end do
                  ! set secondary not upgraded (needed for regen mesh)
                  do n=1,av%nn
                  call set_secondary(av,g(n))
                  end do
                  ! apply bconds complete
                  ! also applies mesh edge stuff
                  call apply_bconds(av,g,bcs)
                  ! euler not upgraded
                  do n=1,av%nn
                  call euler_iteration(av,g(n))
                  end do
            end do

      !         Write out summary every "nconv" steps and update "davg" and "dmax" 
            if(mod(av%nstep,nconv) == 0) then
                  ! check conv not complete
                  call check_conv(av,g,d_avg,d_max)
            end if

      !         Check the solution hasn't diverged or a stop has been requested 
      !         every "ncheck" steps
            if(mod(av%nstep,ncheck) == 0) then
                  ! check stop not complete
                  call check_stop(av,g)
            end if

      !         Check if the mesh needs to be refined and, if so, stop marching
            if(((d_max<av%d_max.and.d_avg<av%d_avg).or.(av%nstepmesh>av%nstepsmesh))&
            .and.(av%nstepsmeshmin<av%nstepmesh)) then
                  if(av%nmesh < av%nmeshmax) then 
                        av%nmesh = av%nmesh + 1
                  else
                        write(6,*) 'Calculation converged in', nstep,'iterations'
                        exit
                  end if
            end if

      end do

!     Calculation finished, call "write_output" to write the final, not 
!     necessarily converged flowfield
      write(6,*) 'Calculation completed after', av%nstep, 'iterations'
      call write_output(av,g,3)
!
!     Close open convergence history file
      close(3)

      end program solver


