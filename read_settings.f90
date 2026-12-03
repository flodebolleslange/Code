      subroutine read_settings(av,bcs)
      use types
      implicit none

!     Explicitly declare the required variables
      type(t_appvars), intent(out) :: av
      type(t_bconds), intent(out) :: bcs
      character(len=80) :: tempname
      character(len=80) :: filename
      integer :: input_unit
      character(len=80) :: title

!     Read in the application variables and gas constants, they are in the
!     standard input file which is already assigned to unit 5

!     Read the case name and trim to the required length
      read(5,*) tempname
      av%casename = trim(tempname)

      input_unit = 10
      filename = 'input_' // av%casename
      open(newunit=input_unit, file='C:\Users\simon\Code\4a2-master\Code\' // 'input_' // av%casename // '.txt', status='old', action='read')
      read(input_unit, *) title

      read(input_unit, *) av%gam, av%rgas
      read(input_unit, *) av%cfl, av%sfac, av%fcor, av%d_max
      read(input_unit, *) av%nsteps, av%nstepsmesh, av%nstepsmeshmin
      read(input_unit, *) av%ni, av%nj
      read(input_unit, *) av%nmeshmax, av%mesh_ref

!     You should read in the following variables sequentially and store them in
!     the dervived "av" datatype with the % syntax:
!         gam, rgas
!         cfl, sfac, fcor, d_max
!         nsteps, nstepsmesh
!         ni, nj
!         nmeshmax, mesh_ref

!     Calculate other gas constants used throughout the calculation
      av%cp = av%rgas * av%gam / (av%gam - 1.0)
      av%cv = av%cp / av%gam
      av%fgam = (av%gam - 1.0) / av%gam

!     Scale the smoothing factor and convergence limits by cfl number, the 
!     changes over a timestep should be proportional to dt, which is 
!     proportional to cfl
      av%sfac = av%sfac * av%cfl
      av%d_max = av%d_max * av%cfl
      av%nmesh = 1

!     Average convergence limit on residuals is set to half of the maximum
      av%d_avg = 0.5 * av%d_max
      av%d_avg_final = av%d_avg
      av%d_max_final = av%d_max
      av%d_max = av%d_max_final * av%mesh_ref ** (av%nmeshmax-av%nmesh)
      av%d_avg = av%d_avg_final * av%mesh_ref ** (av%nmeshmax-av%nmesh)

!     Read the inlet boundary condition data and store into the "bcs" datatype
!         pstag, tstag, alpha, rfin
     read(input_unit, *) bcs%pstag, bcs%tstag, bcs%alpha, bcs%rfin

!     Convert the inlet angle to radians
      bcs%alpha = bcs%alpha * 3.14159 / 180.0

!     Calculate the inlet stagnation density "rostag" using p/RT=rho
      bcs%rostag = bcs%pstag /(bcs%tstag * av%rgas)

!     Read the outlet static pressure and store into the "bcs" datatype
      read(input_unit, *) bcs%p_out

!     Print the settings to check they have been read, you can use this syntax
!     anywhere else you want in the program to debug your code
      write(6,*)
      write(6,*) 'Solver begins on ', av%casename, ' case'
      write(6,*)
      write(6,*) 'Read application variables from file'
      write(6,*) '  rgas =', av%rgas, 'cp =', av%cp, 'cv =', av%cv
      write(6,*) '  CFL =', av%cfl, 'sfac =', av%sfac
      write(6,*) '  Convergence  d_max =', av%d_max
      write(6,*) '  Mesh size  ni =', av%ni, 'nj =', av%nj
      write(6,*) '  Inlet  pstag =', bcs%pstag, 'tstag =', bcs%tstag, &
          'alpha = ', bcs%alpha
      write(6,*) '  Outlet  p_out =', bcs%p_out
      write(6,*)
      close(input_unit)

      end subroutine read_settings


