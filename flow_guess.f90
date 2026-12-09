      
      subroutine flow_guess(av,g,bcs,guesstype)

!     This calculates an initial guess of the primary flowfield variables and
!     stores them at the nodes within the mesh dataytype

!     Explicitly declare the required variables
      use types
      use routines
      implicit none
      type(t_appvars), intent(inout) :: av
      type(t_grid), intent(inout) :: g
      type(t_bconds), intent(in) :: bcs
      integer, intent(in) :: guesstype
      integer :: i, j, ni, nj, j_mid, n, m
      
!     Variables required for the crude guess
      real :: t_out, v_out, ro_out, lx, ly, l, l_store, mass_out, mach_lim, t_lim, ro_stag

!     Variables required for the improved guess, you will need to add to these
      real :: l_i(g%ni), ro_guess(g%ni), v_guess(g%ni), t_guess(g%ni)

!     Get the size of the mesh and store locally for convenience
      ni = g%ni; nj = g%nj;

!     Assuming isentropic flow to the the exit plane calculate the static
!     temperature and the exit velocity
      t_out = bcs%tstag * (bcs%p_out / bcs%pstag)**av%fgam
      v_out = (2 * av%cp * (bcs%tstag - t_out))**0.5
      ro_out = bcs%p_out / (av%rgas * t_out)

!     Determine which guess calcation method to use by the value of "guesstype"
      if(guesstype == 1) then

!         Store the exit density and internal energy as if they were uniform 
          g%ro = ro_out 
          g%roe  = g%ro * (av%cv * t_out + 0.5 * v_out**2)

!         Calculate the gradient of the mesh lines in the centre of the domain
!         to determine the assumed direction of the flow
          j_mid = nj / 2
          do i = 1,ni-1
              lx = g%lx_j(i,j_mid); ly = g%ly_j(i,j_mid);
              l = hypot(lx,ly)
              g%rovx(i,:) = g%ro(i,:) * v_out * ly / l
              g%rovy(i,:) = g%ro(i,:) * v_out * lx / l
          end do

!         Copy the values to the "i = ni" nodes as an approximation
          g%rovx(ni,:) = g%rovx(ni-1,:)
          g%rovy(ni,:) = g%rovy(ni-1,:)

!         Print the guess that has been calculated
          write(6,*) 'Crude flow guess calculated'
          write(6,*) '  At first point ro =', g%ro(1,1), 'roe =', &
              g%roe(1,1), 'rovx =', g%rovx(1,1), 'rovy =', g%rovy(1,1)
          write(6,*)

      else if(guesstype == 2) then 

!         Calculate the length of each "i = const" line between the "j = 1" and 
!         "j = nj" boundaries of the domain and store it in the local variable
!         "l_i". You could calculate the length along each i-facet from the x 
!         and y projected lengths with "hypot" and then sum them up in the
!         second dimension with "sum". 
            do n=1,ni
                  l_store = 0.0
                  do m=1,nj-1
                        l_store = l_store + hypot(g%lx_i(n,m), g%ly_i(n,m))
                  end do
                  l_i(n) = l_store
            end do

            mass_out = v_out*ro_out*l_i(ni)
            mach_lim = 0.8
            t_lim = bcs%tstag/(1+(av%gam-1)/2*mach_lim**2)

            ro_guess(ni) = ro_out
            do i=1,ni
                  v_guess(i) = mass_out/ro_guess(ni)/l_i(i)
                  t_guess(i) = bcs%tstag-v_guess(i)**2/av%gam/av%rgas*(av%gam-1)/2
                  t_guess(i) = max(t_guess(i), t_lim)
                  v_guess(i) = ((bcs%tstag-t_guess(i))*av%gam*av%rgas/(av%gam-1)*2)**0.5
                  ro_guess(i) = mass_out/v_guess(i)/l_i(i)
            end do

!         Direct the calculated velocity to be parallel to the "j = const"
!         gridlines for all values of i and j. This can be achieved with a 
!         similar calculation to the "j = nj/2" one that was performed in the 
!         crude guess. Then set all of ro, roe, rovx and rovy, note that roe 
!         includes the kinetic energy component of the internal energy.
!         INSERT 
            j_mid = nj / 2
            do i = 1,ni-1
                  lx = g%lx_i(i,j_mid); ly = g%ly_i(i,j_mid);
                  l = hypot(lx,ly)
                  g%rovx(i,:) = ro_guess(i) * v_guess(i) * ly / l
                  g%rovy(i,:) = -ro_guess(i) * v_guess(i) * lx / l
                  g%roe(i,:)  = ro_guess(i) * (av%cv * t_guess(i) + 0.5 * v_guess(i)**2)
                  g%ro(i,:) = ro_guess(i)
            end do
              
      !         Make sure the guess has been copied for the "i = ni" values too
            g%rovx(ni,:) = g%rovx(ni-1,:)
            g%rovy(ni,:) = g%rovy(ni-1,:)
            g%roe(ni,:) = g%roe(ni-1,:)
            g%ro(ni,:) = g%ro(ni-1,:)

      !         Print the first elements of the guess like for the crude guess
            write(6,*) 'Better flow guess calculated'
            write(6,*) '  At first point ro =', g%ro(1,1), 'roe =', &
                  g%roe(1,1), 'rovx =', g%rovx(1,1), 'rovy =', g%rovy(1,1)
            write(6,*)

      end if

!     The initial guess values derived from the boundary conditions are also
!     useful as a reference to non-dimensionalise the convergence
      av%ro_ref = sum(g%ro(1,:)) / nj
      av%roe_ref = sum(g%roe(1,:)) / nj
      av%rov_ref = max(sum(g%rovx(1,:)),sum(g%rovy(1,:))) / nj

      end subroutine flow_guess

! -----------------------------------------------------------------------------

      subroutine multi_guess(av,bcs,g)

!     This calculates an initial guess of the primary flowfield variables and
!     stores them at the nodes within the mesh dataytype

!     Explicitly declare the required variables
      use types
      use routines
      implicit none
      type(t_appvars), intent(inout) :: av
      type(t_grid), dimension(:), intent(inout) :: g
      type(t_bconds), intent(in) :: bcs
      integer :: i, ni, nj, j_mid, n
      
!     Variables required for the crude guess
      real :: t_out, v_out, ro_out, lx, ly, l

      do n=1,av%nn
!     Get the size of the mesh and store locally for convenience
      ni = g(n)%ni; nj = g(n)%nj;

!     Assuming isentropic flow to the the exit plane calculate the static
!     temperature and the exit velocity
      t_out = bcs%tstag * (bcs%p_out / bcs%pstag)**av%fgam
      v_out = (2 * av%cp * (bcs%tstag - t_out))**0.5
      ro_out = bcs%p_out / (av%rgas * t_out)


!     Store the exit density and internal energy as if they were uniform 
      g(n)%ro = ro_out 
      g(n)%roe  = g(n)%ro * (av%cv * t_out + 0.5 * v_out**2)

!         Calculate the gradient of the mesh lines in the centre of the domain
!         to determine the assumed direction of the flow
      j_mid = nj / 2
      do i = 1,ni-1
            lx = g(n)%lx_j(i,j_mid); ly = g(n)%ly_j(i,j_mid);
            l = hypot(lx,ly)
            g(n)%rovx(i,:) = g(n)%ro(i,:) * v_out * lx / l
            g(n)%rovy(i,:) = g(n)%ro(i,:) * v_out * ly / l
      end do

!         Copy the values to the "i = ni" nodes as an approximation
      g(n)%rovx(ni,:) = g(n)%rovx(ni-1,:)
      g(n)%rovy(ni,:) = g(n)%rovy(ni-1,:)

!         Print the guess that has been calculated
      write(6,*) 'Crude flow guess calculated'
      write(6,*) 'Block', n
      write(6,*) '  At first point ro =', g(n)%ro(1,1), 'roe =', &
            g(n)%roe(1,1), 'rovx =', g(n)%rovx(1,1), 'rovy =', g(n)%rovy(1,1)
      write(6,*)
      end do
      av%ro_ref = sum(g(3)%ro(1,:)) / nj
      av%roe_ref = sum(g(3)%roe(1,:)) / nj
      av%rov_ref = max(sum(g(3)%rovx(1,:)),sum(g(3)%rovy(1,:))) / nj
      
      end subroutine