
      module routines

!     Some basic routines to manipulate the data, including them in a module
!     allows them to use assumed shape arrays to recieve the data from other
!     subroutines 

      contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine dist(x,y,scale_flag,s)

!     Calculate relative distance along a curve in 2D
     
!     Explicitly declare the required variables, the size is assumed
      implicit none
      real, intent(in) :: x(:), y(:)
      integer, intent(in) :: scale_flag
      real, intent(out) :: s(:)
      real, allocatable :: d(:)
      integer :: n, nn

!     Length of the vectors
      nn = size(x)
      allocate(d(nn-1))

!     Length of each segment
      d = hypot(x(2:nn) - x(1:nn-1),y(2:nn) - y(1:nn-1))

!     Calculate cumilative distance by adding each length in turn
      s(1) = 0
      do n = 2,nn
          s(n) = s(n-1) + d(n-1) 
      end do

!     Scale the cumilative distance to end at 1
      if(scale_flag == 1) s = s / s(nn)

      end subroutine dist

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine linspace(x1,x2,x)

!     Create a vector of linearly space values between two limits
     
!     Explicitly declare the required variables, the size is assumed
      implicit none
      real, intent(in) :: x1, x2
      real, intent(out) :: x(:)
      integer :: n, nn
      real :: dx

!     Length of the output vector
      nn = size(x)

!     Step size between points     
      dx = (x2 - x1) / float(nn - 1)

!     Loop over all indices of x and calculate its value
      do n = 1,nn
          x(n) = x1 + (n - 1) * dx 
      end do

      end subroutine linspace

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     
      subroutine interp(x,y,xp,yp)

!     Piecewise linear 1D interpolation of a curve to new values, input data
!     must be monotonically increasing, can be non-uniformly spaced
     
!     Explicitly declare the required variables, the sizes are assumed 
      implicit none
      real, intent(in) :: x(:), y(:), xp(:)
      real, intent(out) :: yp(:)
      integer :: n, p, nn, np
      real :: s

!     Length of the input vectors
      nn = size(x)
      np = size(xp)
     
!     Loop over all new values of x 
      do p = 1,np
      
!         Find the index of the interval that the new x value lies within
          n = 1 
          do while(x(n+1) < xp(p))
              n = n + 1
          end do
     
!         Calculate weight between values at the ends of the interval 
          s = (xp(p) - x(n)) / (x(n+1) - x(n))

!         Interpolated value using weight value
          yp(p) = (1.0 - s) * y(n) + s * y(n+1)
      
      end do

      end subroutine interp

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine interp2D(x,y,xp,yp,prop,prop2)

!     Piecewise linear 2D interpolation of a curve to new values, input data
!     must be monotonically increasing, can be non-uniformly spaced
     
!     Explicitly declare the required variables, the sizes are assumed 
      implicit none
      real, intent(in) :: x(:,:), y(:,:), xp(:,:), yp(:,:), prop(:,:)
      real, intent(out) :: prop2(:,:)
      integer :: m, n, mp, np, nnx, npx, nny, npy, mprev, nprev
      real :: s1, s2, s3, s4, s_total, d1, d2, d3, d4

!     Length of the input vectors
      nnx = size(x,1)
      npx = size(xp,1)
      nny = size(y,2)
      npy = size(yp,2)

      m = 2
      ! m and n are x and y locations on grid 1
      do mp=1,npx
            do while (x(m,1) < xp(mp,1))
                  if (m<nnx) then
                        m = m+1
                  else
                        exit
                  end if
            end do
            n=2
            do np=1,npy
                  do while (y(m,n) < yp(mp,np))
                        if (n<nny) then
                              n = n+1
                        else
                              exit
                        end if
                  end do

                  d1 = hypot(x(m,n)-xp(mp,np),y(m,n)-yp(mp,np))
                  d2 = hypot(x(m-1,n)-xp(mp,np),y(m-1,n)-yp(mp,np))
                  d3 = hypot(x(m,n-1)-xp(mp,np),y(m,n-1)-yp(mp,np))
                  d4 = hypot(x(m-1,n-1)-xp(mp,np),y(m-1,n-1)-yp(mp,np))
                  if (d1 < 1.0e-12) then
                  prop2(mp,np) = prop(m,n)
                  else if (d2 < 1.0e-12) then
                  prop2(mp,np) = prop(m-1,n)
                  else if (d3 < 1.0e-12) then
                  prop2(mp,np) = prop(m,n-1)
                  else if (d4 < 1.0e-12) then
                  prop2(mp,np) = prop(m-1,n-1)
                  else
                  ! create scaling factors from old to new grid
                  s1 = 1/d1
                  s2 = 1/d2
                  s3 = 1/d3
                  s4 = 1/d4
                  s_total = s1+s2+s3+s4
                  ! set prop using this scaling factor
                  prop2(mp,np) = (s1*prop(m,n) + s2*prop(m-1,n) + s3*prop(m,n-1) &
                        + s4*prop(m-1,n-1)) / s_total
                  end if
            end do            
      end do

      ! ! set the left and bottom edges
      ! call interp(y(1,:), prop(1,:), yp(1,:), prop2(1,:))
      ! call interp(y(:,1), prop(:,1), yp(:,1), prop2(:,1))

      ! write(6,*) prop2

      end subroutine interp2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine mesh_patch(i1, i2, j1, j2, g1, g2, prop2, prop1_new)
      use types
      implicit none
      type(t_grid), intent(in) :: g1, g2
      ! input boundary indicies
      integer, dimension(:), intent(in) :: i1, i2, j1, j2
      ! prop2 is the prop in the second grid
      real, intent(in), dimension(:,:) :: prop2
      ! prop1_new is the updated property in the first grid
      real, intent(out), dimension(:) :: prop1_new
      integer :: m, step, n1, n2, nn1, nn2, n2_next
      real :: s, x1,y1,x2,y2, x2_next, y2_next, d_curr, d_next
      
      nn1 = size(i1)
      nn2 = size(i2)
      step = 1
      n2 = 1
      x1 = g1%x(i1(1),j1(1))
      y1 = g1%y(i1(1),j1(1))
      
      d_curr = hypot(g2%x(i2(n2),j2(n2))-x1,g2%y(i2(n2),j2(n2))-y1)
      d_next = hypot(g2%x(i2(nn2),j2(nn2))-x1,g2%y(i2(nn2),j2(nn2))-y1)

      ! check if we need to go backwards or forwards along the interface
      if (d_next < d_curr) then
            n2   = nn2
            step = -1
      else
            n2   = 1
            step = 1
      end if

      do n1=1,nn1
            ! march along the mesh boundary on side 1
            x1 = g1%x(i1(n1),j1(n1))
            y1 = g1%y(i1(n1),j1(n1))

            do
                  ! advance along the second grid until we get close to the next point on the first
                  n2_next = n2 + step
                  ! stop if you reach the end of the boundary
                  if (n2_next < 1 .or. n2_next > nn2) exit

                  ! find the distance to the current and next points
                  d_curr = hypot(g2%x(i2(n2),j2(n2))-x1,g2%y(i2(n2),j2(n2))-y1)
                  d_next = hypot(g2%x(i2(n2_next),j2(n2_next))-x1,g2%y(i2(n2_next),j2(n2_next))-y1)

                  ! check if we can move to the next grid point or calculate prop1_next
                  if (d_next <= d_curr) then
                        n2 = n2_next
                  else
                        exit
                  end if
            end do

            x2 = g2%x(i2(n2),j2(n2))
            y2 = g2%y(i2(n2),j2(n2))
            if (n2+step>=1 .and. n2+step <= nn2) then
                  x2_next = g2%x(i2(n2+step),j2(n2+step))
                  y2_next = g2%y(i2(n2+step),j2(n2+step))

                  s = ((x1-x2)*(x2_next-x2)+(y1-y2)*(y2_next-y2))&
                  /max((x2_next-x2)**2+(y2_next-y2)**2,1.0e-20)

                  if (s<0 .and. n2-step >= 1 .and. n2-step <= nn2) then
                        ! if s is negative, reverse
                        x2_next = g2%x(i2(n2-step),j2(n2-step))
                        y2_next = g2%y(i2(n2-step),j2(n2-step))
                        s = ((x1-x2)*(x2_next-x2)+(y1-y2)*(y2_next-y2))&
                        /max((x2_next-x2)**2+(y2_next-y2)**2,1.0e-20)

                        ! limit s to between 0 and 1 to prevent instability
                        s = min(max(s, 0.0), 1.0)
                        prop1_new(n1) = (1.0-s)*prop2(i2(n2),j2(n2)) + &
                              s*prop2(i2(n2-step), j2(n2-step))
                  else
                        s = min(max(s, 0.0), 1.0)
                        prop1_new(n1) = (1.0-s)*prop2(i2(n2),j2(n2)) + &
                              s*prop2(i2(n2+step),j2(n2+step))
                  end if
            else
                  x2_next = g2%x(i2(n2-step), j2(n2-step))
                  y2_next = g2%y(i2(n2-step), j2(n2-step))
                  s = ((x1-x2)*(x2_next-x2)+(y1-y2)*(y2_next-y2))&
                  /max((x2_next-x2)**2+(y2_next-y2)**2,1.0e-20)
                  s = min(max(s, 0.0), 1.0)
                  prop1_new(n1) = (1.0-s)*prop2(i2(n2), j2(n2)) + &
                        s *prop2(i2(n2-step), j2(n2-step))
            end if
      end do

      end subroutine mesh_patch

      ! -----------------------------------------------------------------------

      subroutine flux_patch(i1, i2, j1, j2, g1, g2, prop2, prop1_new)

      use types
      implicit none
      type(t_grid), intent(in) :: g1, g2
      ! input boundary indicies
      integer, dimension(:), intent(in) :: i1, i2, j1, j2
      ! prop2 is the prop in the second grid
      real, intent(in), dimension(:,:) :: prop2
      ! prop1_new is the updated property in the first grid
      real, intent(out), dimension(:) :: prop1_new
      ! array for storing facet-centre points for patching
      integer :: m, step, n1, n2, nn1, nn2, n2_next
      real :: s, x1,y1,x2,y2, x2_next, y2_next, d_curr, d_next
      
      nn1 = size(i1)
      nn2 = size(i2)
      step = 1
      n2 = 1
      x1 = g1%x(i1(1),j1(1))
      y1 = g1%y(i1(1),j1(1))
      
      d_curr = hypot(g2%x(i2(n2),j2(n2))-x1,g2%y(i2(n2),j2(n2))-y1)
      d_next = hypot(g2%x(i2(nn2),j2(nn2))-x1,g2%y(i2(nn2),j2(nn2))-y1)

      ! check if we need to go backwards or forwards along the interface
      if (d_next < d_curr) then
            n2   = nn2
            step = -1
      else
            n2   = 1
            step = 1
      end if

      do n1=1,nn1
            ! march along the mesh boundary on side 1
            x1 = g1%x(i1(n1),j1(n1))
            y1 = g1%y(i1(n1),j1(n1))

            do
                  ! advance along the second grid until we get close to the next point on the first
                  n2_next = n2 + step
                  ! stop if you reach the end of the boundary
                  if (n2_next < 1 .or. n2_next > nn2) exit

                  ! find the distance to the current and next points
                  d_curr = hypot(g2%x(i2(n2),j2(n2))-x1,g2%y(i2(n2),j2(n2))-y1)
                  d_next = hypot(g2%x(i2(n2_next),j2(n2_next))-x1,g2%y(i2(n2_next),j2(n2_next))-y1)

                  ! check if we can move to the next grid point or calculate prop1_next
                  if (d_next <= d_curr) then
                        n2 = n2_next
                  else
                        exit
                  end if
            end do

            x2 = g2%x(i2(n2),j2(n2))
            y2 = g2%y(i2(n2),j2(n2))
            if (n2+step>=1 .and. n2+step <= nn2) then
                  x2_next = g2%x(i2(n2+step),j2(n2+step))
                  y2_next = g2%y(i2(n2+step),j2(n2+step))

                  s = ((x1-x2)*(x2_next-x2)+(y1-y2)*(y2_next-y2))&
                  /max((x2_next-x2)**2+(y2_next-y2)**2,1.0e-20)

                  if (s<0 .and. n2-step >= 1 .and. n2-step <= nn2) then
                        ! if s is negative, reverse
                        x2_next = g2%x(i2(n2-step),j2(n2-step))
                        y2_next = g2%y(i2(n2-step),j2(n2-step))
                        s = ((x1-x2)*(x2_next-x2)+(y1-y2)*(y2_next-y2))&
                        /max((x2_next-x2)**2+(y2_next-y2)**2,1.0e-20)

                        ! limit s to between 0 and 1 to prevent instability
                        s = min(max(s, 0.0), 1.0)
                        prop1_new(n1) = (1.0-s)*prop2(i2(n2),j2(n2)) + &
                              s*prop2(i2(n2-step), j2(n2-step))
                  else
                        s = min(max(s, 0.0), 1.0)
                        prop1_new(n1) = (1.0-s)*prop2(i2(n2),j2(n2)) + &
                              s*prop2(i2(n2+step),j2(n2+step))
                  end if
            else
                  x2_next = g2%x(i2(n2-step), j2(n2-step))
                  y2_next = g2%y(i2(n2-step), j2(n2-step))
                  s = ((x1-x2)*(x2_next-x2)+(y1-y2)*(y2_next-y2))&
                  /max((x2_next-x2)**2+(y2_next-y2)**2,1.0e-20)
                  s = min(max(s, 0.0), 1.0)
                  prop1_new(n1) = (1.0-s)*prop2(i2(n2), j2(n2)) + &
                        s *prop2(i2(n2-step), j2(n2-step))
            end if
      end do
      end subroutine flux_patch

      end module routines


