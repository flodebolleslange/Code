      
      subroutine calc_areas(g)

!     Calculate the area of the quadrilateral cells and the lengths of the side
!     facets

!     Explicitly declare the required variables
      use types
      use routines
      implicit none
      type(t_grid), intent(inout) :: g
      integer :: m, n, ni, nj
      real :: a_vector(2), b_vector(2), i_facet(2), j_facet(2), lengths(g%ni,g%nj,2),&
      cell_lengths(4)

!     Get the size of the mesh and store locally for convenience
      ni = g%ni; nj = g%nj;

!     Calculate the areas of the cells and store in g%area. The area of any
!     quadrilateral is half of the magnitude of the cross product of the two
!     vectors that form the diagonals. Check the order of your product so that
!     the values come out positive! You can do this using two nested loops in
!     the i and j-directions or in a vectorised way by indexing the coordinate
!     arrays with lists of indices
      do m=1,ni-1
            do n=1,nj-1
                  a_vector = [g%x(m+1,n+1)-g%x(m,n),g%y(m+1,n+1)-g%y(m,n)]
                  b_vector = [g%x(m,n+1)-g%x(m+1,n),g%y(m,n+1)-g%y(m+1,n)]
                  g%area(m,n) = 0.5*(a_vector(1)*b_vector(2)-a_vector(2)*b_vector(1))
                  i_facet = [g%x(m,n+1)-g%x(m,n),g%y(m,n+1)-g%y(m,n)]
                  j_facet = [g%x(m+1,n)-g%x(m,n),g%y(m+1,n)-g%y(m,n)]
                  g%lx_i(m,n) = i_facet(1)                 
                  g%ly_i(m,n) = i_facet(2)
                  g%lx_j(m,n) = j_facet(1)
                  g%ly_j(m,n) = j_facet(2)
                  lengths(m,n,:) = [hypot(i_facet(1),i_facet(2)), hypot(j_facet(1),j_facet(2))]
            end do
      end do

      ! sort out edges
      do n=1,nj-1
            i_facet = [g%x(ni,n+1)-g%x(ni,n),g%y(ni,n+1)-g%y(ni,n)]
            g%lx_i(ni,n) = i_facet(1)                 
            g%ly_i(ni,n) = i_facet(2)
            lengths(ni,n,1) = hypot(i_facet(1),i_facet(2))
            lengths(ni,n,2) = lengths(ni,n,1)
      end do
      do m=1,ni-1
            j_facet = [g%x(m+1,nj)-g%x(m,nj),g%y(m+1,nj)-g%y(m,nj)]
            g%lx_j(m,nj) = j_facet(1)
            g%ly_j(m,nj) = j_facet(2)
            ! copy across the i facet length just so the min length does not read 0
            ! this length isn't actually read into anything important as it's outside the grid
            lengths(m,nj,2) = hypot(j_facet(1),j_facet(2))
            lengths(m,nj,1) = lengths(m,nj,2)
      end do
      lengths(ni,nj,:) = lengths(ni-1,nj-1,:)

      write(6,*) size(g%l_min,1),size(g%l_min,2)
      do m=1,ni-1
            do n=1,nj-1
                  cell_lengths = [lengths(m,n,1),lengths(m,n,2),lengths(m+1,n,1),lengths(m,n+1,2)]
                  g%l_min(m,n) = minval(cell_lengths)
            end do
      end do

      write(6,*) minval(g%area)

!     Calculate the projected lengths in the x and y-directions on all of the
!     "i = const" facets and store them in g%lx_i and g%ly_i. When combined
!     together these two components define a vector that is normal to the facet,
!     pointing inwards towards the centre of the cell. This is only the case for
!     the left hand side of the cell, the vector stored in position i,j points
!     towards the centre of the i,j cell

!     Find the minimum length scale in the mesh, this is defined as the length
!     of the shortest side of all the cells. Call this length "l_min", it is used
!     to set the timestep from the CFL number. Start by calculating the lengths
!     of the i and j facets by using the intrinsic function "hypot", this avoids
!     underflow and overflow errors. Then find the overal minimum value using
!     both the "min" and "minval" functions.
      g%l_min_global = minval(lengths)
!
!     Print the overall minimum length size that has been calculated
      write(6,*) 'Calculated cell areas and facet lengths'
      write(6,*) '  Overall minimum element size = ', g%l_min_global
      write(6,*)

      end subroutine calc_areas
