c     thirdbody_cart_ref: Cartesian reference for the Sun/Moon check of
c     driver_KS (KSROP#40), run by thirdbody_cart_check.py.
c     -------------------------------------------------------------
c     Integrates x'' = -mu x/r^3 - mu grad(Vgeo) - grad(V_sun+V_moon)
c     in Cartesian coordinates with RK4 in s (dt = r ds). No KS
c     element, energy element or KS force routine is used:
c       - geopotential gradient: Cunningham's recursion (Cunningham.F),
c         which driver_KS does not call
c       - Sun and Moon: gradient of the same truncated Legendre series
c         as the driver, V = -(muK/R) sum_{i=2}^{N} (r/R)^i P_i(c),
c         or (degree < 0) the closed form of the whole series
c     Shared with the driver: coefficients, gmst_deg, solarnpv, lunarpv.
c
c     Input (standard input):
c       gravity file name
c       jd0
c       mu, R_Earth, muS, muM
c       ngeo, nsun, nmoon        (0 = off; nsun, nmoon < 0 = closed form)
c       x(3), v(3)               km, km/s
c       nstep                    steps per initial revolution
c       nt, then nt elapsed times in s, increasing
c     Output: one line per time: t, x(3), v(3)
c     -------------------------------------------------------------
      implicit double precision (a-h,o-z)
      character*200 gfile
      common /xy/ pi,d2r,r2d,amue,AU,R_Earth
      common /tbr/ dj0,amuS,amuM,ngeo,nsun,nmoon
      common /cf/ Cnm(5329),Snm(5329),Crot(5329),Srot(5329)
      dimension y(7),yt(7)

      pi = 4.d0*datan(1.d0)
      d2r = pi/180.d0
      r2d = 180.d0/pi
      read(*,'(A)') gfile
      read(*,*) dj0
      read(*,*) amue,R_Earth,amuS,amuM
      read(*,*) ngeo,nsun,nmoon
      read(*,*) y(1),y(2),y(3),y(4),y(5),y(6)
      read(*,*) nstep
      read(*,*) nt
      if (ngeo .gt. 72) stop 'ngeo > 72'
      if (ngeo .ge. 2)
     &   call geo_coeff_tess_general(gfile,ngeo,Cnm,Snm)

      y(7) = 0.d0
      r = dsqrt(y(1)**2+y(2)**2+y(3)**2)
      a = 1.d0/(2.d0/r-(y(4)**2+y(5)**2+y(6)**2)/amue)
      hs = 2.d0*pi*dsqrt(a/amue)/dble(nstep)

      do it = 1, nt
         read(*,*) tend
 10      continue
         do i = 1,7
            yt(i) = y(i)
         end do
         call rk4s(y,hs)
         if (y(7) .lt. tend) goto 10
c        last step: shorten it until t = tend
         h = hs
         do k = 1, 30
            r = dsqrt(y(1)**2+y(2)**2+y(3)**2)
            dh = (tend-y(7))/r
            if (dabs(tend-y(7)) .lt. 1.d-9) goto 20
            h = h + dh
            do i = 1,7
               y(i) = yt(i)
            end do
            call rk4s(y,h)
         end do
 20      continue
         write(*,'(F18.6,3F19.9,3F19.12)') y(7),(y(i),i=1,6)
      end do
      stop
      end

c     ============================================================
      subroutine rk4s(y,h)
      implicit double precision (a-h,o-z)
      dimension y(7),yt(7),z1(7),z2(7),z3(7),z4(7)
      call deriv(y,z1)
      do i = 1,7
         yt(i) = y(i)+0.5d0*h*z1(i)
      end do
      call deriv(yt,z2)
      do i = 1,7
         yt(i) = y(i)+0.5d0*h*z2(i)
      end do
      call deriv(yt,z3)
      do i = 1,7
         yt(i) = y(i)+h*z3(i)
      end do
      call deriv(yt,z4)
      do i = 1,7
         y(i) = y(i)+h*(z1(i)+2.d0*z2(i)+2.d0*z3(i)+z4(i))/6.d0
      end do
      return
      end

c     ============================================================
      subroutine deriv(y,z)
      implicit double precision (a-h,o-z)
      common /xy/ pi,d2r,r2d,amue,AU,R_Earth
      common /tbr/ dj0,amuS,amuM,ngeo,nsun,nmoon
      common /cf/ Cnm(5329),Snm(5329),Crot(5329),Srot(5329)
      dimension y(7),z(7),g(3),b(3)

      dj = dj0+y(7)/86400.d0
      do i = 1,3
         g(i) = 0.d0
      end do
      if (ngeo .ge. 2) then
         call gmst_deg(dj,th)
         call rotate_tess_coeffs(ngeo,Cnm,Snm,th,Crot,Srot)
         call geograd(y,ngeo,Crot,Srot,g)
      end if
      if (nsun .ne. 0) then
         call solarnpv(dj,b)
         call tbgrad(y,b,amuS,nsun,g)
      end if
      if (nmoon .ne. 0) then
         call lunarpv(dj,b)
         call tbgrad(y,b,amuM,nmoon,g)
      end if
      r = dsqrt(y(1)**2+y(2)**2+y(3)**2)
      do i = 1,3
         z(i) = r*y(i+3)
         z(i+3) = r*(-amue*y(i)/r**3-g(i))
      end do
      z(7) = r
      return
      end

c     ============================================================
      subroutine geograd(x,nmax,C,S,g)
c     adds mu*grad(V) of the geopotential (Cunningham's recursion)
      implicit double precision (a-h,o-z)
      common /xy/ pi,d2r,r2d,amue,AU,R_Earth
      dimension x(3),g(3),C(0:nmax,0:nmax),S(0:nmax,0:nmax)
      dimension Vr(0:nmax+1,0:nmax+1),Vi(0:nmax+1,0:nmax+1)
      r2 = x(1)**2+x(2)**2+x(3)**2
      call cunningham_Vnm(nmax+1,x(1),x(2),x(3),r2,Vr,Vi)
      do n = 2, nmax
         f = amue*R_Earth**n
         do m = 0, n
            call cunningham_dVnm(n,m,nmax+1,Vr,Vi,
     &                           dxr,dxi,dyr,dyi,dzr,dzi)
            g(1) = g(1)+f*(C(n,m)*dxr+S(n,m)*dxi)
            g(2) = g(2)+f*(C(n,m)*dyr+S(n,m)*dyi)
            g(3) = g(3)+f*(C(n,m)*dzr+S(n,m)*dzi)
         end do
      end do
      return
      end

c     ============================================================
      subroutine tbgrad(x,b,amuK,ndeg,g)
c     adds grad(V) of one third body at b
      implicit double precision (a-h,o-z)
      dimension x(3),b(3),g(3)
      r2 = x(1)**2+x(2)**2+x(3)**2
      r = dsqrt(r2)
      Rb = dsqrt(b(1)**2+b(2)**2+b(3)**2)
      if (ndeg .lt. 0) then
         d3 = ((x(1)-b(1))**2+(x(2)-b(2))**2+(x(3)-b(3))**2)**1.5d0
         do i = 1,3
            g(i) = g(i)+amuK*((x(i)-b(i))/d3+b(i)/Rb**3)
         end do
         return
      end if
      c = (x(1)*b(1)+x(2)*b(2)+x(3)*b(3))/(r*Rb)
      q = r/Rb
c     P_(i-2), P_(i-1) and their derivatives, from i = 2
      p0 = 1.d0
      p1 = c
      d0 = 0.d0
      d1 = 1.d0
      qi = q
      sx = 0.d0
      sb = 0.d0
      do i = 2, ndeg
         qi = qi*q
         p2 = (dble(2*i-1)*c*p1-dble(i-1)*p0)/dble(i)
         d2 = d0+dble(2*i-1)*p1
         sx = sx+qi*(dble(i)*p2-c*d2)/r2
         sb = sb+qi*d2/(r*Rb)
         p0 = p1
         p1 = p2
         d0 = d1
         d1 = d2
      end do
      do i = 1,3
         g(i) = g(i)-amuK/Rb*(sx*x(i)+sb*b(i))
      end do
      return
      end
