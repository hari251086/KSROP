c     test_subrouts.F  -  Unit tests for KSROP subroutines
c     -------------------------------------------------------
c     Compile:  ifort test_subrouts.F Subrouts.F Legendre.F
c               gfortran test_subrouts.F Subrouts.F Legendre.F
c     Run:      ./a.out   (exit 0 = all pass, exit 1 = any fail)
c     -------------------------------------------------------
c     Tests covered:
c       dotp3, dotp4, vmn, cross          (vector utilities)
c       INTPOL                            (interpolation)
c       aLegP  P2/P3/P4                  (Legendre polynomials)
c       car2ks -> ks2car  roundtrip       (KS transform)
c       car2oe            elements        (orbital elements)
c       read_cdm          public sample CDM (CCSDS 508.0-B-1 Annex)
c       write_cdm/read_cdm  roundtrip
c       shadfncyl         cylindrical shadow (sunlit + eclipse)
c       shadfncone        conical shadow     (sunlit + umbra)
c       third_body_pot, third_body_dpot, ks_shift_w   (issue #40)
c     -------------------------------------------------------
      program test_subrouts

      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

c     --- declarations ---
      dimension a3(3), b3(3)
      dimension a4(4), b4(4)
      dimension v3(3)
      dimension cx(3), cy(3), cz(3)
      dimension xtab(5), ytab(5)
      dimension vleg(2500)
      dimension xr(3), xdr(3), ur(4), usr(4), xout(3), xdout(3)
      dimension xoe(3), xdoe(3), pek(7)
      dimension tca_cal(6), x1(3), xd1(3), cov1(6,6)
      dimension x2(3), xd2(3), cov2(6,6)
      dimension tca_cal2(6), x1b(3), xd1b(3), cov1b(6,6)
      dimension x2b(3), xd2b(3), cov2b(6,6)
      dimension cj4(4), cj100(100)
      dimension altt(300), dent(300), scht(300)
      dimension ut(4), upt(4), umt(4), q22t(4)
      dimension xa(3),xb(3),xc(3),ba(3),bb(3),bc(3)
      dimension ysh(10),ush(4),ussh(4),xsh(3),vsh(3),x2sh(3),v2sh(3)
      dimension errq(2)
      character*23 creation_str, tca_str
      integer npass, nfail, iall_ok, iq1, iq2, iq3, iq4
c     'm' is implicitly INTEGER (outside a-h, o-z) -- declare explicitly
      double precision miss_dist, miss_dist2
c     max_err_q starts with 'm' -- same implicit-INTEGER trap
      double precision max_err_q

c     --- initialise common block from const_new.dat ---
      call init_constants()

      npass = 0
      nfail = 0
      eps10 = 1.d-10             ! machine-precision tolerance
      eps8  = 1.d-8              ! KS roundtrip tolerance

      write(*,*) '=============================================='
      write(*,*) ' KSROP Unit Test Suite'
      write(*,*) '=============================================='

c     ==============================================================
c     1. dotp3:  [1,2,3] . [4,5,6] = 4+10+18 = 32
c     ==============================================================
      a3(1) = 1.d0
      a3(2) = 2.d0
      a3(3) = 3.d0
      b3(1) = 4.d0
      b3(2) = 5.d0
      b3(3) = 6.d0
      res = dotp3(a3, b3)
      call assert('dotp3  [1,2,3].[4,5,6] = 32',
     &            res, 32.d0, eps10, npass, nfail)

c     ==============================================================
c     2. dotp4:  [1,2,3,4] . [1,2,3,4] = 1+4+9+16 = 30
c     ==============================================================
      a4(1) = 1.d0
      a4(2) = 2.d0
      a4(3) = 3.d0
      a4(4) = 4.d0
      res = dotp4(a4, a4)
      call assert('dotp4  [1,2,3,4].[1,2,3,4] = 30',
     &            res, 30.d0, eps10, npass, nfail)

c     ==============================================================
c     3. vmn:  |[3,4,0]| = 5  (3-4-5 Pythagorean triple)
c     ==============================================================
      v3(1) = 3.d0
      v3(2) = 4.d0
      v3(3) = 0.d0
      res = vmn(v3)
      call assert('vmn    |[3,4,0]| = 5',
     &            res, 5.d0, eps10, npass, nfail)

c     ==============================================================
c     4. cross:  [1,0,0] x [0,1,0] = [0,0,1]
c     ==============================================================
      cx(1) = 1.d0
      cx(2) = 0.d0
      cx(3) = 0.d0
      cy(1) = 0.d0
      cy(2) = 1.d0
      cy(3) = 0.d0
      call cross(cx, cy, cz)
      call assert('cross  x[1,0,0] result',
     &            cz(1), 0.d0, eps10, npass, nfail)
      call assert('cross  y[1,0,0] result',
     &            cz(2), 0.d0, eps10, npass, nfail)
      call assert('cross  z[1,0,0] result = 1',
     &            cz(3), 1.d0, eps10, npass, nfail)

c     ==============================================================
c     5-6. INTPOL:  table y = 2x,  x in {1,2,3,4,5}
c     ==============================================================
      do 10 i = 1, 5
         xtab(i) = dble(i)
         ytab(i) = 2.d0 * dble(i)
 10   continue

      call INTPOL(xtab, ytab, 5, 1.5d0, res)
      call assert('INTPOL midpoint  y=2x at x=1.5 -> 3.0',
     &            res, 3.d0, eps10, npass, nfail)

      call INTPOL(xtab, ytab, 5, 3.d0, res)
      call assert('INTPOL exact     y=2x at x=3.0 -> 6.0',
     &            res, 6.d0, eps10, npass, nfail)

c     ==============================================================
c     7-9. aLegP:  Legendre polynomials at x = 0.5
c     aLegP fills v such that v(i+1) = P_i(x)  for i = 0..49
c
c     Analytic values:
c       P2(0.5) = (3*0.25 - 1)/2          = -0.125
c       P3(0.5) = (5*0.125 - 1.5)/2       = -0.4375
c       P4(0.5) = (35*0.0625-30*0.25+3)/8 = -0.2890625
c     ==============================================================
      call aLegP(50, 0.5d0, vleg)

      call assert('aLegP  P2(0.5) = -0.125',
     &            vleg(3), -0.125d0, eps10, npass, nfail)
      call assert('aLegP  P3(0.5) = -0.4375',
     &            vleg(4), -0.4375d0, eps10, npass, nfail)
      call assert('aLegP  P4(0.5) = -0.2890625',
     &            vleg(5), -0.2890625d0, eps10, npass, nfail)

c     ==============================================================
c     aLegendreP: associated Legendre P_l^m(x) at x = 0.5, verified
c     directly against closed forms (geodesy convention -- no
c     Condon-Shortley (-1)^m phase factor) for the (l=2,m=0..2) set
c     needed by tesseral-harmonic degree 2 (issue #29). Not a new
c     subroutine -- aLegendreP already existed (used by sun_azimuth)
c     but had no direct unit test; this locks in that it is correct
c     for the (2,2) sectorial term the tesseral force derivation
c     will consume, rather than trusting the XJR thesis's own
c     (possibly OCR-garbled) recurrence transcription.
c
c     Analytic values at x=0.5:
c       P2^0(0.5) = (3*0.25-1)/2               = -0.125  (= P2(0.5))
c       P2^1(0.5) = 3*0.5*sqrt(1-0.25)         =  1.299038105676658
c       P2^2(0.5) = 3*(1-0.25)                 =  2.25
c     ==============================================================
      call assert('aLegendreP P2^0(0.5) = -0.125',
     &            aLegendreP(2,0,0.5d0), -0.125d0, eps10,
     &            npass, nfail)
      call assert('aLegendreP P2^1(0.5) = 1.299038105677',
     &            aLegendreP(2,1,0.5d0), 1.299038105676658d0, eps10,
     &            npass, nfail)
      call assert('aLegendreP P2^2(0.5) = 2.25',
     &            aLegendreP(2,2,0.5d0), 2.25d0, eps10,
     &            npass, nfail)

c     ==============================================================
c     10-15. car2ks -> ks2car roundtrip
c     Orbit at r=7000 km along x-axis, v=7.5 km/s along y-axis
c     (slightly sub-circular elliptic orbit in the equatorial plane)
c     After transform and inverse transform, x and xd must be recovered
c     to near machine precision.
c     ==============================================================
      xr(1)  = 7000.d0
      xr(2)  = 0.d0
      xr(3)  = 0.d0
      xdr(1) = 0.d0
      xdr(2) = 7.5d0
      xdr(3) = 0.d0

      rmag  = 7000.d0
      vmag2 = 7.5d0 * 7.5d0
c     KS frequency (two-body, no perturbation potential)
      ww = dsqrt(0.5d0 * (amue/rmag - vmag2/2.d0))

      call car2ks(xr, xdr, ur, usr, ww)
      call ks2car(ur, usr, xout, xdout, ww)

      call assert('car2ks/ks2car  x(1) = 7000 km',
     &            xout(1), xr(1), eps8, npass, nfail)
      call assert('car2ks/ks2car  x(2) = 0',
     &            xout(2), xr(2), eps8, npass, nfail)
      call assert('car2ks/ks2car  x(3) = 0',
     &            xout(3), xr(3), eps8, npass, nfail)
      call assert('car2ks/ks2car  xd(1) = 0',
     &            xdout(1), xdr(1), eps8, npass, nfail)
      call assert('car2ks/ks2car  xd(2) = 7.5 km/s',
     &            xdout(2), xdr(2), eps8, npass, nfail)
      call assert('car2ks/ks2car  xd(3) = 0',
     &            xdout(3), xdr(3), eps8, npass, nfail)

c     ==============================================================
c     16-18. car2oe:  known elliptic inclined orbit
c
c     Setup:  a=7000 km, e=0.1, i=45 deg, RAAN=0, AOP=0
c     At perigee (true anomaly = 0):
c       r_peri = a*(1-e) = 6300 km  along x-axis
c       v_peri = sqrt(mu*(1+e)/(a*(1-e)))  perpendicular to r
c       inclination encoded as:  xd = v_peri * [0, cos45, sin45]
c
c     Expected outputs from car2oe:
c       pek(1) = a = 7000 km
c       pek(2) = e = 0.1
c       pek(3) = i = 45 deg
c     ==============================================================
      a_test  = 7000.d0
      e_test  = 0.1d0
      ang_i   = 45.d0          ! 'i' prefix is integer; use 'a'-range name

      r_p   = a_test * (1.d0 - e_test)
      v_p   = dsqrt(amue * (1.d0 + e_test) / (a_test * (1.d0 - e_test)))

      xoe(1) = r_p
      xoe(2) = 0.d0
      xoe(3) = 0.d0
      xdoe(1) = 0.d0
      xdoe(2) = v_p * dcos(ang_i * d2r)
      xdoe(3) = v_p * dsin(ang_i * d2r)

      call car2oe(xoe, xdoe, pek)

c     pek(3..7) are returned in degrees by car2oe
      call assert('car2oe  a = 7000 km',
     &            pek(1), a_test, 1.d0, npass, nfail)
      call assert('car2oe  e = 0.1',
     &            pek(2), e_test, 1.d-4, npass, nfail)
      call assert('car2oe  i = 45 deg',
     &            pek(3), ang_i, 1.d-5, npass, nfail)

c     ==============================================================
c     19-30. read_cdm  on a public sample CDM
c     Sample is the CCSDS 508.0-B-1 (Annex/Section 4) example message,
c     a JSPOC conjunction notice for SATELLITE A vs FENGYUN 1C DEB,
c     stored at input/cdm_sample.kvn. Expected values below are taken
c     directly from that public message. read_cdm stores raw numeric
c     values without unit conversion (mirroring read_opm): state
c     vectors are in km/km-s as published, covariances in m**2 family.
c     ==============================================================
      open(unit=21, file='input/cdm_sample.kvn', status='old')
      call read_cdm(21, tca_cal, miss_dist, pc,
     &              x1, xd1, cov1, x2, xd2, cov2)
      close(21)

      call assert('read_cdm  TCA year  = 2010',
     &            tca_cal(1), 2010.d0, eps10, npass, nfail)
      call assert('read_cdm  TCA day   = 13',
     &            tca_cal(3), 13.d0, eps10, npass, nfail)
      call assert('read_cdm  MISS_DISTANCE = 715 m',
     &            miss_dist, 715.d0, eps10, npass, nfail)
      call assert('read_cdm  COLLISION_PROBABILITY = 4.835E-05',
     &            pc, 4.835d-05, 1.d-9, npass, nfail)

      call assert('read_cdm  OBJECT1 X     = 2570.097065 km',
     &            x1(1), 2570.097065d0, eps8, npass, nfail)
      call assert('read_cdm  OBJECT1 Z_DOT = -3.526774282 km/s',
     &            xd1(3), -3.526774282d0, eps8, npass, nfail)
      call assert('read_cdm  OBJECT1 CT_T  = 2.533E+03 m**2',
     &            cov1(2,2), 2.533d+03, 1.d-6, npass, nfail)
      call assert('read_cdm  OBJECT1 CRDOT_RDOT = 5.744E-03',
     &            cov1(4,4), 5.744d-03, 1.d-9, npass, nfail)
      call assert('read_cdm  OBJECT1 covariance symmetric (CT_R)',
     &            cov1(2,1), cov1(1,2), eps10, npass, nfail)

      call assert('read_cdm  OBJECT2 X      = 2569.540800 km',
     &            x2(1), 2569.540800d0, eps8, npass, nfail)
      call assert('read_cdm  OBJECT2 Y_DOT  = -6.007247516 km/s',
     &            xd2(2), -6.007247516d0, eps8, npass, nfail)
      call assert('read_cdm  OBJECT2 CNDOT_NDOT = 5.178E-05',
     &            cov2(6,6), 5.178d-05, 1.d-10, npass, nfail)
      call assert('read_cdm  OBJECT2 covariance symmetric (CN_T)',
     &            cov2(3,2), cov2(2,3), eps10, npass, nfail)

c     ==============================================================
c     31-40. write_cdm -> read_cdm  roundtrip
c     Re-emit the parsed sample as a new CDM (output/cdm_roundtrip.kvn)
c     and re-parse it; the recovered fields must match the originally
c     parsed values. TCA/CREATION_DATE strings are supplied directly
c     (bypassing cal2jd/jd2epoch) so this test stays isolated from the
c     known cal2jd epoch issue tracked separately for driver_KS. Like
c     read_opm/write_opm, neither routine converts units -- write_cdm
c     labels fields with its fixed default brackets ([km],[km**2],...)
c     regardless of the units the input numbers actually carry, so the
c     roundtrip checks numeric fidelity only, not unit semantics.
c     ==============================================================
      creation_str = '2026-06-07T00:00:00.000'
      tca_str      = '2010-03-13T22:37:52.618'

      open(unit=22, file='output/cdm_roundtrip.kvn', status='replace')
      call write_cdm(22, creation_str, tca_str, miss_dist,
     &               14762.d0, pc,
     &               'SATELLITE A',     x1, xd1, cov1,
     &               'FENGYUN 1C DEB',  x2, xd2, cov2)
      close(22)

      open(unit=22, file='output/cdm_roundtrip.kvn', status='old')
      call read_cdm(22, tca_cal2, miss_dist2, pc2,
     &              x1b, xd1b, cov1b, x2b, xd2b, cov2b)
      close(22)

      call assert('roundtrip  TCA day matches',
     &            tca_cal2(3), tca_cal(3), eps10, npass, nfail)
      call assert('roundtrip  TCA seconds match',
     &            tca_cal2(6), tca_cal(6), 1.d-3, npass, nfail)
      call assert('roundtrip  MISS_DISTANCE matches',
     &            miss_dist2, miss_dist, 1.d-6, npass, nfail)
      call assert('roundtrip  COLLISION_PROBABILITY matches',
     &            pc2, pc, 1.d-9, npass, nfail)
      call assert('roundtrip  OBJECT1 X matches',
     &            x1b(1), x1(1), eps8, npass, nfail)
      call assert('roundtrip  OBJECT1 Z_DOT matches',
     &            xd1b(3), xd1(3), eps8, npass, nfail)
      call assert('roundtrip  OBJECT1 CT_T matches',
     &            cov1b(2,2), cov1(2,2), 1.d-6, npass, nfail)
      call assert('roundtrip  OBJECT1 CRDOT_RDOT matches',
     &            cov1b(4,4), cov1(4,4), 1.d-9, npass, nfail)
      call assert('roundtrip  OBJECT2 X matches',
     &            x2b(1), x2(1), eps8, npass, nfail)
      call assert('roundtrip  OBJECT2 CNDOT_NDOT matches',
     &            cov2b(6,6), cov2(6,6), 1.d-10, npass, nfail)

c     ==============================================================
c     21. shadfncyl: satellite clearly on sunlit side -> ROHP = 1.0
c         sat=[8000,0,0] km, sun=[1.5e8,0,0] km  (same hemisphere as sun)
c     ==============================================================
      rohp_cyl = shadfncyl(8.d3, 0.d0, 0.d0,
     &                     1.5d8, 0.d0, 0.d0)
      call assert('shadfncyl  sunlit side -> 1.0',
     &            rohp_cyl, 1.d0, eps10, npass, nfail)

c     ==============================================================
c     22. shadfncyl: satellite inside cylindrical shadow -> ROHP = 0.0
c         sat=[-8000,0,0] km (anti-sun), sun=[1.5e8,0,0] km
c     ==============================================================
      rohp_cyl = shadfncyl(-8.d3, 0.d0, 0.d0,
     &                      1.5d8, 0.d0, 0.d0)
      call assert('shadfncyl  eclipse (anti-sun) -> 0.0',
     &            rohp_cyl, 0.d0, eps10, npass, nfail)

c     ==============================================================
c     23. shadfncone: satellite clearly on sunlit side -> ROHP = 1.0
c         sat=[8000,0,0] km, sun=[1.5e8,0,0] km
c     ==============================================================
      rohp_cone = shadfncone(8.d3, 0.d0, 0.d0,
     &                       1.5d8, 0.d0, 0.d0)
      call assert('shadfncone sunlit side -> 1.0',
     &            rohp_cone, 1.d0, eps10, npass, nfail)

c     ==============================================================
c     24. shadfncone: satellite in umbra -> ROHP = 0.0
c         sat=[-8000,0,0] km (anti-sun), sun=[1.5e8,0,0] km
c     ==============================================================
      rohp_cone = shadfncone(-8.d3, 0.d0, 0.d0,
     &                        1.5d8, 0.d0, 0.d0)
      call assert('shadfncone umbra (anti-sun) -> 0.0',
     &            rohp_cone, 0.d0, eps10, npass, nfail)

c     ==============================================================
c     Sun azimuth angle tests
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- sun_azimuth ---'

c     SA1: Sun on apsidal line → Λ_S ≈ pi/2
c     Equatorial orbit (i=0), perigee along x (ω=0, Ω=0)
c     Sun along x-axis: αS=0, δS=0
c     l3 = cos(0)cos(0)*1 + ... = 1, l4 = 0 → atan2(1,0) = pi/2
      call sun_azimuth(0.d0, 0.d0, 0.d0, 0.d0, 0.d0,
     &                 res_atan)
      call assert('SA1 Sun on apsidal line = pi/2',
     &            res_atan, pi/2.d0, 1.d-10, npass, nfail)

c     SA2: Sun at 90° from apsidal line → Λ_S ≈ 0 or pi
c     Equatorial orbit, perigee along x, Sun along y: αS=pi/2
      call sun_azimuth(0.d0, 0.d0, 0.d0, pi/2.d0, 0.d0,
     &                 res_atan)
      call assert('SA2 Sun 90deg from apsides = 0',
     &            res_atan, 0.d0, 1.d-10, npass, nfail)

c     SA3: Sun opposite apsidal line → Λ_S ≈ 3*pi/2
c     Equatorial orbit, Sun along -x: αS=pi
      call sun_azimuth(0.d0, 0.d0, 0.d0, pi, 0.d0,
     &                 res_atan)
      call assert('SA3 Sun opposite apsides=3pi/2',
     &            res_atan, 1.5d0*pi, 1.d-10, npass, nfail)

c     SA4: Rotating RAAN by 90° shifts azimuth
c     Equatorial orbit, ω=0, Ω=pi/2, Sun at αS=pi/2
c     Perigee now along y → Sun on apsidal line → pi/2
      call sun_azimuth(0.d0, 0.d0, pi/2.d0, pi/2.d0, 0.d0,
     &                 res_atan)
      call assert('SA4 RAAN=90 shift = pi/2',
     &            res_atan, pi/2.d0, 1.d-10, npass, nfail)

c     SA5: Non-zero inclination, Sun in equatorial plane
c     i=45°, ω=0, Ω=0, Sun along x: αS=0, δS=0
c     l11=1, l12=0, l13=0 → l3=1
c     l21=0, l22=cos(45), l23=0 → l4=0
c     → atan2(1,0) = pi/2
      call sun_azimuth(45.d0*d2r, 0.d0, 0.d0, 0.d0, 0.d0,
     &                 res_atan)
      call assert('SA5 i=45 Sun on apsides=pi/2',
     &            res_atan, pi/2.d0, 1.d-10, npass, nfail)

c     SA6: Polar orbit (i=90°), ω=0, Ω=0, Sun along z
c     l13=sin(0)*sin(90)=0, l23=cos(0)*sin(90)=1
c     Sun along z: αS=0, δS=pi/2 → els=(0,0,1)
c     l3=l13*1=0, l4=l23*1=1 → atan2(0,1)=0
      call sun_azimuth(pi/2.d0, 0.d0, 0.d0, 0.d0, pi/2.d0,
     &                 res_atan)
      call assert('SA6 polar i=90 Sun@pole = 0',
     &            res_atan, 0.d0, 1.d-10, npass, nfail)

c     SA7: Output always in [0, 2*pi)
c     Various inputs should all give non-negative result
      call sun_azimuth(30.d0*d2r, 45.d0*d2r, 60.d0*d2r,
     &                 3.5d0, -0.3d0, res_atan)
      if (res_atan .ge. 0.d0 .and. res_atan .lt. 2.d0*pi) then
         write(*,*) '  [PASS]  SA7 azimuth in [0, 2pi)'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA7 azimuth in [0, 2pi)'
         nfail = nfail + 1
      end if

c     SA8: Symmetry — opposite Sun gives opposite quadrant
      call sun_azimuth(0.d0, 0.d0, 0.d0, 0.d0, 0.d0,
     &                 res_atan)
      call sun_azimuth(0.d0, 0.d0, 0.d0, pi, 0.d0,
     &                 hmag)
      call assert('SA8 opposite Sun = pi apart',
     &            dabs(hmag - res_atan), pi, 1.d-10,
     &            npass, nfail)

c     SA9: ω rotation shifts azimuth by same amount
c     Equatorial orbit, Sun along x, ω=0 → pi/2
c     ω=pi/4 should shift by pi/4
      call sun_azimuth(0.d0, 0.d0, 0.d0, 0.d0, 0.d0,
     &                 res_atan)
      call sun_azimuth(0.d0, pi/4.d0, 0.d0, 0.d0, 0.d0,
     &                 hmag)
      call assert('SA9 omega shift = pi/4',
     &            dabs(hmag - res_atan), pi/4.d0, 1.d-10,
     &            npass, nfail)

c     SA10: Full azimuth sweep — all 4 quadrants reachable
c     Equatorial orbit, vary αS from 0 to 2pi
      iall_ok = 1
      iq1 = 0
      iq2 = 0
      iq3 = 0
      iq4 = 0
      do i = 0, 35
         call sun_azimuth(0.d0, 0.d0, 0.d0,
     &        dble(i)*10.d0*d2r, 0.d0, res_atan)
         if (res_atan .lt. 0.d0 .or. res_atan .ge. 2.d0*pi)
     &      iall_ok = 0
         if (res_atan .ge. 0.d0 .and.
     &       res_atan .lt. pi/2.d0) iq1 = 1
         if (res_atan .ge. pi/2.d0 .and.
     &       res_atan .lt. pi) iq2 = 1
         if (res_atan .ge. pi .and.
     &       res_atan .lt. 1.5d0*pi) iq3 = 1
         if (res_atan .ge. 1.5d0*pi .and.
     &       res_atan .lt. 2.d0*pi) iq4 = 1
      end do
      if (iall_ok .eq. 1 .and. iq1+iq2+iq3+iq4 .eq. 4) then
         write(*,*) '  [PASS]  SA10 all 4 quadrants reached'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA10 all 4 quadrants reached'
         nfail = nfail + 1
      end if

c     SA11: Realistic GEO orbit (i=0.05°, e≈0, Ω=75°, ω=0°)
c     Sun at vernal equinox: αS≈0, δS≈0
c     Result should be finite and in [0, 2pi)
      call sun_azimuth(0.05d0*d2r, 0.d0, 75.d0*d2r,
     &                 0.d0, 0.d0, res_atan)
      if (res_atan .ge. 0.d0 .and. res_atan .lt. 2.d0*pi) then
         write(*,*) '  [PASS]  SA11 GEO orbit valid range'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA11 GEO orbit valid range'
         nfail = nfail + 1
      end if

c     SA12: GEO — Sun at summer solstice (αS≈90°, δS≈23.4°)
c     Result should differ from equinox (SA11)
      call sun_azimuth(0.05d0*d2r, 0.d0, 75.d0*d2r,
     &                 90.d0*d2r, 23.4d0*d2r, hmag)
      if (dabs(hmag - res_atan) .gt. 0.1d0) then
         write(*,*) '  [PASS]  SA12 GEO solstice differs'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA12 GEO solstice differs'
         nfail = nfail + 1
      end if

c     SA13: Realistic GTO (i=7°, e=0.73, ω=178°, Ω=240°)
c     Ariane 5 ESC-A (case A from manuscript Table 4)
c     Sun near winter solstice: αS≈270°, δS≈-23.4°
      call sun_azimuth(7.d0*d2r, 178.d0*d2r, 240.d0*d2r,
     &                 270.d0*d2r, -23.4d0*d2r, res_atan)
      if (res_atan .ge. 0.d0 .and. res_atan .lt. 2.d0*pi) then
         write(*,*) '  [PASS]  SA13 GTO Ariane valid range'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA13 GTO Ariane valid range'
         nfail = nfail + 1
      end if

c     SA14: GTO — varying Sun RA sweeps all quadrants
c     i=7°, ω=320°, Ω=240° (Ariane GTO config)
      iq1 = 0
      iq2 = 0
      iq3 = 0
      iq4 = 0
      do i = 0, 35
         call sun_azimuth(7.d0*d2r, 320.d0*d2r, 240.d0*d2r,
     &        dble(i)*10.d0*d2r, 0.d0, res_atan)
         if (res_atan .ge. 0.d0 .and.
     &       res_atan .lt. pi/2.d0) iq1 = 1
         if (res_atan .ge. pi/2.d0 .and.
     &       res_atan .lt. pi) iq2 = 1
         if (res_atan .ge. pi .and.
     &       res_atan .lt. 1.5d0*pi) iq3 = 1
         if (res_atan .ge. 1.5d0*pi .and.
     &       res_atan .lt. 2.d0*pi) iq4 = 1
      end do
      if (iq1+iq2+iq3+iq4 .eq. 4) then
         write(*,*) '  [PASS]  SA14 GTO all quadrants'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA14 GTO all quadrants'
         nfail = nfail + 1
      end if

c     SA15: Molniya orbit (i=63.4°, e=0.74, ω=270°, Ω=0°)
c     Sun at αS=180°, δS=0° (autumn equinox)
      call sun_azimuth(63.4d0*d2r, 270.d0*d2r, 0.d0,
     &                 180.d0*d2r, 0.d0, res_atan)
      if (res_atan .ge. 0.d0 .and. res_atan .lt. 2.d0*pi) then
         write(*,*) '  [PASS]  SA15 Molniya valid range'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA15 Molniya valid range'
         nfail = nfail + 1
      end if

c     SA16: GTO with high inclination (PSLV, i=19.2°)
c     ω=128°, Ω=166°, Sun at αS=160°, δS=12°
      call sun_azimuth(19.2d0*d2r, 128.d0*d2r, 166.d0*d2r,
     &                 160.d0*d2r, 12.d0*d2r, res_atan)
      if (res_atan .ge. 0.d0 .and. res_atan .lt. 2.d0*pi) then
         write(*,*) '  [PASS]  SA16 PSLV GTO valid range'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA16 PSLV GTO valid range'
         nfail = nfail + 1
      end if

c     SA17: Proton-M Briz-M (i=48.7°, ω=167°, Ω=1.4°)
c     Sun at αS=95°, δS=23°
      call sun_azimuth(48.7d0*d2r, 167.d0*d2r, 1.4d0*d2r,
     &                 95.d0*d2r, 23.d0*d2r, res_atan)
      if (res_atan .ge. 0.d0 .and. res_atan .lt. 2.d0*pi) then
         write(*,*) '  [PASS]  SA17 Briz-M HEO valid range'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA17 Briz-M HEO valid range'
         nfail = nfail + 1
      end if

c     SA18: Seasonal variation requires meaningful inclination
c     i=30°, ω=0, Ω=75°: winter vs summer δS
      call sun_azimuth(30.d0*d2r, 0.d0, 75.d0*d2r,
     &                 90.d0*d2r, -23.4d0*d2r, res_atan)
      call sun_azimuth(30.d0*d2r, 0.d0, 75.d0*d2r,
     &                 90.d0*d2r, 23.4d0*d2r, hmag)
      if (dabs(hmag - res_atan) .gt. 0.01d0) then
         write(*,*) '  [PASS]  SA18 seasonal shift i=30'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA18 seasonal shift i=30'
         nfail = nfail + 1
      end if

c     SA19: GTO RAAN sweep — azimuth varies smoothly
c     i=7°, ω=320°, Sun fixed at equinox
      iall_ok = 1
      do i = 0, 35
         call sun_azimuth(7.d0*d2r, 320.d0*d2r,
     &        dble(i)*10.d0*d2r, 0.d0, 0.d0, res_atan)
         if (res_atan .lt. 0.d0 .or. res_atan .ge. 2.d0*pi)
     &      iall_ok = 0
      end do
      if (iall_ok .eq. 1) then
         write(*,*) '  [PASS]  SA19 GTO RAAN sweep valid'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA19 GTO RAAN sweep valid'
         nfail = nfail + 1
      end if

c     SA20: Manuscript Case A (Ariane ESC-A)
c     i=6.1°, ω=320°, Ω=240°, αS≈280°, δS≈-23°
c     Just verify finite result in [0, 2pi)
      call sun_azimuth(6.1d0*d2r, 320.d0*d2r, 240.d0*d2r,
     &                 280.d0*d2r, -23.d0*d2r, res_atan)
      if (res_atan .ge. 0.d0 .and. res_atan .lt. 2.d0*pi
     &    .and. res_atan .eq. res_atan) then
         write(*,*) '  [PASS]  SA20 Case A finite azimuth'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  SA20 Case A finite azimuth'
         nfail = nfail + 1
      end if

c     ==============================================================
c     geo_coeff_body: file-parameterized gravity coefficient loader
c     (generalization added for non-Earth central bodies, e.g. a
c     lunar/Mars-centered driver depending on KSROP as a library --
c     verifies the file-path argument, order-0 (zonal) filtering,
c     and c_j indexing all work against a fixture distinct from the
c     231 MB EGM2008 file the default geo_coeff() wrapper reads).
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- geo_coeff_body (parameterized gravity file) ---'

      call geo_coeff_body(4, cj4,
     &     'test/fixture_geo_coeff.dat')

c     Fixture row "2 0  -0.108262617385222D-02 ..." -> c_j(2)
      call assert('GC1 c_j(2) from degree-2 zonal row',
     &            cj4(2), -dsqrt(5.d0)*(-0.108262617385222d-2),
     &            eps10, npass, nfail)

c     Fixture row "3 0   0.253243187000000D-05 ..." -> c_j(3)
c     (order-1/order-2 rows at degree 2 and order-1 at degree 3 must
c     be skipped, not mistaken for the next zonal term)
      call assert('GC2 c_j(3) from degree-3 zonal row',
     &            cj4(3), -dsqrt(7.d0)*(0.253243187d-5),
     &            eps10, npass, nfail)

c     Fixture row "4 0  -0.162351800000000D-05 ..." -> c_j(4)
      call assert('GC3 c_j(4) from degree-4 zonal row',
     &            cj4(4), -dsqrt(9.d0)*(-0.1623518d-5),
     &            eps10, npass, nfail)

c     GC3b/GC3c: the committed degree-100 EGM2008 head (the full file
c     is too large for git) loads to degree 100 -- J2 = 1.0826e-3 from
c     its normalized C20 = -0.484165143790815e-3
      call geo_coeff_body(100, cj100, 'input/EGM2008_to100_TideFree')
      call assert('GC3b J2 from the degree-100 file', cj100(2),
     &            -dsqrt(5.d0)*(-0.484165143790815d-3), eps10,
     &            npass, nfail)
      if (cj100(100) .ne. 0.d0 .and. dabs(cj100(100)) .lt. 1.d-6)
     &   then
         write(*,*) '  [PASS]  GC3c degree-100 term loaded'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  GC3c degree-100 term loaded'
         nfail = nfail + 1
      end if

c     AT1-AT3: shared ATM.DAT reader (atm_load/atm_alt_grid, v2.12.0)
      call atm_load('input/ATM.DAT', altt, dent, scht, 300, natm_t,
     &              ierr_t)
      if (ierr_t .eq. 0 .and. natm_t .eq. 291) then
         write(*,*) '  [PASS]  AT1 atm_load reads 291 rows'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  AT1 atm_load reads 291 rows'
         nfail = nfail + 1
      end if
      call assert('AT2 grid: 200 km at row 141', altt(141), 200.d3,
     &            eps10, npass, nfail)
      call assert('AT3 grid: 500 km at row 291', altt(291), 500.d3,
     &            eps10, npass, nfail)

c     ==============================================================
c     geo_coeff_tess22: (2,2) tesseral coefficient loader (issue #29,
c     Phase 3). The fixture's "2 2" row carries Earth's own real
c     EGM2008 C-bar22/S-bar22 values, so this also cross-checks the
c     sqrt(5/12) normalization factor against known literature
c     magnitudes (unnormalized C22~1.5745e-6, S22~-0.9038e-6), not
c     just internal self-consistency. Since v2.14.0 (KSROP#39) the
c     loader returns the potential-energy sign, -C22 and -S22.
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- geo_coeff_tess22 (degree-2 tesseral) ---'

      call geo_coeff_tess22('test/fixture_geo_coeff.dat', c22_t,
     &                      s22_t)

      call assert('GT1 C22 from fixture (2,2) row',
     &            c22_t, -dsqrt(5.d0/12.d0)*0.243938357328313d-5,
     &            eps10, npass, nfail)
      call assert('GT2 S22 from fixture (2,2) row',
     &            s22_t, -dsqrt(5.d0/12.d0)*(-0.140027370385934d-5),
     &            eps10, npass, nfail)
      call assert('GT3 -C22 near known Earth literature value',
     &            c22_t, -1.5745d-6, 5.d-10, npass, nfail)
      call assert('GT4 -S22 near known Earth literature value',
     &            s22_t, 0.9038d-6, 5.d-10, npass, nfail)

c     ==============================================================
c     tess22_force: (2,2) tesseral q(j)/tau contributions (issue
c     #29, Phase 4). Cross-checked against a finite-difference
c     gradient of the same Vhat22 potential (computed inline below,
c     independent of tess22_force's own internals) -- the same
c     check that caught two real errors during development (a wrong
c     prefactor and a missing 1/r in the potential itself) before
c     this formula was trusted.
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- tess22_force (degree-2 tesseral q/tau) ---'

      ut(1) = 3.1d0
      ut(2) = -2.4d0
      ut(3) = 5.2d0
      ut(4) = 1.6d0
      Rt_body = 2.3d0
      At_coef = 0.31d0
      Bt_coef = -0.17d0

      call tess22_force(ut, Rt_body, At_coef, Bt_coef, q22t, tau22t)

      rt = ut(1)**2+ut(2)**2+ut(3)**2+ut(4)**2
      Vt = Vhat22_fd(ut, Rt_body, At_coef, Bt_coef)

      ht = 1.0d-6
      max_err_q = 0.d0
      do j = 1,4
         do k = 1,4
            upt(k) = ut(k)
            umt(k) = ut(k)
         end do
         upt(j) = upt(j) + ht
         umt(j) = umt(j) - ht
         dV_fd = (Vhat22_fd(upt,Rt_body,At_coef,Bt_coef)
     &          - Vhat22_fd(umt,Rt_body,At_coef,Bt_coef)) / (2.d0*ht)
         q_fd = Vt*ut(j) + 0.5d0*rt*dV_fd
         err = dabs(q22t(j) - q_fd) / dabs(q_fd)
         if (err .gt. max_err_q) max_err_q = err
      end do
      call assert('TZ1 q22(j) matches finite-difference gradient',
     &            max_err_q, 0.d0, 1.d-6, npass, nfail)

      tau_fd = -2.d0*rt*Vt
      do j = 1,4
         do k = 1,4
            upt(k) = ut(k)
            umt(k) = ut(k)
         end do
         upt(j) = upt(j) + ht
         umt(j) = umt(j) - ht
         dV_fd = (Vhat22_fd(upt,Rt_body,At_coef,Bt_coef)
     &          - Vhat22_fd(umt,Rt_body,At_coef,Bt_coef)) / (2.d0*ht)
         tau_fd = tau_fd - 0.5d0*rt*ut(j)*dV_fd
      end do
      err_tau = dabs(tau22t - tau_fd) / dabs(tau_fd)
      call assert('TZ2 tau22 matches finite-difference gradient',
     &            err_tau, 0.d0, 1.d-6, npass, nfail)

c     ==============================================================
c     gmst_deg: Greenwich Mean Sidereal Time (issue #29, tesseral
c     harmonics -- body-fixed rotation angle for longitude lambda)
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- gmst_deg (Greenwich Mean Sidereal Time) ---'

c     GM1: at J2000.0 exactly (djd=2451545.0), dtt=0 and t=0, so the
c     formula reduces to its own leading constant -- a direct
c     identity check on the constant term.
      call gmst_deg(2451545.0d0, theta_gm)
      call assert('GM1 GMST at J2000.0 = leading constant',
     &            theta_gm, 280.46061837d0, eps10, npass, nfail)

c     GM2: range check across several epochs spanning decades --
c     result must always be normalized to [0,360).
      iall_ok = 1
      do i = 0, 20
         djd_gm = 2400000.5d0 + dble(i)*2000.d0
         call gmst_deg(djd_gm, theta_gm)
         if (theta_gm .lt. 0.d0 .or. theta_gm .ge. 360.d0)
     &      iall_ok = 0
      end do
      if (iall_ok .eq. 1) then
         write(*,*) '  [PASS]  GM2 range in [0,360) across 21 epochs'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  GM2 range in [0,360) across 21 epochs'
         nfail = nfail + 1
      end if

c     GM3: self-consistency -- advancing by exactly 1 solar day must
c     advance GMST by the formula's own linear rate coefficient
c     (360.98564736629 deg/day), modulo 360, independent of any
c     external reference value.
      call gmst_deg(2451545.0d0, theta_a)
      call gmst_deg(2451546.0d0, theta_b)
      dtheta_gm = theta_b - theta_a
      if (dtheta_gm .lt. 0.d0) dtheta_gm = dtheta_gm + 360.d0
      call assert('GM3 one-day advance matches linear rate mod 360',
     &            dtheta_gm, dmod(360.98564736629d0, 360.d0),
     &            1.d-8, npass, nfail)

c     ==============================================================
c     TB. Potential of the Sun and Moon and the w update (issue #40)
c     ==============================================================
      gm_tb = 4902.801076d0

c     TB1: a long series equals the closed form of a point mass,
c     -mu(1/|x-b| - 1/R - x.b/R^3)
      xa(1) = -12000.d0
      xa(2) = 31000.d0
      xa(3) = 9000.d0
      ba(1) = 210000.d0
      ba(2) = 300000.d0
      ba(3) = 120000.d0
      Rb_tb = vmn(ba)
      do i = 1,3
         xb(i) = xa(i)-ba(i)
      end do
      Vex = -gm_tb*(1.d0/vmn(xb)-1.d0/Rb_tb
     &      -dotp3(xa,ba)/Rb_tb**3)
      Vse = third_body_pot(20,xa,ba,gm_tb)
      call assert('TB1 third_body_pot(20) = closed form, relative',
     &            Vse/Vex, 1.d0, 1.d-10, npass, nfail)

c     TB2: degree 2 by hand, -mu r^2 P_2(cos)/R^3
      cph = dotp3(xa,ba)/(vmn(xa)*Rb_tb)
      Vha = -gm_tb*vmn(xa)**2*(1.5d0*cph**2-0.5d0)/Rb_tb**3
      call assert('TB2 third_body_pot(2) = -mu r^2 P2/R^3, relative',
     &            third_body_pot(2,xa,ba,gm_tb)/Vha, 1.d0, 1.d-13,
     &            npass, nfail)

c     TB3: exactly zero for a body at rest and for a body that is off
      call third_body_dpot(8,xa,xb,xa,ba,ba,ba,gm_tb,dVa)
      call assert('TB3 body at rest: dV = 0', dVa, 0.d0, 0.d0,
     &            npass, nfail)
      call third_body_dpot(8,xa,xb,xa,ba,xa,xb,0.d0,dVa)
      call assert('TB3 body off (mu = 0): dV = 0', dVa, 0.d0, 0.d0,
     &            npass, nfail)
      call third_body_dpot(1,xa,xb,xa,ba,xa,xb,gm_tb,dVa)
      call assert('TB3 body off (degree 1): dV = 0', dVa, 0.d0, 0.d0,
     &            npass, nfail)

c     TB4: satellite (period 1 day) and Moon (27.3 days) on circles,
c     a quarter of a day in n steps, against the integral of the
c     explicit dV/dt (2000 midpoint intervals, central differences).
c     Halving the step must reduce the error by about 2^4 = 16.
      sv = 0.d0
      do k = 1,2000
         tk = (dble(k)-0.5d0)*21600.d0/2000.d0
         call tb_circ(tk,42164.d0,86164.d0,0.3d0,xa)
         call tb_circ(tk+30.d0,384400.d0,2360592.d0,0.1d0,ba)
         call tb_circ(tk-30.d0,384400.d0,2360592.d0,0.1d0,bb)
         sv = sv+(third_body_pot(8,xa,ba,gm_tb)
     &           -third_body_pot(8,xa,bb,gm_tb))/60.d0*10.8d0
      end do
      do j = 1,2
         nq = 3*2**(j-1)
         ht = 21600.d0/dble(nq)
         dVs = 0.d0
         do k = 1,nq
            tk = dble(k-1)*ht
            call tb_circ(tk,42164.d0,86164.d0,0.3d0,xa)
            call tb_circ(tk+0.5d0*ht,42164.d0,86164.d0,0.3d0,xb)
            call tb_circ(tk+ht,42164.d0,86164.d0,0.3d0,xc)
            call tb_circ(tk,384400.d0,2360592.d0,0.1d0,ba)
            call tb_circ(tk+0.5d0*ht,384400.d0,2360592.d0,0.1d0,bb)
            call tb_circ(tk+ht,384400.d0,2360592.d0,0.1d0,bc)
            call third_body_dpot(8,xa,xb,xc,ba,bb,bc,gm_tb,dVa)
            dVs = dVs+dVa
         end do
         errq(j) = dabs(dVs/sv-1.d0)
      end do
      call assert('TB4 third_body_dpot = integral of dV/dt, relative',
     &            errq(2), 0.d0, 1.d-4, npass, nfail)
      call assert('TB4 error ratio at half the step (4th order)',
     &            errq(1)/errq(2), 16.d0, 4.d0, npass, nfail)

c     TB5: ks_shift_w lowers w^2 by dV/2 and keeps x, v and t
      xsh(1) = -5000.d0
      xsh(2) = 9000.d0
      xsh(3) = 2500.d0
      vsh(1) = -5.1d0
      vsh(2) = -1.7d0
      vsh(3) = 2.3d0
      wsh = dsqrt(0.5d0*(398600.4415d0/vmn(xsh)
     &      -0.5d0*dotp3(vsh,vsh)))
      call car2ks(xsh,vsh,ush,ussh,wsh)
      Esh = 7.7d0
      Tsh = 12345.678d0
      csh = dcos(0.5d0*Esh)
      ssh = dsin(0.5d0*Esh)
      w0sh = wsh
      dVsh = 1.d-3
      call ks_shift_w(ysh,ush,ussh,wsh,Tsh,csh,ssh,dVsh)
      call assert('TB5 ks_shift_w: w^2 falls by dV/2',
     &            w0sh**2-ysh(10)**2, 0.5d0*dVsh, 1.d-14, npass, nfail)
      call ks2ksr(ysh,ush,ussh,Esh,csh,ssh)
      call ks2car(ush,ussh,x2sh,v2sh,ysh(10))
      call assert('TB5 ks_shift_w keeps the position',
     &            dabs(x2sh(1)-xsh(1))+dabs(x2sh(2)-xsh(2))
     &            +dabs(x2sh(3)-xsh(3)), 0.d0, 1.d-10, npass, nfail)
      call assert('TB5 ks_shift_w keeps the velocity',
     &            dabs(v2sh(1)-vsh(1))+dabs(v2sh(2)-vsh(2))
     &            +dabs(v2sh(3)-vsh(3)), 0.d0, 1.d-13, npass, nfail)
      call assert('TB5 ks_shift_w keeps the time',
     &            ysh(1)-dotp4(ush,ussh)/ysh(10), Tsh, 1.d-10,
     &            npass, nfail)

c     ==============================================================
c     Summary
c     ==============================================================
      write(*,*) '=============================================='
      write(*,200) npass + nfail, npass, nfail
 200  format(' Total: ',i3,'   Passed: ',i3,'   Failed: ',i3)
      write(*,*) '=============================================='

      if (nfail .gt. 0) stop 1
      stop
      end

c     ============================================================
      subroutine assert(label, got, expected, tol, npass, nfail)
c     Absolute tolerance check: |got - expected| <= tol
c     Reports PASS/FAIL and updates counters.
c     ============================================================
      implicit double precision (a-h, o-z)
      character*(*) label
      integer npass, nfail

      diff = dabs(got - expected)
      if (diff .le. tol) then
         write(*,10) 'PASS', label
         npass = npass + 1
      else
         write(*,20) 'FAIL', label, got, expected, diff
         nfail = nfail + 1
      end if
 10   format('  [',a4,']  ',a)
 20   format('  [',a4,']  ',a,/,
     &       '           got=',e20.13,'  exp=',e20.13,
     &       '  diff=',e10.3)
      return
      end

c     ============================================================
      subroutine tb_circ(t,a,P,ai,x)
c     point on a circle of radius a, period P, inclination ai (TB4)
      implicit double precision (a-h,o-z)
      dimension x(3)
      ph = 8.d0*datan(1.d0)*t/P
      x(1) = a*dcos(ph)
      x(2) = a*dsin(ph)*dcos(ai)
      x(3) = a*dsin(ph)*dsin(ai)
      return
      end

c     ============================================================
      function Vhat22_fd(uf, R_body, A_coef, B_coef)
c     Standalone (independent of tess22_force) evaluation of the
c     (2,2) tesseral potential, used only for the finite-difference
c     cross-check test above -- deliberately NOT calling any
c     production subroutine, so the test doesn't just check
c     tess22_force against itself.
c     ============================================================
      implicit double precision (a-h,o-z)
      dimension uf(4)

      x1f = uf(1)**2 - uf(2)**2 - uf(3)**2 + uf(4)**2
      x2f = 2.d0*(uf(1)*uf(2) - uf(3)*uf(4))
      rf = uf(1)**2+uf(2)**2+uf(3)**2+uf(4)**2

      Wf = A_coef*(x1f**2-x2f**2) + 2.d0*B_coef*x1f*x2f
      Vhat22_fd = 3.d0*R_body**2/rf**5 * Wf

      return
      end
