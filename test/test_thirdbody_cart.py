"""driver_KS against a Cartesian integration with the same Sun and Moon (KSROP#40).

Three orbits (GTO, Molniya, GEO) run for about 30 days with a degree-10 geopotential, the
Sun (degree 4) and the Moon (degree 8). The end states must match a Cartesian integration of
the same force model (scratch_gmat/thirdbody_cart_ref.F: same coefficients, ephemerides and
truncated third-body series; no KS elements). Up to v2.14.1 the energy element w did not
follow the motion of the Sun and Moon, and these orbits were off by 275, 27 and 3.9 km.

The driver's state and time come from the KS elements in *_Regular.out, because an OEM epoch
is rounded to 1 ms (5 m at GTO perigee).

Usage:
  python test/test_thirdbody_cart.py <driver_KS executable>
compares with the stored reference states REF. To integrate the reference again:
  gfortran -std=legacy -O2 -static -o <ref> scratch_gmat/thirdbody_cart_ref.F \
      src/Cunningham.F src/Subrouts.F src/Legendre.F
  python test/test_thirdbody_cart.py <driver_KS> --ref <ref> [--steps 72 144 288]
      [--cases gto molniya geo] [--ngeo 10] [--sun 4] [--moon 8] [--refsteps 11520] [--emit]
--emit prints the reference states in the form of REF. Nothing in input/ or output/ is touched.
"""
import argparse, glob, math, os, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MU, RE, MUS, MUM = 3.986004415e5, 6378.1363, 1.32712440018e11, 4.902801076e3
MAX_PROC = 4                         # core cap of this machine
JD0 = 2457651.5                      # 2016-09-20 00:00
# a, e, i, node, argument of perigee, true anomaly, revolutions
CASES = {"gto": (24500., .73, 7., 45., 178., 45., 67),
         "molniya": (26600., .74, 63.4, 270., 270., 45., 60),
         "geo": (42164., .001, .1, 0., 0., 45., 30)}
# The issue asks for 15 m at 144 steps per revolution; 2.1 to 3.0 m are reached at the end of the run.
TOL_M = 5.0
# t (s), x (km), v (km/s) of the Cartesian reference, 11520 steps per revolution
REF = {
    "gto": (2547620.753367, [396.206563, -7197.914345, -777.627556],
            [9.411022195, -2.093517769, -0.856308941]),
    "molniya": (2592502.806017, [-2933.117977, -5575.950527, -4938.068237],
                [1.190517043, -8.328955292, 3.717141610]),
    "geo": (2584550.482148, [29620.518580, 29959.944067, 34.418710],
            [-2.186617027, 2.164794327, 0.005823554])}


def oe2cart(a, e, i, O, w, nu):
    i, O, w, nu = map(math.radians, (i, O, w, nu))
    p = a * (1 - e * e)
    r = p / (1 + e * math.cos(nu))
    X, Y = r * math.cos(nu), r * math.sin(nu)
    VX, VY = -math.sqrt(MU / p) * math.sin(nu), math.sqrt(MU / p) * (e + math.cos(nu))
    cO, sO, cw, sw, ci, si = (math.cos(O), math.sin(O), math.cos(w), math.sin(w),
                              math.cos(i), math.sin(i))
    R = [[cO*cw - sO*sw*ci, -cO*sw - sO*cw*ci], [sO*cw + cO*sw*ci, -sO*sw + cO*cw*ci],
         [sw*si, cw*si]]
    return [q[0]*X + q[1]*Y for q in R], [q[0]*VX + q[1]*VY for q in R]


def write_inputs(d, x, v, nrev, steps, ngeo, sun, moon, egm=None):
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, "input"))
    os.makedirs(os.path.join(d, "output"))
    shutil.copy(os.path.join(REPO, "input", "ATM.DAT"), os.path.join(d, "input"))
    shutil.copy(egm or os.path.join(REPO, "input", "EGM2008_to100_TideFree"),
                os.path.join(d, "input", "EGM2008_to2190_TideFree"))
    with open(os.path.join(d, "input", "const_new.dat"), "w") as f:
        f.write(f"{MU!r} {RE!r} 1.495978707d08 {MUS!r} {MUM!r}\n"
                f"{ngeo} {max(sun, 2)} {max(moon, 2)}\n4.56d-6\n")
    with open(os.path.join(d, "input", "input.dat"), "w") as f:
        f.write(f"{nrev} {steps} 1d-15\n{int(ngeo > 1)} {int(sun > 0)} {int(moon > 0)}\n"
                "50.0 0 7.2921150d-5 3.35281066d-3 1.0\n1.2 0.01 0 1\n")
    with open(os.path.join(d, "input", "input.opm"), "w") as f:
        f.write("CCSDS_OPM_VERS = 2.0\nMETA_START\nCENTER_NAME    = EARTH\n"
                "REF_FRAME      = EME2000\nTIME_SYSTEM    = UTC\nMETA_STOP\n"
                "EPOCH          = 2016-09-20T00:00:00.000\n")
        for k, val in zip(("X", "Y", "Z", "X_DOT", "Y_DOT", "Z_DOT"), x + v):
            f.write(f"{k:<15}= {val:.17e}\n")


def elements_to_state(y, E):
    """t, x, v from the KS regular elements (tau, alpha(4), beta(4), w) at E."""
    ce, se = math.cos(0.5*E), math.sin(0.5*E)
    u = [y[i+1]*ce + y[i+5]*se for i in range(4)]
    us = [0.5*(-y[i+1]*se + y[i+5]*ce) for i in range(4)]
    w, r = y[9], sum(c*c for c in u)
    c = 4*w/r
    x = [u[0]**2 - u[1]**2 - u[2]**2 + u[3]**2, 2*(u[0]*u[1] - u[2]*u[3]),
         2*(u[0]*u[2] + u[1]*u[3])]
    v = [c*(u[0]*us[0] - u[1]*us[1] - u[2]*us[2] + u[3]*us[3]),
         c*(u[1]*us[0] + u[0]*us[1] - u[3]*us[2] - u[2]*us[3]),
         c*(u[2]*us[0] + u[3]*us[1] + u[0]*us[2] + u[1]*us[3])]
    return y[0] - sum(p*q for p, q in zip(u, us))/w, x, v, r/(2*w)


def end_state(d, nrev):
    """t, x, v of the last point, t to about 1e-7 s.

    The elements come from Regular.out. E is not printed to full precision there, so it is
    found from the OEM position (an error in E only moves the point along the orbit, t with it).
    """
    reg, = glob.glob(os.path.join(d, "output", "KSROP_*_Regular.out"))
    oem, = glob.glob(os.path.join(d, "output", "KSROP_*.oem"))
    y = [float(c) for c in open(reg).read().split()[-10:]]
    data = open(oem).read().split("DATA_START")[1].split("DATA_STOP")[0].strip().splitlines()
    xo = [float(c) for c in data[-1].split()[1:4]]
    E = 2*math.pi*nrev
    for _ in range(50):
        t, x, v, dtdE = elements_to_state(y, E)
        dE = sum((p - q)*c for p, q, c in zip(xo, x, v)) / sum(c*c for c in v) / dtdE
        E += dE
        if abs(dE) < 1e-13:
            break
    t, x, v, _ = elements_to_state(y, E)
    if math.dist(x, xo) > 2e-6:
        raise SystemExit(f"{d}: Regular.out and OEM differ by {1e6*math.dist(x, xo):.1f} mm")
    return t, x, v


def reference(ref, x, v, ngeo, sun, moon, times, refsteps):
    inp = "\n".join([os.path.join(REPO, "input", "EGM2008_to100_TideFree"), repr(JD0),
                     f"{MU!r} {RE!r} {MUS!r} {MUM!r}", f"{ngeo} {sun} {moon}",
                     " ".join(f"{c:.17e}" for c in x + v), str(refsteps), str(len(times))]
                    + [f"{t:.9f}" for t in times]) + "\n"
    p = subprocess.run([ref], input=inp, capture_output=True, text=True, check=True)
    rows = [[float(c) for c in l.split()] for l in p.stdout.splitlines() if l.strip()]
    return [(r[0], r[1:4], r[4:7]) for r in rows[-len(times):]]


def shift(ref, t):
    """Reference state moved over the small time difference t - ref[0] (two-body, 3rd order)."""
    dt, x, v = t - ref[0], ref[1], ref[2]
    r = math.sqrt(sum(c*c for c in x))
    rv = sum(p*q for p, q in zip(x, v))
    acc = [-MU*c/r**3 for c in x]
    jerk = [-MU*(q/r**3 - 3*rv*c/r**5) for c, q in zip(x, v)]
    return [c + dt*(q + dt*(p/2 + dt*j/6)) for c, q, p, j in zip(x, v, acc, jerk)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("exe")
    ap.add_argument("--ref")
    ap.add_argument("--work")
    ap.add_argument("--steps", type=int, nargs="+", default=[144])
    ap.add_argument("--cases", nargs="+", default=list(CASES))
    ap.add_argument("--ngeo", type=int, default=10)
    ap.add_argument("--sun", type=int, default=4)
    ap.add_argument("--moon", type=int, default=8)
    ap.add_argument("--refsteps", type=int, default=11520)
    ap.add_argument("--emit", action="store_true")
    a = ap.parse_args()
    a.exe = os.path.abspath(a.exe)
    if a.ref:
        a.ref = os.path.abspath(a.ref)
    elif (a.ngeo, a.sun, a.moon) != (10, 4, 8):
        ap.error("the stored reference is for --ngeo 10 --sun 4 --moon 8; give --ref")
    work = a.work or tempfile.mkdtemp(prefix="ksrop_thirdbody_")

    def one(job):
        name, steps = job
        *el, nrev = CASES[name]
        x, v = oe2cart(*el)
        d = os.path.join(work, f"{name}_{steps}")
        write_inputs(d, x, v, nrev, steps, a.ngeo, a.sun, a.moon)
        p = subprocess.run([a.exe], cwd=d, capture_output=True, text=True)
        if p.returncode:
            return f"  [FAIL]  {name}: driver failed\n{p.stdout}\n{p.stderr}", False
        t, xd, _ = end_state(d, nrev)
        note = ""
        if a.ref:
            r = reference(a.ref, x, v, a.ngeo, a.sun, a.moon, [t], a.refsteps)[0]
            if steps == a.steps[-1]:
                h = reference(a.ref, x, v, a.ngeo, a.sun, a.moon, [t], a.refsteps // 2)[0]
                note = f"; reference, half the steps: {1e3*math.dist(r[1], h[1]):.3f} m"
            if a.emit:
                note += (f"\n    \"{name}\": ({r[0]:.6f}, [" + ", ".join(f"{c:.6f}" for c in r[1])
                         + "], [" + ", ".join(f"{c:.9f}" for c in r[2]) + "]),")
        else:
            r = REF[name]
        dr = 1e3 * math.dist(xd, shift(r, t))
        # a large t difference (seconds) is itself a failure and breaks shift(); dr shows it
        ok = dr < TOL_M
        return (f"  [{'PASS' if ok else 'FAIL'}]  {name:8s} {steps:4d} steps/rev, {t/86400:.2f} d:"
                f" |dr| = {dr:.2f} m (limit {TOL_M:.0f} m){note}"), ok

    print("=" * 50)
    print(" driver_KS: Sun and Moon against a Cartesian integration")
    print("=" * 50)
    jobs = [(name, steps) for name in a.cases for steps in a.steps]
    npass = 0
    with ThreadPoolExecutor(MAX_PROC) as pool:      # each job runs one process at a time
        for line, ok in pool.map(one, jobs):
            print(line, flush=True)
            npass += ok
    print("=" * 50)
    print(f" Total: {len(jobs)}   Passed: {npass}   Failed: {len(jobs) - npass}")
    if not a.work:
        shutil.rmtree(work, ignore_errors=True)
    sys.exit(npass != len(jobs))


if __name__ == "__main__":
    main()
