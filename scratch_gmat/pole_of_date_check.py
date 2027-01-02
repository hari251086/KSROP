"""Earth pole test (issue #41). KSROP applies the geopotential about the J2000 pole. J2 is axisymmetric, so running the same
driver from a state rotated into the mean (precession) or true (precession and nutation) equator of date, and rotating
the result back, gives the motion about the pole of date. Compared with GMAT R2026a (degree 2, order 0), which uses the
pole of date, and over 30 days between the two KSROP runs.
Usage: python scratch_gmat/pole_of_date_check.py <driver> <GmatConsole> <outdir>"""
import sys, os, math, shutil, subprocess, importlib.util, csv
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.dont_write_bytecode = True
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load(n, p):
    s = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
c = load("c22", os.path.join(REPO, "scratch_gmat", "c22_sign_test.py")); k = load("k", os.path.join(REPO, "test", "test_thirdbody_cart.py"))
EXE, GMAT, OUT = os.path.abspath(sys.argv[1]), sys.argv[2], os.path.abspath(sys.argv[3]); AS = math.pi/648000
def R(ax, a):
    s, q = math.sin(a), math.cos(a); i, j = (ax+1) % 3, (ax+2) % 3; m = np.eye(3); m[i, i] = m[j, j] = q; m[i, j] = s; m[j, i] = -s; return m
def prec(jd):   # IAU 1976, J2000 -> mean equator and equinox of date
    T = (jd-2451545)/36525; z = lambda a, b, d: (a*T+b*T*T+d*T**3)*AS
    return R(2, -z(2306.2181, 1.09468, .018203)) @ R(1, z(2004.3109, -.42665, -.041833)) @ R(2, -z(2306.2181, .30188, .017998))
def nut(jd):    # IAU 1980, four largest terms
    T = (jd-2451545)/36525; d = math.radians; O = d(125.04452-1934.136261*T); L = d(280.4665+36000.7698*T); M = d(218.3165+481267.8813*T)
    dp = (-17.20*math.sin(O)-1.32*math.sin(2*L)-.23*math.sin(2*M)+.21*math.sin(2*O))*AS; de = (9.20*math.cos(O)+.57*math.cos(2*L)+.10*math.cos(2*M)-.09*math.cos(2*O))*AS
    e = d(23.439291-.0130042*T); return R(0, -(e+de)) @ R(2, -dp) @ R(0, e)
J2F = os.path.join(OUT, "j2.dat"); os.makedirs(OUT, exist_ok=True)
with open(J2F, "w") as f:
    for p in c.degree2_rows(): f.write(f"{int(p[0]):5d}{int(p[1]):5d} " + (f"{p[2]} {p[3]}" if p[1] == "0" else "0.0D+00 0.0D+00") + f" {p[4]} {p[5]}\n")
def ks(tag, x, v, nrev, steps, M, iso):
    d = os.path.join(OUT, tag); q = lambda a: list(map(float, M @ np.array(a)))
    k.write_inputs(d, q(x), q(v), nrev, steps, 2, 0, 0, egm=J2F)
    p = os.path.join(d, "input", "input.opm"); s = open(p).read().replace("2016-09-20T00:00:00.000", iso); open(p, "w").write(s)
    r = subprocess.run([EXE], cwd=d, capture_output=True, text=True, env=c.ENV); assert r.returncode == 0, r.stderr[-300:]
    t, xe, ve = k.end_state(d, nrev); return t, M.T @ np.array(xe), M.T @ np.array(ve)
def gm(name):
    case = c.CASES[name]; s = case["state"]; a = 1/(2/np.linalg.norm(s[:3]) - np.dot(s[3:], s[3:])/c.MU); tend = case["nrev"]*2*math.pi*math.sqrt(a**3/c.MU)*1.01+120
    d = os.path.join(OUT, "gmat"); os.makedirs(d, exist_ok=True); scr, rep = os.path.join(d, name+".script"), os.path.join(d, name+".txt")
    if os.path.exists(rep): os.remove(rep)
    c.write_gmat(scr, rep, case, 0, tend); c.run([GMAT, "-r", scr], os.path.dirname(GMAT), scr+".log"); return c.read_gmat(rep)
def main():
    rows = []
    P = prec(c.JD0); N = nut(c.JD0) @ P; I = np.eye(3); iso = "2026-12-30T00:00:00.000"
    print("pole offset deg: mean %.4f true %.4f" % tuple(math.degrees(math.acos(m[2, 2])) for m in (P, N)))
    with ThreadPoolExecutor(4) as p:
        g = {n: p.submit(gm, n) for n in c.CASES}
        h = {(n, t): p.submit(ks, f"{n}_{t}", c.CASES[n]["state"][:3], c.CASES[n]["state"][3:], c.CASES[n]["nrev"], 360, m, iso) for n in c.CASES for t, m in (("j2000", I), ("mean", P), ("true", N))}
        for (n, t), f in h.items():
            r = f.result(); e = 1e3*np.linalg.norm(r[1]-c.herm(*g[n].result(), r[0])); rows.append(("gmat", n, t, e)); print("KSROP - GMAT, J2 only", n, t, "%.2f m" % e)
        orb = {"LEO 500 km, 51.6 deg": (6878.1363, .001, 51.6, 45, 0, 0, 457), "LEO 800 km, 98.6 deg": (7178.1363, .001, 98.6, 45, 0, 0, 428), "GTO": k.CASES["gto"], "Molniya": k.CASES["molniya"], "GEO": k.CASES["geo"]}
        h = {(n, t): p.submit(ks, f"m{i}_{t}", *k.oe2cart(*o[:6]), o[6], 144, m, iso) for i, (n, o) in enumerate(orb.items()) for t, m in (("j2000", I), ("true", N))}
        for n in orb:
            a, b = h[n, "j2000"].result(), h[n, "true"].result(); r = (b[0], list(b[1]), list(b[2])); e = math.dist(a[1], k.shift(r, a[0])); hh = np.cross(b[1], b[2]); cross = abs(np.dot(a[1]-np.array(k.shift(r, a[0])), hh/np.linalg.norm(hh)))
            rows.append(("30d", n, a[0]/86400, e, cross)); print("J2000 pole against pole of date", n, "%.2f d: %.2f km, cross-track %.2f km" % (a[0]/86400, e, cross))
    with open(os.path.join(OUT, "pole.csv"), "w", newline="") as f: csv.writer(f).writerows(rows)
main()
