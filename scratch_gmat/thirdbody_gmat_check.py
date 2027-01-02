"""KSROP against GMAT for the Sun and Moon, 1 revolution and about 30 days (KSROP#40).

Point-mass Earth plus the Sun, the Moon, or both, for the orbits of test/test_thirdbody_cart.py
at 288 steps per revolution. GMAT uses DE405 positions, KSROP its own analytical series
(solarnpv, lunarpv), so the two cannot agree exactly. To show how much of the difference comes
from the ephemerides, scratch_gmat/thirdbody_cart_ref.F integrates the same case in Cartesian
coordinates with KSROP's ephemerides:
  KSROP-GMAT   whole difference
  eph          Cartesian integration with KSROP's ephemerides minus GMAT
  KSROP-Cart   what is left for the KS propagator (and the series truncated at degree 4, 8)

Usage (GMAT R2026a or later; build the reference as described in test_thirdbody_cart.py):
  python scratch_gmat/thirdbody_gmat_check.py --exe <driver_KS> --ref <ref> --gmat <GmatConsole>
      --work <dir> [--old <older driver_KS>]
"""
import argparse, math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test"))
import test_thirdbody_cart as T

BODIES = {"Sun": (4, 0), "Moon": (0, 8), "Sun+Moon": (4, 8)}


def driver(exe, d, x, v, nrev, sun, moon):
    T.write_inputs(d, x, v, nrev, 288, 0, sun, moon)
    p = subprocess.run([exe], cwd=d, capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(f"{d}: driver failed\n{p.stdout}\n{p.stderr}")
    return T.end_state(d, nrev)


def gmat(console, d, x, v, points, times):
    os.makedirs(d, exist_ok=True)
    rep, scr = os.path.join(d, "report.txt"), os.path.join(d, "run.script")
    if os.path.exists(rep):
        os.remove(rep)
    out = "Report Rep SC.ElapsedSecs " + " ".join(
        f"SC.EarthMJ2000Eq.{c}" for c in ("X", "Y", "Z", "VX", "VY", "VZ")) + ";\n"
    with open(scr, "w") as f:
        f.write("Create Spacecraft SC;\nGMAT SC.DateFormat = UTCGregorian;\n"
                "GMAT SC.Epoch = '20 Sep 2016 00:00:00.000';\n"
                "GMAT SC.CoordinateSystem = EarthMJ2000Eq;\nGMAT SC.DisplayStateType = Cartesian;\n")
        for k, c in zip(("X", "Y", "Z", "VX", "VY", "VZ"), x + v):
            f.write(f"GMAT SC.{k} = {c:.15f};\n")
        f.write(f"""Create ForceModel FM;
GMAT FM.CentralBody = Earth;
GMAT FM.PointMasses = {{{points}}};
GMAT FM.Drag = None;
GMAT FM.SRP = Off;
GMAT FM.RelativisticCorrection = Off;
Create Propagator Prop;
GMAT Prop.FM = FM;
GMAT Prop.Type = RungeKutta89;
GMAT Prop.InitialStepSize = 10;
GMAT Prop.Accuracy = 1e-13;
GMAT Prop.MinStep = 0;
GMAT Prop.MaxStep = 600;
Create ReportFile Rep;
GMAT Rep.Filename = '{rep}';
GMAT Rep.Precision = 16;
GMAT Rep.WriteHeaders = false;
BeginMissionSequence;
""")
        last = 0.0
        for t in times:
            f.write(f"Propagate Prop(SC) {{SC.ElapsedSecs = {t - last:.6f}}};\n" + out)
            last = t
    p = subprocess.run([console, "-l", os.path.join(d, "gmat.log"), "-r", scr],
                       cwd=os.path.dirname(console), capture_output=True, text=True, timeout=900)
    if not os.path.exists(rep):
        raise SystemExit(f"GMAT wrote no report for {scr}\n{p.stdout[-2000:]}")
    rows = [[float(c) for c in l.split()] for l in open(rep) if l.strip()]
    return [(t, r[1:4], r[4:7]) for t, r in zip(times, rows)]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for k in ("--exe", "--ref", "--gmat", "--work"):
        ap.add_argument(k, required=True)
    ap.add_argument("--old")
    a = ap.parse_args()
    a.exe, a.ref, a.gmat, a.work = map(os.path.abspath, (a.exe, a.ref, a.gmat, a.work))

    def one(job):
        name, body = job
        *el, nmax = T.CASES[name]
        sun, moon = BODIES[body]
        x, v = T.oe2cart(*el)
        d = os.path.join(a.work, f"{name}_{body.replace('+', '_')}")
        new = [driver(a.exe, f"{d}_new{n}", x, v, n, sun, moon) for n in (1, nmax)]
        times = [s[0] for s in new]
        points = "Earth" + (", Sun" if sun else "") + (", Luna" if moon else "")
        G = gmat(a.gmat, d + "_gmat", x, v, points, times)
        C = T.reference(a.ref, x, v, 0, -(sun > 0), -(moon > 0), times, 11520)
        out = []
        for k, n in enumerate((1, nmax)):
            line = (f"{name:8s} {body:9s} {n:3d} rev {times[k]/86400:7.3f} d  "
                    f"{math.dist(new[k][1], G[k][1]):11.4f} {math.dist(C[k][1], G[k][1]):11.4f} "
                    f"{math.dist(new[k][1], C[k][1]):11.4f}")
            if a.old:
                o = driver(os.path.abspath(a.old), f"{d}_old{n}", x, v, n, sun, moon)
                line += f" {math.dist(o[1], T.shift(G[k], o[0])):11.4f}"
            out.append(line)
        return "\n".join(out)

    print("|dr| in km                          KSROP-GMAT         eph  KSROP-Cart"
          + ("    old-GMAT" if a.old else ""))
    with ThreadPoolExecutor(T.MAX_PROC) as pool:
        for text in pool.map(one, [(n, b) for n in T.CASES for b in BODIES]):
            print(text, flush=True)


if __name__ == "__main__":
    main()
