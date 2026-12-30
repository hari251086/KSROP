"""GMAT differential sign test for the m>0 geopotential terms (KSROP#39).

GMAT's degree-2 order-2 signal  S_G = GMAT(Degree 2, Order 2) - GMAT(Degree 2, Order 0)
KSROP's signal                  S_K = KSROP(full degree 2)     - KSROP((2,0) only)
must point the same way: PASS needs median cos(S_K, S_G) > 0.999 and
max|S_K - S_G| / max|S_G| < 0.1, in both cases:
  LEO  a = 7000 km, e = 0.001, i = 51.6 deg, 15 revs (about 1 day)
  GEO  r = 42164.17 km, i = 0.1 deg, 30 deg E, 3 revs
A third KSROP run with the m>0 file coefficients negated must FAIL the same
test (cos about -1), which shows the test can tell the two signs apart.
Every other force is off (Sun/Moon degree 0, no drag, no SRP).

Before v2.14.0 the shipped code gave cos = -1.00000 in both cases.
The S_K - S_G residual left after the fix is the J2-only difference between
the two codes, the same for every KSROP variant.

Usage (Python 3 with numpy; KSROP built; GMAT R2026a or later):
  python scratch_gmat/c22_sign_test.py --gmat <path to GmatConsole.exe>
      [--exe <driver_KS.exe>] [--work <scratch dir>] [--before "<command>"]
--gmat may also come from the GMAT_CONSOLE environment variable. --exe
defaults to the newest build/*/app/driver_KS(.exe). --work defaults to
<TMP>/ksrop_c22_sign_test. --before runs a shell command ahead of each of
the 10 processes (for example a wait-for-free-cores script). Runs take about
3 minutes in all, one process at a time.
"""
import argparse, datetime as dt, glob, math, os, shutil, subprocess, sys, tempfile
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EGM = os.path.join(REPO, "input", "EGM2008_to100_TideFree")
ATM = os.path.join(REPO, "input", "ATM.DAT")
COF = os.path.join(REPO, "scratch_gmat", "EGM2008_72x72.cof")
MU = 398600.4415
EPOCH = dt.datetime(2026, 12, 30)
ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           MKL_NUM_THREADS="1")


def gmst_deg(jd):  # same Meeus/IAU-1982 form as KSROP gmst_deg
    t = (jd - 2451545.0) / 36525.0
    th = (280.46061837 + 360.98564736629 * (jd - 2451545.0)
          + 0.000387933 * t * t - t ** 3 / 38710000.0)
    return th % 360.0


def state_at_node(a, e, inc, raan):
    """Perigee at the ascending node (argument of perigee = true anomaly = 0)."""
    r = a * (1 - e)
    v = math.sqrt(MU * (1 + e) / r)
    i, O = math.radians(inc), math.radians(raan)
    return [r * math.cos(O), r * math.sin(O), 0.0,
            -v * math.sin(O) * math.cos(i), v * math.cos(O) * math.cos(i),
            v * math.sin(i)]


JD0 = 2461404.5  # 2026-12-30 00:00 UTC
CASES = {
    "leo": dict(state=state_at_node(7000.0, 0.001, 51.6, 30.0), nrev=15, dt_rep=10.0),
    "geo": dict(state=state_at_node(42164.17, 0.0, 0.1, gmst_deg(JD0) + 30.0),
                nrev=3, dt_rep=60.0),
}
VARIANTS = ("zonal", "full", "neg")   # (2,0) only; full degree 2; m>0 negated


def degree2_rows():
    rows = []
    with open(EGM) as f:
        for line in f:
            p = line.split()
            if int(p[0]) > 2:
                break
            if int(p[0]) == 2:
                rows.append(p)
    return rows


def write_ksrop_inputs(d, case, variant, rows):
    os.makedirs(os.path.join(d, "input"), exist_ok=True)
    os.makedirs(os.path.join(d, "output"), exist_ok=True)
    shutil.copy(ATM, os.path.join(d, "input", "ATM.DAT"))
    with open(os.path.join(d, "input", "EGM2008_to2190_TideFree"), "w") as f:
        for p in rows:
            n, m = int(p[0]), int(p[1])
            if variant == "zonal" and m > 0:
                continue
            c, s = float(p[2].replace("D", "E")), float(p[3].replace("D", "E"))
            if variant == "neg" and m > 0:
                c, s = -c, -s
            f.write(f"{n:5d}{m:5d} {c: .15E} {s: .15E} {p[4]} {p[5]}\n")
    with open(os.path.join(d, "input", "const_new.dat"), "w") as f:
        f.write("3.986004415D5 6378.1363D0 1.495978707d08 1.32712440018d11 "
                "4.902801076d3\n2 0 0\n4.56d-6\n")
    with open(os.path.join(d, "input", "input.dat"), "w") as f:
        f.write(f"{case['nrev']} 360 1d-15\n1 0 0\n"
                "50.0 0 7.2921150d-5 3.35281066d-3 1.0\n1.2 0.01 0 1\n")
    iso = EPOCH.strftime("%Y-%m-%dT%H:%M:%S.000")
    with open(os.path.join(d, "input", "input.opm"), "w") as f:
        f.write(f"CCSDS_OPM_VERS = 2.0\nCREATION_DATE  = {iso}\nORIGINATOR     = KSROP\n\n"
                "META_START\nOBJECT_NAME    = SATELLITE\nCENTER_NAME    = EARTH\n"
                "REF_FRAME      = EME2000\nTIME_SYSTEM    = UTC\nMETA_STOP\n\n"
                f"STATE_VECTOR\nEPOCH          = {iso}\n")
        for k, v in zip(["X", "Y", "Z"], case["state"][:3]):
            f.write(f"{k:<15}= {v:.12f} [km]\n")
        for k, v in zip(["X_DOT", "Y_DOT", "Z_DOT"], case["state"][3:]):
            f.write(f"{k:<15}= {v:.12f} [km/s]\n")


def write_gmat(path, rep, case, order, t_end):
    s = case["state"]
    nrep = int(math.ceil(t_end / case["dt_rep"])) + 1
    fields = " ".join(f"SC.EarthMJ2000Eq.{c}" for c in ("X", "Y", "Z", "VX", "VY", "VZ"))
    with open(path, "w") as f:
        f.write(f"""Create Spacecraft SC;
GMAT SC.DateFormat = UTCGregorian;
GMAT SC.Epoch = '{EPOCH.strftime("%d %b %Y %H:%M:%S.000")}';
GMAT SC.CoordinateSystem = EarthMJ2000Eq;
GMAT SC.DisplayStateType = Cartesian;
GMAT SC.X = {s[0]:.12f};
GMAT SC.Y = {s[1]:.12f};
GMAT SC.Z = {s[2]:.12f};
GMAT SC.VX = {s[3]:.12f};
GMAT SC.VY = {s[4]:.12f};
GMAT SC.VZ = {s[5]:.12f};
Create ForceModel FM;
GMAT FM.CentralBody = Earth;
GMAT FM.PrimaryBodies = {{Earth}};
GMAT FM.GravityField.Earth.Degree = 2;
GMAT FM.GravityField.Earth.Order = {order};
GMAT FM.GravityField.Earth.PotentialFile = '{COF}';
GMAT FM.Drag = None;
GMAT FM.SRP = Off;
GMAT FM.RelativisticCorrection = Off;
Create Propagator Prop;
GMAT Prop.FM = FM;
GMAT Prop.Type = RungeKutta89;
GMAT Prop.InitialStepSize = 10;
GMAT Prop.Accuracy = 1e-13;
GMAT Prop.MinStep = 0;
GMAT Prop.MaxStep = 60;
Create ReportFile Rep;
GMAT Rep.Filename = '{rep}';
GMAT Rep.Precision = 16;
GMAT Rep.WriteHeaders = false;
Create Variable k;
BeginMissionSequence;
Report Rep SC.UTCModJulian {fields};
For k = 1:{nrep};
   Propagate Prop(SC) {{SC.ElapsedSecs = {case['dt_rep']}}};
   Report Rep SC.UTCModJulian {fields};
EndFor;
""")


def read_oem(d):
    f = [x for x in os.listdir(os.path.join(d, "output")) if x.endswith(".oem")]
    assert len(f) == 1, f
    rows, on = [], False
    for line in open(os.path.join(d, "output", f[0])):
        if line.startswith("DATA_START"):
            on = True
        elif line.startswith("DATA_STOP"):
            break
        elif on and line.strip():
            p = line.split()
            t = dt.datetime.strptime(p[0], "%Y-%m-%dT%H:%M:%S.%f")
            rows.append([(t - EPOCH).total_seconds()] + [float(v) for v in p[1:7]])
    r = np.array(rows)
    return r[:, 0], r[:, 1:7]


def read_gmat(p):
    r = np.array([[float(v) for v in l.split()] for l in open(p) if l.strip()])
    return (r[:, 0] - r[0, 0]) * 86400.0, r[:, 1:7]


def herm(tg, sg, t):
    """Cubic Hermite position interpolation from position+velocity samples."""
    i = min(max(int(np.searchsorted(tg, t)) - 1, 0), len(tg) - 2)
    h = tg[i + 1] - tg[i]
    s = (t - tg[i]) / h
    p0, p1, v0, v1 = sg[i, :3], sg[i + 1, :3], sg[i, 3:], sg[i + 1, 3:]
    return ((2*s**3 - 3*s**2 + 1)*p0 + (s**3 - 2*s**2 + s)*h*v0
            + (-2*s**3 + 3*s**2)*p1 + (s**3 - s**2)*h*v1)


def run(cmd, cwd, log, before=None):
    if before:
        subprocess.run(before, shell=True, check=True)
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=ENV, timeout=1800)
    with open(log, "w") as f:
        f.write(r.stdout + "\n--- stderr ---\n" + r.stderr)
    return r.returncode


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--gmat", default=os.environ.get("GMAT_CONSOLE"))
    ap.add_argument("--exe")
    ap.add_argument("--before")
    ap.add_argument("--work", default=os.path.join(tempfile.gettempdir(),
                                                   "ksrop_c22_sign_test"))
    a = ap.parse_args()
    if not a.gmat:
        sys.exit("give --gmat or set GMAT_CONSOLE")
    exe = a.exe or max(glob.glob(os.path.join(REPO, "build", "*", "app", "driver_KS*")),
                       key=os.path.getmtime)
    rows = degree2_rows()
    print(f"driver_KS: {exe}\nwork dir:  {a.work}")
    ok_all = True
    for name, case in CASES.items():
        K = {}
        for v in VARIANTS:
            d = os.path.join(a.work, name, v)
            shutil.rmtree(d, ignore_errors=True)
            write_ksrop_inputs(d, case, v, rows)
            if run([exe], d, os.path.join(d, "stdout.txt"), a.before) != 0:
                sys.exit(f"KSROP {name}/{v} failed, see {d}")
            K[v] = read_oem(d)
        st = case["state"]
        sma = 1.0 / (2.0 / math.sqrt(sum(x * x for x in st[:3]))
                     - sum(x * x for x in st[3:]) / MU)
        t_end = case["nrev"] * 2 * math.pi * math.sqrt(sma ** 3 / MU) * 1.01 + 120
        G = {}
        for order in (0, 2):
            gd = os.path.join(a.work, name, "gmat")
            os.makedirs(gd, exist_ok=True)
            scr, rep = os.path.join(gd, f"o{order}.script"), os.path.join(gd, f"o{order}.txt")
            if os.path.exists(rep):
                os.remove(rep)
            write_gmat(scr, rep, case, order, t_end)
            run([a.gmat, "-r", scr], os.path.dirname(a.gmat), scr + ".log", a.before)
            if not os.path.exists(rep):
                sys.exit(f"GMAT {name}/o{order} wrote no report, see {scr}.log")
            G[order] = read_gmat(rep)
        t0, s0 = K["zonal"]
        print(f"\n{name.upper()}: |KSROP - GMAT| J2-only baseline at end = "
              f"{np.linalg.norm(s0[-1, :3] - herm(*G[0], t0[-1])) * 1e3:.1f} m")
        for v in ("full", "neg"):
            tv, sv = K[v]
            SK = np.array([sv[i, :3] - herm(t0, s0, tv[i]) for i in range(1, len(tv))])
            SG = np.array([herm(*G[2], tv[i]) - herm(*G[0], tv[i]) for i in range(1, len(tv))])
            nG, nK = np.linalg.norm(SG, axis=1), np.linalg.norm(SK, axis=1)
            mask = nG > 0.05 * nG.max()
            cos = np.sum(SK * SG, axis=1)[mask] / (nK * nG)[mask]
            rel = np.linalg.norm(SK - SG, axis=1).max() / nG.max()
            ok = np.median(cos) > 0.999 and rel < 0.1
            expect = ok if v == "full" else not ok
            ok_all &= expect
            label = "shipped code" if v == "full" else "m>0 negated "
            print(f"  {label}: cos(S_K,S_G) median {np.median(cos):+.5f} min {cos.min():+.5f}; "
                  f"max|S_K-S_G|/max|S_G| = {rel:.4f}; end |S_G| = {nG[-1]*1e3:.1f} m -> "
                  f"{'matches' if ok else 'does not match'} GMAT "
                  f"({'as expected' if expect else 'UNEXPECTED'})")
    print("\nPASS" if ok_all else "\nFAIL")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
