"""Draw the figures for docs/KS_SPACE_EXPLAINED.md.

    python docs/figures/make_ks_figures.py

Writes a light and a dark version of each figure next to this script (GitHub
picks one per reader theme through <picture>), and prints the pace table used
in the explainer. Pure standard library; the drawings use the flat
(two-number) Levi-Civita version of KS:

    KS map   u(phi) = (sqrt(1+e) cos phi, sqrt(1-e) sin phi)    Earth at the centre
    real     x = u1^2 - u2^2 = e + cos 2phi,  y = 2 u1 u2 = sqrt(1-e^2) sin 2phi
    KS clock s ~ phi;  real time t ~ phi + (e/2) sin 2phi  (dt = r ds, r = |u|^2)

Orbit size is 1 (semi-major axis), e is how stretched the orbit is.
Colours: the first three slots of the shared dataviz reference palette
(blue, orange, aqua) and its text inks, light and dark steps.
"""
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
E = 0.7          # stretch used in the figures (close to a Molniya orbit)
TICKS = 24       # dots per lap

THEMES = {
    "light": dict(surface="#ffffff", edge="#e3e3e3", text="#191919", muted="#666666",
                  blue="#257de0", orange="#f47230", aqua="#00b894"),
    "dark": dict(surface="#191919", edge="#333333", text="#efefef", muted="#9c9c9c",
                 blue="#338ced", orange="#e76624", aqua="#00a888"),
}
FONT = "-apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"


def real_xy(p, e=E):
    return e + math.cos(2 * p), math.sqrt(1 - e * e) * math.sin(2 * p)


def ks_xy(p, e=E):
    return math.sqrt(1 + e) * math.cos(p), math.sqrt(1 - e) * math.sin(p)


def solve_ordinary(f, e=E):
    """phi in [0, pi] reached after fraction f of a lap of ordinary time."""
    target = math.pi * f
    p = target
    for _ in range(60):
        p -= (p + 0.5 * e * math.sin(2 * p) - target) / (1 + e * math.cos(2 * p))
        p = min(math.pi, max(0.0, p))
    return p


def pace_ratio(e, clock):
    """Fastest / slowest pace of the satellite on the real orbit."""
    v = []
    for i in range(2001):
        p = math.pi * i / 2000
        c2 = math.cos(2 * p)
        speed_per_phi = 2 * math.sqrt(max(0.0, 1 - e * e * c2 * c2))
        v.append(speed_per_phi / (1 + e * c2) if clock == "ordinary" else speed_per_phi)
    return max(v) / min(v)


def path(points):
    return "M" + " L".join(f"{x:.1f} {y:.1f}" for x, y in points) + " Z"


def text(x, y, s, c, size=14, anchor="middle", weight=400):
    return (f'<text x="{x:.1f}" y="{y:.1f}" fill="{c}" font-size="{size}" '
            f'font-weight="{weight}" text-anchor="{anchor}">{s}</text>')


def cell(t, cx, cy, view, clock, caption):
    k = 125.0
    if view == "real":
        to = lambda xy: (cx + (xy[0] - E) * k, cy - xy[1] * k)
        curve = [to(real_xy(math.pi * i / 240)) for i in range(241)]
        earth = to((0.0, 0.0))
        phis = [solve_ordinary(i / TICKS) if clock == "ordinary" else math.pi * i / TICKS
                for i in range(TICKS)]
        dots = [to(real_xy(p)) for p in phis]
    else:
        to = lambda xy: (cx + xy[0] * k, cy - xy[1] * k)
        curve = [to(ks_xy(2 * math.pi * i / 240)) for i in range(241)]
        earth = to((0.0, 0.0))
        phis = [solve_ordinary(i / TICKS) if clock == "ordinary" else math.pi * i / TICKS
                for i in range(TICKS)]
        phis += [p + math.pi for p in phis]
        dots = [to(ks_xy(p)) for p in phis]
    out = [f'<path d="{path(curve)}" fill="none" stroke="{t["blue"]}" stroke-width="2"/>']
    out += [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{t["orange"]}" '
            f'stroke="{t["surface"]}" stroke-width="2"/>' for x, y in dots]
    out.append(f'<circle cx="{earth[0]:.1f}" cy="{earth[1]:.1f}" r="9" fill="{t["aqua"]}"/>')
    out.append(text(earth[0], earth[1] + 27, "Earth", t["muted"], 13))
    for j, line in enumerate(caption):
        out.append(text(cx, cy + 110 + 18 * j, line, t["text"], 14))
    return "\n".join(out)


def fig_views(t):
    W, H = 880, 700
    cols = {"real": 225, "ks": 655}
    rows = {"ordinary": 190, "ks": 525}
    caps = {
        ("real", "ordinary"): ["Bunched far from Earth, spread out close to it:",
                               f"the pace changes about {pace_ratio(E, 'ordinary'):.0f}-fold in one lap"],
        ("ks", "ordinary"): ["The same moments on the KS map,",
                             "where the Earth sits at the centre"],
        ("real", "ks"): ["Much more evenly spread:",
                         f"the pace changes only {pace_ratio(E, 'ks'):.1f}-fold"],
        ("ks", "ks"): ["A regular swing, like a weight on a spring;",
                       "one real lap is half of this loop"],
    }
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" '
           f'height="{H}" font-family="{FONT}" role="img" aria-label="One stretched orbit '
           f'drawn on the ordinary map and on the KS map, with dots at equal ticks of '
           f'ordinary seconds and of the KS clock">',
           f'<rect x="0.5" y="0.5" width="{W - 1}" height="{H - 1}" rx="10" '
           f'fill="{t["surface"]}" stroke="{t["edge"]}"/>',
           text(cols["real"], 34, "Ordinary map", t["text"], 17, weight=600),
           text(cols["ks"], 34, "KS map", t["text"], 17, weight=600),
           text(24, 70, "Dots at equal ticks of ordinary seconds", t["muted"], 14, "start", 600),
           f'<line x1="24" y1="370" x2="{W - 24}" y2="370" stroke="{t["edge"]}"/>',
           text(24, 402, "Dots at equal ticks of the KS clock", t["muted"], 14, "start", 600)]
    for (view, clock), cap in caps.items():
        out.append(cell(t, cols[view], rows[clock], view, clock, cap))
    out.append("</svg>")
    return "\n".join(out)


def fig_dial(t):
    W, H = 640, 250
    # p0 = pi/2: the KS points are the top and bottom of the loop, and both
    # land on the real orbit's closest point to the Earth
    e2, p0, k = 0.6, math.pi / 2, 62.0
    kc, rc, cy = (170, 112), (470, 112), 112

    def K(p):
        u, v = ks_xy(p, e2)
        return kc[0] + u * k, cy - v * k

    def R(p):
        x, y = real_xy(p, e2)
        return rc[0] + (x - e2) * k, cy - y * k

    a, b, r = K(p0), K(p0 + math.pi), R(p0)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" '
           f'height="{H}" font-family="{FONT}" role="img" aria-label="Two opposite points '
           f'on the KS map lead to the same position on the real orbit">',
           f'<rect x="0.5" y="0.5" width="{W - 1}" height="{H - 1}" rx="10" '
           f'fill="{t["surface"]}" stroke="{t["edge"]}"/>',
           f'<path d="{path([K(2 * math.pi * i / 160) for i in range(161)])}" fill="none" '
           f'stroke="{t["blue"]}" stroke-width="2"/>',
           f'<path d="{path([R(math.pi * i / 160) for i in range(161)])}" fill="none" '
           f'stroke="{t["blue"]}" stroke-width="2"/>',
           f'<path d="M{a[0]:.1f} {a[1]:.1f} Q {(a[0] + r[0]) / 2:.1f} 30 {r[0]:.1f} {r[1]:.1f}" '
           f'fill="none" stroke="{t["muted"]}" stroke-width="1.5" stroke-dasharray="4 5"/>',
           f'<path d="M{b[0]:.1f} {b[1]:.1f} Q {(b[0] + r[0]) / 2:.1f} 194 {r[0]:.1f} {r[1]:.1f}" '
           f'fill="none" stroke="{t["muted"]}" stroke-width="1.5" stroke-dasharray="4 5"/>']
    for x, y in (kc[0], cy), (rc[0] - e2 * k, cy):
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" fill="{t["aqua"]}"/>')
    for x, y in (a, b, r):
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" fill="{t["orange"]}" '
                   f'stroke="{t["surface"]}" stroke-width="2"/>')
    out += [text(kc[0], 232, "KS map: two opposite points", t["text"], 14),
            text(rc[0], 232, "Real orbit: one and the same position", t["text"], 14),
            "</svg>"]
    return "\n".join(out)


if __name__ == "__main__":
    for name, theme in THEMES.items():
        (HERE / f"ks_views_{name}.svg").write_text(fig_views(theme) + "\n", encoding="utf-8")
        (HERE / f"ks_spare_dial_{name}.svg").write_text(fig_dial(theme) + "\n", encoding="utf-8")
    print("stretch  ordinary seconds  KS clock")
    for e in (0.0, 0.3, 0.7, 0.9):
        print(f"{e:7.1f}  {pace_ratio(e, 'ordinary'):16.1f}  {pace_ratio(e, 'ks'):8.2f}")
