
from engine import *

GEOMETRY = "results/geometry/X3_G04/geometry_elements"
ANGLE_COLS = [f"D{i:02d}" for i in range(32)]
RECORDS = (150, 156, 194)
SITE = {964: 29, 1016: 32}
def extension_directory():
    if os.environ.get("FIG_SITE_RESULTS"):
        return Path(os.environ["FIG_SITE_RESULTS"])
    for root in (study.parent, here.parent):
        folder = root / "extension" / "results"
        if (folder / "top_by_design.csv").is_file():
            return folder
    raise FileNotFoundError("Fig. S9 requires extension/results or FIG_SITE_RESULTS.")


EXT = extension_directory()


def extension(name):
    return pd.read_csv(EXT / (name + ".csv"), float_precision="round_trip")


def project(xyz, centre, scale, base_z):

    x, y, z = xyz
    az, el = np.deg2rad([26, 16])
    depth = x * np.cos(az) + y * np.sin(az)
    u = -x * np.sin(az) + y * np.cos(az)
    v = -(z - base_z) * np.cos(el) + depth * np.sin(el)
    return (centre[0] + scale * u, centre[1] + scale * v), depth


def geometry(f):
    g = csv(GEOMETRY)
    g = g[g.Group != "tube"].sort_values("Element")
    xyz = lambda h, k: h[[f"{t}{k}_m" for t in "xyz"]].to_numpy(float)

    members = []
    for parent, h in g.groupby("Parent"):
        p, q = xyz(h, 1), xyz(h, 2)
        assert np.allclose(p[1:], q[:-1])
        assert np.max(np.abs(np.cross(q - p, q[-1] - p[0]))) < 1e-8
        members.append((h.Panel.iloc[0], h.Group.iloc[0], p[0], q[-1]))
    top = max(m[0] for m in members)
    assert len(members) == 256 and sum(m[0] == top for m in members) == 32
    palette = {"lattice_leg": (ink, 1.28), "lattice_brace": (orange, .91),
               "lattice_crossbar": (green, 1.02)}
    f.panel(1, 0, 0, PW, 173)
    f.group("a_legend")
    f.leg(143, 8, [(name, c, None, None, None, w*1.5)
                   for name, (c,w) in zip(("Leg", "Brace", "Crossbar"), palette.values())],
          gap=13, sample=15)
    settings = [((36, 148), 1.50, 0), ((161, 78), 7.6, 76.78125)]
    for j, settings_j in enumerate(settings):
        f.group(("a_lattice", "a_upper_bay")[j])
        view = []
        for panel, kind, p, q in members:
            if j and panel != top:
                continue
            u, d1 = project(p, *settings_j)
            v, d2 = project(q, *settings_j)
            view.append(((d1+d2)/2, u, v, kind))
        for depth, u, v, kind in sorted(view):
            c, w = palette[kind]
            if depth < 0:
                c = blend(c, paper, .49)
                w *= .82
            f.path([u, v], c, w * (.67, 1.52)[j])
    f.group("a_bay_locator")
    f.rect(19, 24, 34, 25, None, slate, .75, [3, 2])
    f.line(53, 24, 98, 45, grey, .65, dot)
    f.line(53, 49, 98, 117, grey, .65, dot)
    f.text(36, 162, "X3–G04", LS)
    for e in SITE:
        f.group("a_element_" + str(e))
        h = g[g.Element == e]
        assert len(h) == 1 and h.Group.iloc[0] == "lattice_brace"
        p, q = xyz(h, 1)[0], xyz(h, 2)[0]
        assert np.isclose(q[2], 71.6625)
        u, v = [project(r, *settings[1])[0] for r in (p, q)]
        f.path([u, v], purple, 2.5)
        sx, sy = v
        dx = 19 if e == 964 else -12
        f.path([v, (sx + dx, 140)], slate, .8)
        f.circ(sx, sy, 3.3, paper, purple, 1.55)
        f.text(sx+dx, 147, f"{e}, end 2", LS)
    f.group("a_elevation")
    f.text(151, 162, "~z~ = 71.6625 m", LS)


def counts(f):
    counts = extension("top_by_design").set_index("Geometry")
    raw = extension("expanded")
    assert len(raw) == 342*12 and len(counts) == 12
    for design, group in raw.groupby("Geometry"):
        selected = group.nlargest(86, "D4")
        assert set(group.loc[group.top_D4, "id"]) == set(selected.id)
        n = (1 - selected.D4 / selected.Dexpanded > .05).sum()
        assert counts.at[design, "N"] == 86
        assert counts.at[design, "n_above_5pct"] == n
    assert sum(counts.n_above_5pct) == 591
    x = PW+GW
    f.panel(2, x, 0, PW, 173)
    f.group("b_legend")
    f.leg(x+139, 8, [("N", blue, "o", "point", paper, None, 2.55),
                     ("X3", orange, "^", "point", None, None, 2.55)], gap=17)
    f.group("b_axes")
    a = Ax(f, [x+38, 22, 207, 117], (.5, 6.5), (-4, 96))
    a.frame(range(1, 7), [0, 20, 40, 60, 80], "Design", "Shortfall > 5% (records)",
            xtl=[f"G{i:02d}" for i in range(1, 7)], yto=29, xto=23)
    for fam, shift, c, m, face in [("N", -.18, blue, "o", paper), ("X3", .18, orange, "^", None)]:
        f.group("b_counts_" + fam)
        for i in range(1, 7):
            n = int(counts.at[f"{fam}_G{i:02d}", "n_above_5pct"])
            a.stem(i+shift, n, 0, c, lw)
            a.dots(i+shift, n, c, m, 2.5, face, 1.05)
            a.label(i+shift, n, str(n), TS, c, dy=-8.7)


def angles(f, grids, e, panel):
    x, y = (panel-3)*(PW+GW), 177
    f.panel(panel, x, y, PW, 173)
    prefix = chr(96+panel)+"_"
    f.group(prefix+"legend")
    styles = [(blue, "o", None, paper), (orange, "s", dash, None), (green, "d", None, paper)]
    f.leg(x+140, y+8, [(f"Record {r}", c, m, d, fc, lw, 2.05)
                       for r,(c,m,d,fc) in zip(RECORDS,styles)], gap=10, sample=15, check=228)
    f.group(prefix+"axes")
    ymax, step = ((1.65, .4), (2.5, .5))[panel-3]
    a = Ax(f, [x+38, y+23, 207, 116], (-6,366), (0,ymax))
    a.frame([0,90,180,270,360], np.arange(0,ymax+.001,step),
            f"Angle ~θ~ at element {e}, end 2 (°)", "Damage ~D~ (×10^{−6})", yto=30, xto=23)
    paths = []
    for r, (c,m,d,fc), start in zip(RECORDS, styles, [0,2,0]):
        s = grids[r]
        row = s[(s.Element == e) & (s.End == 2)]
        assert len(row) == 1 and row.Node.iloc[0] == SITE[e]
        assert np.isclose(row.z_m.iloc[0], 71.6625)
        data = row[ANGLE_COLS].to_numpy(float).ravel()
        assert np.isfinite(data).all() and data.min() >= 0 and data.max()*1e6 < ymax
        print(e, r, "max D", data.max(), "angle", data.argmax()*11.25)

        t, v = np.arange(33)*11.25, np.r_[data, data[0]]*1e6
        f.group(prefix+"record_"+str(r))
        a.curve(t, v, c, lw, d)
        ii = np.arange(start, 33, 4)
        paths.append((r, t[ii], v[ii], c, m, fc))
    for r, t, v, c, m, fc in paths:
        f.group(prefix+"symbols_"+str(r))
        a.dots(t, v, c, m, 2.05, fc, .88)


def spatial_s09():
    f = Fig("S09", 350)
    f.note = ("Post hoc spatial sensitivity check. The upper lattice bay and its two highlighted "
              "brace ends are projected from the X3–G04 finite-element mesh. Counts refer to the "
              "86 records with highest D4 in each design. Each profile uses 32 fixed material "
              "points and all six load components. The value at 360° repeats the first value.")
    f.source = {"a": GEOMETRY+".csv",
                "b": "../extension/results/top_by_design.csv and expanded.csv",
                "cd": "../extension/results/grid_damage_{150,156,194}.csv"}
    geometry(f)
    counts(f)
    grids = {r: extension(f"grid_damage_{r}") for r in RECORDS}
    angles(f, grids, 964, 3)
    angles(f, grids, 1016, 4)
    f.save(scale=3)


if __name__ == "__main__":
    spatial_s09()

