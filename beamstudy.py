"""
Four ways to spend the same 10 g of PLA on a beam: predict, print, test.

Every specimen fits the same 170 x 16 mm envelope and is 6 mm thick. Between
the supports each one uses exactly half of the 150 x 16 mm design region
(1200 mm^2); identical 10 x 4 mm end tabs sit beyond the supports. They are
loaded in three-point bending over a 150 mm span:

    A  solid bar, 8 mm deep
    B  Vierendeel: full depth with rectangular openings
    C  Warren truss
    D  topology-optimised (SIMP, density filter, optimality criteria)

Analysis is 2D plane stress with bilinear (Q4) elements on a square pixel
grid (0.125 mm for the predictions, 0.25 mm for the optimisation), the same
discretisation for every specimen.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
import shapely
from shapely.geometry import box, LineString, Polygon, MultiPolygon
from shapely.ops import unary_union

# ---------------------------------------------------------------- geometry
LENGTH, HEIGHT, THICK = 170.0, 16.0, 6.0          # mm envelope, out-of-plane thickness
SPAN = 150.0
X_SUP = ((LENGTH - SPAN) / 2, (LENGTH + SPAN) / 2)  # 10 and 160 mm
X_LOAD = LENGTH / 2
LOAD_PATCH, SUP_PATCH = 6.0, 2.0                    # contact widths, mm
VF = 0.5
TAB_H = 4.0                                         # identical solid end tabs beyond the supports
SPAN_AREA = VF * SPAN * HEIGHT                      # 1200 mm^2 of material between the supports

E_PLA, NU_PLA = 3000.0, 0.35                        # MPa; E is calibrated on specimen A
SIGMA_PLA = 45.0                                    # MPa, printed PLA in-plane tensile strength (typical)
RHO_PLA = 1.24e-3                                   # g/mm^3


def _bisect(f, lo, hi, target, iters=60):
    """Solve f(x) = target for monotonic f on [lo, hi]."""
    flo = f(lo) - target
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        fm = f(mid) - target
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


def tabs():
    return unary_union([box(0, 0, X_SUP[0], TAB_H), box(X_SUP[1], 0, LENGTH, TAB_H)])


def span_area(g) -> float:
    return g.intersection(box(X_SUP[0], 0, X_SUP[1], HEIGHT)).area


def design_solid() -> Polygon:
    h = SPAN_AREA / SPAN
    return unary_union([box(X_SUP[0], 0, X_SUP[1], h), tabs()])


def design_vierendeel() -> Polygon:
    """Full-depth beam with four rounded openings per half, chords 1.75 mm."""
    chord, lig, n, r = 1.75, 2.5, 4, 3.0
    post = 4.0                                 # solid post under the load

    def shape(w):
        g = box(X_SUP[0], 0, X_SUP[1], HEIGHT)
        holes = []
        for side in (-1, 1):
            for k in range(n):
                a = X_LOAD + post / 2 + lig + k * (w + lig)
                if side < 0:
                    a = LENGTH - a - w                       # mirror about mid-span
                hole = box(a + r, chord + r, a + w - r, HEIGHT - chord - r).buffer(r, quad_segs=16)
                holes.append(hole)
        return unary_union([g.difference(unary_union(holes)), tabs()])

    w = _bisect(lambda w: span_area(shape(w)), 6.0, 16.0, SPAN_AREA)
    return shape(w)


def design_truss() -> Polygon:
    """Warren truss, 7 bays over the span; diagonal width solved for equal area."""
    tc, bays = 2.5, 7
    bay = SPAN / bays
    xb = [X_SUP[0] + k * bay for k in range(bays + 1)]           # bottom nodes
    xt = [X_SUP[0] + (k + 0.5) * bay for k in range(bays)]       # top nodes (centre one under the load)
    yb, yt = tc / 2, HEIGHT - tc / 2

    def shape(tw):
        parts = [box(X_SUP[0], 0, X_SUP[1], tc), box(xt[0] - 4, HEIGHT - tc, xt[-1] + 4, HEIGHT), tabs()]
        for k in range(bays):
            parts.append(LineString([(xb[k], yb), (xt[k], yt)]).buffer(tw / 2, cap_style="flat", quad_segs=8))
            parts.append(LineString([(xt[k], yt), (xb[k + 1], yb)]).buffer(tw / 2, cap_style="flat", quad_segs=8))
        for x in X_SUP:                                           # end posts over the supports
            parts.append(box(x - tw / 2 - 1, 0, x + tw / 2 + 1, 6))
        span = box(X_SUP[0], 0, X_SUP[1], HEIGHT)
        return unary_union([unary_union(parts).intersection(span), tabs()])

    tw = _bisect(lambda tw: span_area(shape(tw)), 1.0, 6.0, SPAN_AREA)
    return shape(tw)


# --------------------------------------------------------------- Q4 FEM
def q4_ke(nu: float) -> np.ndarray:
    """Unit-E, unit-thickness plane-stress stiffness of a unit-square Q4 element.

    Nodes BL, BR, TR, TL (y up); dofs (u, v) per node; 2 x 2 Gauss integration.
    For square elements the matrix does not depend on the element size.
    """
    D = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]]) / (1 - nu**2)
    xi_n = np.array([-1, 1, 1, -1]); eta_n = np.array([-1, -1, 1, 1])
    ke = np.zeros((8, 8))
    g = 1 / np.sqrt(3)
    for xi in (-g, g):
        for eta in (-g, g):
            dndxi = xi_n * (1 + eta * eta_n) / 4
            dndeta = eta_n * (1 + xi * xi_n) / 4
            dndx, dndy = 2 * dndxi, 2 * dndeta          # unit square: x = (xi + 1) / 2
            B = np.zeros((3, 8))
            B[0, 0::2] = dndx; B[1, 1::2] = dndy
            B[2, 0::2] = dndy; B[2, 1::2] = dndx
            ke += B.T @ D @ B * 0.25                     # det J = 1/4
    return ke


class Grid:
    """nelx x nely square elements of size e; node (ix, iy) with iy = 0 on the TOP edge."""

    def __init__(self, nelx: int, nely: int, e: float):
        self.nelx, self.nely, self.e = nelx, nely, e
        self.ndof = 2 * (nelx + 1) * (nely + 1)
        elx, ely = np.meshgrid(np.arange(nelx), np.arange(nely), indexing="ij")
        n1 = ((nely + 1) * elx + ely).ravel()
        n2 = ((nely + 1) * (elx + 1) + ely).ravel()
        # dof order per element: BL, BR, TR, TL (x, y each); y positive upward
        self.edof = np.stack([2 * n1 + 2, 2 * n1 + 3, 2 * n2 + 2, 2 * n2 + 3,
                              2 * n2, 2 * n2 + 1, 2 * n1, 2 * n1 + 1], axis=1)
        self.iK = np.kron(self.edof, np.ones((8, 1), dtype=int)).ravel()
        self.jK = np.kron(self.edof, np.ones((1, 8), dtype=int)).ravel()

    def node(self, ix, iy):
        return (self.nely + 1) * ix + iy

    def x_nodes(self):
        return np.arange(self.nelx + 1) * self.e


def three_point_bcs(g: Grid, x_offset: float = 0.0, half: bool = False):
    """Fixed dofs and load vector (total force 1 N downward) for three-point bending.

    The element grid starts at x = x_offset in beam coordinates. With half=True the
    grid covers x >= X_LOAD only and the left edge is a symmetry plane.
    """
    xs = g.x_nodes() + x_offset
    fixed = []
    bottom = g.nely
    for xsup in X_SUP:                                         # rollers on a rounded nose: a single
        if xs[0] - 1e-9 <= xsup <= xs[-1] + 1e-9:              # node, so the beam end can rotate
            ix = int(np.argmin(np.abs(xs - xsup)))
            fixed.append(2 * g.node(ix, bottom) + 1)
    f = np.zeros(g.ndof)
    lx = np.where(np.abs(xs - X_LOAD) <= LOAD_PATCH / 2 + 1e-9)[0]
    wts = np.ones(len(lx)); wts[[0, -1]] = 0.5
    if half:
        wts[0] = 0.5                                           # node on the symmetry plane
        total = 0.5
        for iy in range(g.nely + 1):
            fixed.append(2 * g.node(0, iy))                    # symmetry: ux = 0
    else:
        total = 1.0
        mid = int(np.argmin(np.abs(xs - X_LOAD)))
        fixed.append(2 * g.node(mid, 0))                       # remove rigid x-translation
    wts = wts / wts.sum() * total
    for ix, w in zip(lx, wts):
        f[2 * g.node(ix, 0) + 1] -= w
    return np.unique(fixed), f


def solve(g: Grid, stiff: np.ndarray, fixed: np.ndarray, f: np.ndarray, nu: float = NU_PLA) -> np.ndarray:
    """Displacements for element stiffness scale factors "stiff" (E * t per element)."""
    ke = q4_ke(nu)
    sK = (ke.ravel()[None, :] * stiff[:, None]).ravel()
    K = sp.coo_matrix((sK, (g.iK, g.jK)), shape=(g.ndof, g.ndof)).tocsc()
    free = np.setdiff1d(np.arange(g.ndof), fixed)
    u = np.zeros(g.ndof)
    u[free] = spsolve(K[free][:, free], f[free])
    return u


def element_stress(g: Grid, u: np.ndarray, E: float, nu: float) -> np.ndarray:
    """Von Mises stress at each element centre, in MPa for nodal forces in N."""
    a = g.e
    dndx = np.array([-1, 1, 1, -1]) / (2 * a)
    dndy = np.array([-1, -1, 1, 1]) / (2 * a)
    ue = u[g.edof]
    ux, uy = ue[:, 0::2], ue[:, 1::2]
    exx = ux @ dndx
    eyy = uy @ dndy
    gxy = ux @ dndy + uy @ dndx
    c = E / (1 - nu**2)
    sx = c * (exx + nu * eyy)
    sy = c * (eyy + nu * exx)
    txy = c * (1 - nu) / 2 * gxy
    return np.sqrt(sx**2 - sx * sy + sy**2 + 3 * txy**2)


def rasterise(geom, e: float, height: float = HEIGHT, length: float = LENGTH) -> np.ndarray:
    """(nelx, nely) boolean mask, iy = 0 on the top row."""
    nelx, nely = int(round(length / e)), int(round(height / e))
    xc = (np.arange(nelx) + 0.5) * e
    yc = height - (np.arange(nely) + 0.5) * e
    X, Y = np.meshgrid(xc, yc, indexing="ij")
    return shapely.contains_xy(geom, X, Y)


@dataclass
class Analysis:
    name: str
    area_mm2: float
    mass_g: float
    span_area_mm2: float       # material between the supports (identical end tabs excluded)
    k_N_per_mm: float          # stiffness at the bottom edge, mid-span, for E = E_PLA
    defl_per_kg_mm: float      # mid-span deflection per kg hung from the stirrup
    defl_side_per_kg_mm: float # bottom-edge deflection 10 mm either side of mid-span (visible beside the stirrup)
    sigma_per_N: float         # peak von Mises stress per newton (away from contact pads), MPa/N
    fail_kg: float             # predicted load at which the peak stress reaches SIGMA_PLA
    nelem_solid: int


def analyse(name: str, geom, e: float = 0.25, E: float = E_PLA, nu: float = NU_PLA) -> tuple[Analysis, dict]:
    height = round(geom.bounds[3] / e) * e
    mask = rasterise(geom, e, height=height)
    g = Grid(mask.shape[0], mask.shape[1], e)
    stiff = np.where(mask.ravel(), E * THICK, E * THICK * 1e-9)
    fixed, f = three_point_bcs(g)
    u = solve(g, stiff, fixed, f, nu)
    mid = int(np.argmin(np.abs(g.x_nodes() - X_LOAD)))
    defl_bottom = -u[2 * g.node(mid, g.nely) + 1]               # mm per N
    side = [int(np.argmin(np.abs(g.x_nodes() - (X_LOAD + d)))) for d in (-10.0, 10.0)]
    defl_side = -np.mean([u[2 * g.node(i, g.nely) + 1] for i in side])
    s = element_stress(g, u, E, nu)                              # MPa for 1 N total load
    xc = (np.arange(g.nelx) + 0.5) * e
    ycl = (np.arange(g.nely) + 0.5) * e                          # depth from the top
    Xc, Yc = np.meshgrid(xc, ycl, indexing="ij")
    near_load = (np.abs(Xc - X_LOAD) < LOAD_PATCH / 2 + 2) & (Yc < 2.5)
    near_sup = np.zeros_like(near_load)
    for xs in X_SUP:
        near_sup |= (np.abs(Xc - xs) < SUP_PATCH / 2 + 2) & (Yc > height - 2.5)
    keep = mask & ~near_load & ~near_sup
    smax = float(s.reshape(mask.shape)[keep].max())
    kN = 1.0 / defl_bottom
    res = Analysis(name, float(geom.area), float(geom.area * THICK * RHO_PLA), float(span_area(geom)), kN,
                   9.81 / kN, 9.81 * defl_side, smax, SIGMA_PLA / smax / 9.81, int(mask.sum()))
    fields = dict(mask=mask, stress=s.reshape(mask.shape), u=u, grid=g)
    return res, fields


def timoshenko_3pb(h: float, E: float = E_PLA, nu: float = NU_PLA, t: float = THICK, L: float = SPAN) -> float:
    """Mid-span compliance (mm/N) of a rectangular beam: bending + shear."""
    I = t * h**3 / 12
    G = E / (2 * (1 + nu))
    return L**3 / (48 * E * I) + L / (4 * (5 / 6) * G * t * h)


# ------------------------------------------------------- topology optimisation
def topopt(e: float = 0.25, vf: float = VF, penal: float = 3.0, rmin: float = 1.5,
           iters: int = 200, tol: float = 0.003, verbose: bool = False) -> np.ndarray:
    """SIMP minimum compliance on the right half of the span (85-160 mm), mirrored.

    Returns densities (nelx, nely) for x in [10, 160] mm, iy = 0 on the top row.
    """
    nelx, nely = int(round((X_SUP[1] - X_LOAD) / e)), int(round(HEIGHT / e))
    g = Grid(nelx, nely, e)
    fixed, f = three_point_bcs(g, x_offset=X_LOAD, half=True)
    xc = X_LOAD + (np.arange(nelx) + 0.5) * e
    yd = (np.arange(nely) + 0.5) * e                              # depth from the top
    Xc, Yd = np.meshgrid(xc, yd, indexing="ij")
    solid = ((Xc - X_LOAD < LOAD_PATCH / 2 + 1.0) & (Yd < 1.5)) | \
            ((np.abs(Xc - X_SUP[1]) < SUP_PATCH / 2 + 2.0) & (Yd > HEIGHT - 1.5))
    solid = solid.ravel()

    # density filter (cone weights)
    r = rmin / e
    ri = int(np.ceil(r)) - 1
    rows, cols, vals = [], [], []
    for i in range(nelx):
        for j in range(nely):
            e1 = i * nely + j
            for k in range(max(i - ri, 0), min(i + ri + 1, nelx)):
                for l in range(max(j - ri, 0), min(j + ri + 1, nely)):
                    w = r - np.hypot(i - k, j - l)
                    if w > 0:
                        rows.append(e1); cols.append(k * nely + l); vals.append(w)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(nelx * nely, nelx * nely)).tocsr()
    Hs = np.asarray(H.sum(axis=1)).ravel()

    ke = q4_ke(NU_PLA)
    x = np.full(nelx * nely, vf)
    x[solid] = 1.0
    xphys = x.copy()
    Emin = 1e-9
    for it in range(iters):
        stiff = Emin + xphys**penal * (1 - Emin)
        u = solve(g, stiff, fixed, f)
        ue = u[g.edof]
        ce = np.einsum("ij,jk,ik->i", ue, ke, ue)
        c = float((stiff * ce).sum())
        dc = -penal * xphys ** (penal - 1) * (1 - Emin) * ce
        dv = np.ones_like(x)
        dc = np.asarray(H @ (dc / Hs))
        dv = np.asarray(H @ (dv / Hs))
        l1, l2, move = 0.0, 1e9, 0.2
        while (l2 - l1) / (l1 + l2) > 1e-4:
            lmid = 0.5 * (l1 + l2)
            xnew = np.clip(x * np.sqrt(np.maximum(-dc, 0) / dv / lmid), np.maximum(0, x - move), np.minimum(1, x + move))
            xnew[solid] = 1.0
            xp = np.asarray(H @ xnew) / Hs
            xp[solid] = 1.0
            if xp.mean() > vf:
                l1 = lmid
            else:
                l2 = lmid
        change = float(np.abs(xnew - x).max())
        x, xphys = xnew, xp
        if verbose and it % 10 == 0:
            print(f"it {it:3d}  compliance {c:.4e}  vol {xphys.mean():.3f}  change {change:.3f}", flush=True)
        if change < tol and it > 30:
            break
    half = xphys.reshape(nelx, nely)
    return np.concatenate([half[::-1], half], axis=0)            # full span, iy = 0 on top


def density_to_geometry(rho: np.ndarray, e: float, target_area: float = SPAN_AREA, x0: float = X_SUP[0]):
    """Smooth contour of the density field at the level that gives the target area."""
    from skimage import measure
    pad = np.pad(rho, 1, constant_values=0.0)

    def geom_at(level):
        polys = None
        for cnt in measure.find_contours(pad, level):
            # contour coords are (ix, iy) in padded element indices; element centres
            xy = [(x0 + (i - 0.5) * e, HEIGHT - (j - 0.5) * e) for i, j in cnt]
            if len(xy) < 4:
                continue
            p = Polygon(xy).buffer(0)
            polys = p if polys is None else polys.symmetric_difference(p)
        return polys.buffer(0).intersection(box(X_SUP[0], 0, X_SUP[1], HEIGHT))

    level = _bisect(lambda lv: -geom_at(lv).area, 0.2, 0.8, -target_area, iters=30)
    gm = geom_at(level).simplify(0.03, preserve_topology=True)
    if isinstance(gm, MultiPolygon):                               # drop specks
        gm = MultiPolygon([p for p in gm.geoms if p.area > 1.0])
    # tabs reach 0.5 mm into the span so they fuse with the solid pads over the supports
    lap = unary_union([box(0, 0, X_SUP[0] + 0.5, TAB_H), box(X_SUP[1] - 0.5, 0, LENGTH, TAB_H)])
    return unary_union([gm, lap]), level


# ----------------------------------------------------------------- STL export
def extrude_stl(geom, path: str, height: float = THICK) -> None:
    import trimesh
    polys = list(geom.geoms) if hasattr(geom, "geoms") else [geom]
    meshes = [trimesh.creation.extrude_polygon(p, height) for p in polys]
    m = trimesh.util.concatenate(meshes)
    m.export(path)


def fixtures(outdir: Path) -> None:
    """Two support noses and the load stirrup, as STLs."""
    import trimesh
    from shapely.geometry import Point
    # support: block with a slot for the beam; the slot floor is a cylinder (r = 3 mm) across the beam
    blk = trimesh.creation.box((24, 24, 18)); blk.apply_translation((0, 0, 9))
    slot = trimesh.creation.box((40, THICK + 0.6, 20)); slot.apply_translation((0, 0, 18 + 10 - 6))
    nose = trimesh.creation.cylinder(radius=3.0, height=THICK + 0.6, sections=64)
    nose.apply_transform(trimesh.transformations.rotation_matrix(np.pi / 2, (1, 0, 0)))
    nose.apply_translation((0, 0, 12 - 3 + 3))
    support = blk.difference(slot).union(nose)
    support.export(outdir / "support_nose.stl")
    # stirrup: ring around the beam (opening 7 x 18 mm), tab with a 6 mm hole, 6 mm thick
    outer = box(-7.5, -10, 7.5, 22)
    opening = box(-3.5, 0, 3.5, 18)
    tab_hole = Point(0, -5).buffer(3.0, quad_segs=32)
    prof = outer.difference(opening).difference(tab_hole)
    extrude_stl(prof, str(outdir / "load_stirrup.stl"), height=LOAD_PATCH)


# --------------------------------------------------------------------- driver
def build_all(outdir: str = "out", e: float = 0.25, e_analysis: float = 0.125, verbose: bool = True,
              rho: np.ndarray | None = None):
    out = Path(outdir); out.mkdir(exist_ok=True)
    if rho is None:
        rho = topopt(e=e, verbose=verbose)
    np.save(out / "topopt_density.npy", rho)
    gD, level = density_to_geometry(rho, e)
    designs = {"A_solid": design_solid(), "B_vierendeel": design_vierendeel(),
               "C_truss": design_truss(), "D_topology": gD}
    results = []
    for name, gm in designs.items():
        res, _ = analyse(name, gm, e=e_analysis)
        results.append(asdict(res))
        extrude_stl(gm, str(out / f"{name}.stl"))
        if verbose:
            print(f"{name:13s} area {res.area_mm2:7.1f}  k {res.k_N_per_mm:6.2f} N/mm  "
                  f"{res.defl_per_kg_mm:5.2f} mm/kg  fail ~{res.fail_kg:5.1f} kg", flush=True)
    fixtures(out)
    (out / "predictions.json").write_text(json.dumps(results, indent=1))
    from shapely import to_wkt
    (out / "geometry.json").write_text(json.dumps({k: to_wkt(g, rounding_precision=4) for k, g in designs.items()}))
    return designs, results


if __name__ == "__main__":
    build_all()
