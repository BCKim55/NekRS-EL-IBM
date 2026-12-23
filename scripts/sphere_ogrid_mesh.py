"""Body-fitted hex mesh (.re2) of a sphere or hemisphere in a box for nekRS.

Body diameter d = 1 at the origin, uniform inflow along +x.
  --shape sphere : cubed-sphere O-grid around the whole sphere
  --shape hemi   : dome on x <= 0 (facing the flow), flat disk at x = 0 facing downstream;
                   the dome uses the sphere O-grid on the x < 0 half, the wake side an
                   O-grid around a box B = [0, xb] x [-b, b]^2 resting on the disk
Layers: n_shell concentric spherical shells (geometric growth from dr1, exact spheres,
Nek curve 's'), then n_trans layers blending into the cube [-H, H]^3, then a
tensor-product box. Edges of wake-side elements that lie on the circles r_k in the
plane x = 0 get Nek midpoint curves 'm' so they match the dome's arcs.
Boundary IDs: 1 inlet (x min), 2 outlet (x max), 3 sides y, 4 sides z, 5 body.
"""
import argparse, struct
import numpy as np

# prenek vertex order: bottom face (t = 0) counter-clockwise, then top face
CORNERS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
# prenek faces as (axis, side): 1 s-, 2 r+, 3 s+, 4 r-, 5 t-, 6 t+
FACES = {1: (1, 0), 2: (0, 1), 3: (1, 1), 4: (0, 0), 5: (2, 0), 6: (2, 1)}
FACE_VERTS = {f: [m for m, c in enumerate(CORNERS) if c[ax] == s] for f, (ax, s) in FACES.items()}
EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
MIRROR = [1, 0, 3, 2, 5, 4, 7, 6]  # flips r: fixes a left-handed element
# tangential axes (a, b) per cube face so that a x b = outward normal
CUBE_FACES = [(0, +1, 1, 2), (0, -1, 2, 1), (1, +1, 2, 0), (1, -1, 0, 2), (2, +1, 0, 1), (2, -1, 1, 0)]
R = 0.5
TOL = 1e-9


def stretch(x0, x1, h0, n):
    """n intervals from x0 to x1, the first (at x0) of length h0, geometric."""
    L = abs(x1 - x0)
    if abs(n * h0 - L) < 1e-12:
        r = 1.0
    else:
        lo, hi = (1.0 + 1e-12, 10.0) if n * h0 < L else (1e-6, 1.0 - 1e-12)
        for _ in range(200):
            r = 0.5 * (lo + hi)
            lo, hi = (r, hi) if h0 * (r**n - 1) / (r - 1) < L else (lo, r)
    h = h0 * r ** np.arange(n)
    return x0 + np.sign(x1 - x0) * np.r_[0.0, np.cumsum(h * L / h.sum())]


def jac(v):
    """corner Jacobian determinant at vertex 0 of the trilinear map."""
    return np.linalg.det(np.array([v[1] - v[0], v[3] - v[0], v[4] - v[0]]).T)


def hexa(pts):
    """8 points in CORNERS order -> right-handed element."""
    v = np.asarray(pts, float)
    return v[MIRROR] if jac(v) < 0 else v


def shell_layers(a, U, P):
    """points along the rays U (unit) toward the cube points P: shells, then blend."""
    radii = R + a.dr1 * np.r_[0.0, np.cumsum(a.growth ** np.arange(a.n_shell))]
    lam = np.linspace(0, 1, a.n_trans + 1)[1:]
    return [U * r for r in radii] + [(1 - l) * U * radii[-1] + l * P for l in lam], radii


def ogrid(a, cube, keep):
    """cubed-sphere O-grid elements between the sphere and the cube; keep(P) filters cells."""
    els = []
    for ax, sgn, ia, ib in CUBE_FACES:
        for i in range(a.n):
            for j in range(a.n):
                P = np.zeros((2, 2, 3))
                for di in (0, 1):
                    for dj in (0, 1):
                        P[di, dj, ax] = sgn * a.H
                        P[di, dj, ia] = cube[i + di]
                        P[di, dj, ib] = cube[j + dj]
                if not keep(P):
                    continue
                L, _ = shell_layers(a, P / np.linalg.norm(P, axis=2, keepdims=True), P)
                for k in range(len(L) - 1):
                    els.append(hexa([L[k + dk][di, dj] for di, dj, dk in CORNERS]))
    return els


def wake_side(a, cube):
    """hemisphere wake side: box B on the disk plus an O-grid from B to the half cube x in [0, H]."""
    _, radii = shell_layers(a, np.zeros(3), np.zeros(3))
    nb, nx = a.n, a.n // 2
    sq = cube / a.H  # unit-square parameter, shared with the dome's x = 0 edge points
    # layer m in the plane x = 0: q = A_m p + C_m p |p|_inf / |p|_2 (square <-> circle blend)
    A, C = [], []
    for j in range(a.n_disk + 1):  # square b -> rim circle R
        l = j / a.n_disk; A.append((1 - l) * a.b); C.append(l * R)
    for r in radii[1:]:
        A.append(0.0); C.append(r)
    for j in range(1, a.n_trans + 1):  # last shell -> square H
        l = j / a.n_trans; A.append(l * a.H); C.append((1 - l) * radii[-1])
    M = len(A) - 1
    xin = stretch(0.0, a.xb, a.dx1, nx)
    xout = cube[nx:]  # uniform 0..H, matches the box
    def yz(m, p):
        p = np.asarray(p, float)
        n2 = np.linalg.norm(p)
        return A[m] * p + (C[m] * p * np.abs(p).max() / n2 if n2 > 0 else 0)
    def xl(m, i):
        mu = m / M
        return (1 - mu) * xin[i] + mu * xout[i]
    def pt(x, q):
        return np.array([x, q[0], q[1]])
    els = []
    # B itself: x layers xin, y-z grid b * sq
    for i in range(nx):
        for j in range(nb):
            for k in range(nb):
                els.append(hexa([pt(xin[i + di], a.b * np.array([sq[j + dj], sq[k + dk]])) for di, dj, dk in CORNERS]))
    # cap over B (+x face): layer m at x = xl(m, nx)
    for m in range(M):
        for j in range(nb):
            for k in range(nb):
                els.append(hexa([pt(xl(m + dm, nx), yz(m + dm, (sq[j + dj], sq[k + dk]))) for dj, dk, dm in CORNERS]))
    # four sides: boundary points of the unit square, x layers xl(m, i)
    sides = [lambda t: (1.0, t), lambda t: (-1.0, t), lambda t: (t, 1.0), lambda t: (t, -1.0)]
    for side in sides:
        for i in range(nx):
            for j in range(nb):
                for m in range(M):
                    els.append(hexa([pt(xl(m + dm, i + di), yz(m + dm, side(sq[j + dj]))) for di, dj, dm in CORNERS]))
    return els


def box(a, cube):
    """tensor-product elements outside the cube [-H, H]^3."""
    h = 2 * a.H / a.n
    gx = np.r_[stretch(-a.H, a.xin, h, a.n_up)[::-1], cube[1:-1], stretch(a.H, a.xout, h, a.n_down)]
    gy = np.r_[stretch(-a.H, -a.side, h, a.n_side)[::-1], cube[1:-1], stretch(a.H, a.side, h, a.n_side)]
    els = []
    for i in range(len(gx) - 1):
        for j in range(len(gy) - 1):
            for k in range(len(gy) - 1):
                if all(-a.H - TOL < g < a.H + TOL for g in (gx[i], gx[i + 1], gy[j], gy[j + 1], gy[k], gy[k + 1])):
                    continue
                els.append(hexa([(gx[i + di], gy[j + dj], gy[k + dk]) for di, dj, dk in CORNERS]))
    return els, gx, gy


def tag(a, els, radii, gx, gy):
    """boundary conditions and curves found from the geometry of each element."""
    bcs, curves = [], []
    shells = set(np.round(radii, 9))
    for e, v in enumerate(els, 1):
        dome = (v[:, 0] <= TOL).all()
        for f, vs in FACE_VERTS.items():
            F = v[vs]; rr = np.linalg.norm(F, axis=1)
            on = lambda c, val: np.allclose(F[:, c], val, atol=TOL)
            if on(0, gx[0]): bcs.append((e, f, 1, 'v  '))
            elif on(0, gx[-1]): bcs.append((e, f, 2, 'O  '))
            elif on(1, gy[0]) or on(1, gy[-1]): bcs.append((e, f, 3, 'SYM'))
            elif on(2, gy[0]) or on(2, gy[-1]): bcs.append((e, f, 4, 'SYM'))
            elif np.allclose(rr, R, atol=TOL) and (a.shape == 'sphere' or dome):
                bcs.append((e, f, 5, 'W  '))
            elif a.shape == 'hemi' and not dome and on(0, 0.0) and (rr <= R + TOL).all():
                bcs.append((e, f, 5, 'W  '))  # flat disk
            if (a.shape == 'sphere' or dome) and np.ptp(rr) < TOL and round(rr[0], 9) in shells:
                curves.append((e, f, 0.0, 0.0, 0.0, rr[0], 0.0, 's'))
        if a.shape == 'hemi' and not dome:
            for ie, (p, q) in enumerate(EDGES, 1):
                rp, rq = np.linalg.norm(v[p]), np.linalg.norm(v[q])
                if abs(v[p, 0]) < TOL and abs(v[q, 0]) < TOL and abs(rp - rq) < TOL and round(rp, 9) in shells:
                    mid = (v[p] + v[q]) / 2
                    mid *= rp / np.linalg.norm(mid)
                    curves.append((e, ie, *mid, 0.0, 0.0, 'm'))
    return bcs, curves


def build(a):
    cube = np.linspace(-a.H, a.H, a.n + 1)  # shared by O-grid and box: identical vertices
    _, radii = shell_layers(a, np.zeros(3), np.zeros(3))
    assert radii[-1] < a.H, "shells reach the cube"
    if a.shape == 'sphere':
        els = ogrid(a, cube, lambda P: True)
    else:
        assert a.n % 2 == 0 and a.b * np.sqrt(2) < R
        els = ogrid(a, cube, lambda P: (P[..., 0] <= TOL).all()) + wake_side(a, cube)
    outer, gx, gy = box(a, cube)
    els = np.array(els + outer)
    bcs, curves = tag(a, els, radii, gx, gy)
    return els, curves, bcs, radii, gx, gy


def write_re2(fn, els, curves, bcs):
    nel = len(els)
    with open(fn, 'wb') as f:
        f.write(('#v002%9d%3d%9d this is the hdr' % (nel, 3, nel)).ljust(80).encode())
        f.write(struct.pack('<f', 6.54321))
        for v in els:
            f.write(struct.pack('<d', 0.0))
            f.write(np.asarray(v, '<f8').T.tobytes())  # x(8), y(8), z(8)
        f.write(struct.pack('<d', len(curves)))
        for e, slot, *par, ctype in curves:
            f.write(struct.pack('<7d', e, slot, *par) + ctype.encode().ljust(8))
        f.write(struct.pack('<d', len(bcs)))
        for e, fc, bid, cbc in bcs:
            f.write(struct.pack('<7d', e, fc, 0, 0, 0, 0, bid) + cbc.encode().ljust(8))


def check(els, bcs):
    """all 8 corner Jacobians > 0; every face is either shared by two elements or a boundary."""
    jmin = np.inf
    for v in els:
        for m, c in enumerate(CORNERS):
            nb = [CORNERS.index(tuple(c[:d] + (1 - c[d],) + c[d + 1:])) for d in range(3)]
            J = np.array([(v[nb[d]] - v[m]) * (1 - 2 * c[d]) for d in range(3)]).T
            jmin = min(jmin, np.linalg.det(J))
    faces = {}
    for e, v in enumerate(els, 1):
        for f, vs in FACE_VERTS.items():
            key = tuple(sorted(tuple(np.round(v[m], 8)) for m in vs))
            faces.setdefault(key, []).append((e, f))
    assert all(len(ef) <= 2 for ef in faces.values()), "face shared by > 2 elements"
    single = {ef[0] for ef in faces.values() if len(ef) == 1}
    bset = {(e, f) for e, f, *_ in bcs}
    assert single == bset, f"{len(single - bset)} open faces without BC, {len(bset - single)} BCs on interior faces"
    return jmin


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-o', default=None, help='output .re2 (default <shape>.re2)')
    p.add_argument('--shape', choices=['sphere', 'hemi'], default='sphere')
    p.add_argument('--n', type=int, default=6, help='elements per cube-face edge (even for hemi)')
    p.add_argument('--H', type=float, default=1.5, help='cube half size')
    p.add_argument('--dr1', type=float, default=0.04, help='first shell thickness')
    p.add_argument('--growth', type=float, default=1.4)
    p.add_argument('--n_shell', type=int, default=4)
    p.add_argument('--n_trans', type=int, default=2)
    p.add_argument('--b', type=float, default=0.25, help='hemi: half size of the box B on the disk')
    p.add_argument('--n_disk', type=int, default=3, help='hemi: layers from B to the rim on the disk')
    p.add_argument('--xb', type=float, default=0.6, help='hemi: length of B behind the disk')
    p.add_argument('--dx1', type=float, default=0.04, help='hemi: first layer thickness on the disk')
    p.add_argument('--xin', type=float, default=-10.0)
    p.add_argument('--xout', type=float, default=25.0)
    p.add_argument('--side', type=float, default=10.0, help='half width in y and z')
    p.add_argument('--n_up', type=int, default=6)
    p.add_argument('--n_down', type=int, default=16)
    p.add_argument('--n_side', type=int, default=6)
    a = p.parse_args()
    a.o = a.o or f'{a.shape}.re2'
    els, curves, bcs, radii, gx, gy = build(a)
    write_re2(a.o, els, curves, bcs)
    jmin = check(els, bcs)
    ids = {}
    for _, _, bid, _ in bcs:
        ids[bid] = ids.get(bid, 0) + 1
    nc = {t: sum(c[-1] == t for c in curves) for t in ('s', 'm')}
    print(f'{a.o}: {len(els)} elements, curves {nc}, boundary faces by id {dict(sorted(ids.items()))}')
    print(f'shell radii {np.round(radii, 4).tolist()}, min corner Jacobian {jmin:.3e}')
