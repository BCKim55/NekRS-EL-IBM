"""Body-fitted hex mesh (.re2) of a sphere in a box for nekRS: cubed-sphere O-grid + box.

Sphere of diameter d = 1 at the origin, uniform inflow along +x.
  shells : n_shell concentric spherical layers, geometric growth from dr1,
           both faces exact spheres (curve 's')
  trans  : n_trans layers blending the last shell into the cube [-H, H]^3
  box    : tensor-product elements around the cube, geometric stretching
Boundary IDs: 1 inlet (x min), 2 outlet (x max), 3 sides y, 4 sides z, 5 sphere.
"""
import argparse, struct
import numpy as np

# prenek vertex order: bottom face (t = 0) counter-clockwise, then top face
CORNERS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
# prenek faces as (axis, side): 1 s-, 2 r+, 3 s+, 4 r-, 5 t-, 6 t+
FACES = {1: (1, 0), 2: (0, 1), 3: (1, 1), 4: (0, 0), 5: (2, 0), 6: (2, 1)}
# tangential axes (a, b) per cube face so that a x b = outward normal
CUBE_FACES = [(0, +1, 1, 2), (0, -1, 2, 1), (1, +1, 2, 0), (1, -1, 0, 2), (2, +1, 0, 1), (2, -1, 1, 0)]


def stretch(x0, x1, h0, n, at_start):
    """n intervals on [x0, x1], first interval h0 at x0 (at_start) or at x1."""
    L = abs(x1 - x0)
    if abs(n * h0 - L) < 1e-12:
        r = 1.0
    else:
        lo, hi = (1.0 + 1e-12, 10.0) if n * h0 < L else (1e-6, 1.0 - 1e-12)
        for _ in range(200):
            r = 0.5 * (lo + hi)
            s = h0 * (r**n - 1) / (r - 1)
            lo, hi = (r, hi) if s < L else (lo, r)
    h = h0 * r ** np.arange(n)
    h *= L / h.sum()
    e = np.r_[0.0, np.cumsum(h)]
    return x0 + (e if at_start else L - e[::-1]) * np.sign(x1 - x0)


def build(a):
    R, H, n = 0.5, a.H, a.n
    cube = np.linspace(-H, H, n + 1)  # shared by O-grid and box: identical vertices
    radii = R + a.dr1 * np.r_[0.0, np.cumsum(a.growth ** np.arange(a.n_shell))]
    assert radii[-1] < H, "shells reach the cube"
    lam = np.linspace(0, 1, a.n_trans + 1)
    xyz, curves, bcs = [], [], []  # curves: (e, face, xc, yc, zc, R); bcs: (e, face, id, cbc)

    for ax, sgn, ia, ib in CUBE_FACES:
        for i in range(n):
            for j in range(n):
                P = np.zeros((2, 2, 3))  # cube points for the 4 corner rays
                for di in (0, 1):
                    for dj in (0, 1):
                        P[di, dj, ax] = sgn * H
                        P[di, dj, ia] = cube[i + di]
                        P[di, dj, ib] = cube[j + dj]
                U = P / np.linalg.norm(P, axis=2, keepdims=True)
                layers = [U * r for r in radii] + [(1 - l) * U * radii[-1] + l * P for l in lam[1:]]
                for k in range(len(layers) - 1):
                    v = [layers[k + dk][di, dj] for di, dj, dk in CORNERS]
                    xyz.append(v)
                    e = len(xyz)
                    if k == 0:
                        bcs.append((e, 5, 5, 'W  '))
                    if k < a.n_shell:  # inner and outer faces on spheres
                        curves += [(e, 5, 0, 0, 0, radii[k]), (e, 6, 0, 0, 0, radii[k + 1])]
                    elif k == a.n_shell:
                        curves.append((e, 5, 0, 0, 0, radii[k]))

    gx = np.r_[stretch(-H, a.xin, 2 * H / n, a.n_up, True)[::-1], cube[1:-1], stretch(H, a.xout, 2 * H / n, a.n_down, True)]
    gy = np.r_[stretch(-H, -a.side, 2 * H / n, a.n_side, True)[::-1], cube[1:-1], stretch(H, a.side, 2 * H / n, a.n_side, True)]
    i0 = a.n_up  # index of x = -H in gx
    j0 = a.n_side
    for i in range(len(gx) - 1):
        for j in range(len(gy) - 1):
            for k in range(len(gy) - 1):
                if i0 <= i < i0 + n and j0 <= j < j0 + n and j0 <= k < j0 + n:
                    continue  # inside the cube: O-grid
                xyz.append([(gx[i + di], gy[j + dj], gy[k + dk]) for di, dj, dk in CORNERS])
                e = len(xyz)
                if i == 0: bcs.append((e, 4, 1, 'v  '))
                if i == len(gx) - 2: bcs.append((e, 2, 2, 'O  '))
                if j == 0: bcs.append((e, 1, 3, 'SYM'))
                if j == len(gy) - 2: bcs.append((e, 3, 3, 'SYM'))
                if k == 0: bcs.append((e, 5, 4, 'SYM'))
                if k == len(gy) - 2: bcs.append((e, 6, 4, 'SYM'))
    return np.array(xyz), curves, bcs, radii, gx, gy


def write_re2(fn, xyz, curves, bcs):
    nel = len(xyz)
    with open(fn, 'wb') as f:
        f.write(('#v002%9d%3d%9d this is the hdr' % (nel, 3, nel)).ljust(80).encode())
        f.write(struct.pack('<f', 6.54321))
        for v in xyz:
            f.write(struct.pack('<d', 0.0))
            f.write(np.asarray(v, '<f8').T.tobytes())  # x(8), y(8), z(8)
        f.write(struct.pack('<d', len(curves)))
        for e, fc, xc, yc, zc, r in curves:
            f.write(struct.pack('<7d', e, fc, xc, yc, zc, r, 0.0) + b's'.ljust(8))
        f.write(struct.pack('<d', len(bcs)))
        for e, fc, bid, cbc in bcs:
            f.write(struct.pack('<7d', e, fc, 0, 0, 0, 0, bid) + cbc.encode().ljust(8))


def check(xyz, bcs):
    """corner Jacobians > 0, every interior face shared by exactly two elements."""
    nat = np.array(CORNERS)
    jmin = np.inf
    for v in xyz:
        for c in nat:
            J = np.zeros((3, 3))
            for d in range(3):
                for s in (0, 1):
                    cc = c.copy(); cc[d] = s
                    J[:, d] += (2 * s - 1) * v[CORNERS.index(tuple(cc))]
            jmin = min(jmin, np.linalg.det(J))
    faces = {}
    for e, v in enumerate(xyz, 1):
        for fc, (ax, side) in FACES.items():
            key = tuple(sorted(tuple(np.round(v[m], 9)) for m, c in enumerate(CORNERS) if c[ax] == side))
            faces.setdefault(key, []).append((e, fc))
    bset = {(e, fc) for e, fc, *_ in bcs}
    single = [ef[0] for ef in faces.values() if len(ef) == 1]
    assert all(len(ef) <= 2 for ef in faces.values()), "face shared by > 2 elements"
    assert set(single) == bset, "boundary faces != unmatched faces"
    return jmin, len(single)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-o', default='sphere.re2')
    p.add_argument('--n', type=int, default=6, help='elements per cube-face edge')
    p.add_argument('--H', type=float, default=1.5, help='cube half size')
    p.add_argument('--dr1', type=float, default=0.04, help='first shell thickness')
    p.add_argument('--growth', type=float, default=1.4)
    p.add_argument('--n_shell', type=int, default=4)
    p.add_argument('--n_trans', type=int, default=2)
    p.add_argument('--xin', type=float, default=-10.0)
    p.add_argument('--xout', type=float, default=25.0)
    p.add_argument('--side', type=float, default=10.0, help='half width in y and z')
    p.add_argument('--n_up', type=int, default=6)
    p.add_argument('--n_down', type=int, default=16)
    p.add_argument('--n_side', type=int, default=6)
    a = p.parse_args()
    xyz, curves, bcs, radii, gx, gy = build(a)
    write_re2(a.o, xyz, curves, bcs)
    jmin, nb = check(xyz, bcs)
    ids = {}
    for _, _, bid, _ in bcs:
        ids[bid] = ids.get(bid, 0) + 1
    print(f'{a.o}: {len(xyz)} elements, {len(curves)} sphere faces, boundary faces by id {dict(sorted(ids.items()))}')
    print(f'shell radii {np.round(radii, 4).tolist()}, min corner Jacobian {jmin:.3e}')
    print(f'x lines {np.round(gx, 3).tolist()}')
    print(f'y,z lines {np.round(gy, 3).tolist()}')
