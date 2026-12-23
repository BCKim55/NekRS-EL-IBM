"""Plot element edges of a 3D .re2 in the z = 0 plane; edges on the curved shells are drawn as arcs.

    plot_re2_slice.py mesh.re2 out.png [title]
"""
import sys, struct, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
EDGES = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
def read_re2(fn):
    b = open(fn, 'rb').read(); nel = int(b[5:14]); o = 84
    xyz = np.zeros((nel, 8, 3))
    for e in range(nel):
        xyz[e] = np.frombuffer(b[o + 8:o + 200], '<f8').reshape(3, 8).T; o += 200
    nc = int(struct.unpack('<d', b[o:o + 8])[0]); o += 8
    radii = set()
    for _ in range(nc):
        v = struct.unpack('<7d', b[o:o + 56])
        if b[o + 56:o + 57] == b's': radii.add(round(v[5], 9))
        o += 64
    return xyz, radii
def segments(xyz, radii, tol=1e-9):
    segs = []
    for v in xyz:
        for a, c in EDGES:
            p, q = v[a], v[c]
            if abs(p[2]) > tol or abs(q[2]) > tol: continue
            rp, rq = np.hypot(p[0], p[1]), np.hypot(q[0], q[1])
            if abs(rp - rq) < tol and round(rp, 9) in radii and min(p[0], q[0]) < tol:
                t0, t1 = np.arctan2(p[1], p[0]), np.arctan2(q[1], q[0])
                if abs(t1 - t0) > np.pi: t1 += 2 * np.pi * np.sign(t0 - t1)
                t = np.linspace(t0, t1, 12); segs.append(np.c_[rp * np.cos(t), rp * np.sin(t)])
            else:
                segs.append(np.array([p[:2], q[:2]]))
    return segs
if __name__ == '__main__':
    xyz, radii = read_re2(sys.argv[1]); segs = segments(xyz, radii)
    hemi = 'hemi' in sys.argv[1]
    fig, axs = plt.subplots(1, 2, figsize=(15, 5.2), gridspec_kw=dict(width_ratios=[1.75, 1]))
    for ax, (xl, yl) in zip(axs, [((-10.3, 25.3), (-10.3, 10.3)), ((-2.2, 2.2), (-2.2, 2.2))]):
        for s in segs: ax.plot(s[:, 0], s[:, 1], color='#257de0', lw=0.5)
        ax.add_patch(matplotlib.patches.Wedge((0, 0), 0.5, 90, 270, color='#3b3b3b', zorder=3) if hemi
                     else plt.Circle((0, 0), 0.5, color='#3b3b3b', zorder=3))
        ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect('equal'); ax.set_xlabel('x / d'); ax.set_ylabel('y / d')
    axs[0].set_title(f'{sys.argv[3] if len(sys.argv) > 3 else sys.argv[1]}: z = 0 slice, {len(xyz)} elements (flow +x)')
    axs[1].set_title('near the body')
    fig.tight_layout(); fig.savefig(sys.argv[2], dpi=140)
