"""z = 0 element edges of body_cd_bf meshes after the usrdat2 maps (tear.usr, snow.usr), JFM style.

    plot_mapped_mesh.py out.png SHAPE[:x0,x1,y0,y1] ...
SHAPE: sphere, hemi, tear<L>, snow<V> (as in cases/body_cd_bf/setup.sh); default window +-1.6 d.
Edges are sampled at 16 points and every point is mapped as the GLL points are in usrdat2.
"""
import sys, os, numpy as np, matplotlib as mpl
mpl.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__)); from plot_re2_slice import read_re2, segments
CASE = os.path.join(os.path.dirname(__file__), '..', 'cases', 'body_cd_bf')
mpl.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'STIXGeneral'], 'mathtext.fontset': 'stix',
    'font.size': 10, 'axes.linewidth': 0.6, 'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True,
    'ytick.right': True, 'xtick.minor.visible': True, 'ytick.minor.visible': True, 'savefig.dpi': 300,
    'savefig.bbox': 'tight', 'savefig.pad_inches': 0.03})
ROUT = 3.0
def radius(shape, ex):
    """Body radius R along directions with x-cosine ex (axisymmetric maps)."""
    if shape.startswith('tear'):
        L = float(shape[4:]); return np.where(ex > 0, 1 / np.sqrt(ex**2 / L**2 + (1 - ex**2) / 0.25), 0.5)
    if shape.startswith('snow'):
        rs = 0.5 * float(shape[4:])**(1 / 3); rc = 0.55 * rs; a = np.sqrt(0.25 - rc**2); b = np.sqrt(rs**2 - rc**2)
        return np.maximum(-a * ex + np.sqrt(a * a * ex**2 - a * a + 0.25), b * ex + np.sqrt(b * b * ex**2 - b * b + rs**2))
    return np.full_like(ex, 0.5)
def remap(shape, p):
    r = np.hypot(p[:, 0], p[:, 1]); m = (r < ROUT) & (r > 0); q = p.copy()
    s = np.clip((r[m] - 0.5) / (ROUT - 0.5), 0, None)
    rn = r[m] + (radius(shape, p[m, 0] / r[m]) - 0.5) * (1 - s)**2
    q[m] *= (rn / r[m])[:, None]; return q
def edges(shape):
    xyz, radii = read_re2(os.path.join(CASE, ('hemi' if shape == 'hemi' else 'sphere') + '.re2'))
    out = []
    for sg in segments(xyz, radii):
        if len(sg) == 2: sg = sg[0] + np.linspace(0, 1, 16)[:, None] * (sg[1] - sg[0])
        out.append(remap(shape, sg))
    return out, len(xyz)
def outline(shape):
    t = np.linspace(0, 2 * np.pi, 721); c = 0.5 * np.c_[np.cos(t), np.sin(t)]
    if shape == 'hemi': t = np.linspace(np.pi / 2, 3 * np.pi / 2, 361); c = np.r_[0.5 * np.c_[np.cos(t), np.sin(t)], [[0, 0.5]]]
    return remap(shape, c * (1 - 1e-12))
LABEL = {'sphere': 'sphere', 'hemi': 'hemisphere'}
def label(shape):
    if shape.startswith('tear'): return r'teardrop, $\ell = %.3gd$' % (float(shape[4:]) + 0.5)
    if shape.startswith('snow'): return r'sporangium + sap, $V_s = %.3g\,V_{sp}$' % float(shape[4:])
    return LABEL[shape]
def panel(ax, shape, win):
    es, nel = edges(shape)
    for e in es: ax.plot(e[:, 0], e[:, 1], color='0.25', lw=0.35)
    ax.fill(*outline(shape).T, color='0.55', ec='k', lw=0.6, zorder=3)
    ax.set_xlim(win[0], win[1]); ax.set_ylim(win[2], win[3]); ax.set_aspect('equal')
    ax.set_xlabel(r'$x/d$'); ax.set_ylabel(r'$y/d$'); return nel
if __name__ == '__main__':
    out, specs = sys.argv[1], sys.argv[2:]
    fig, axs = plt.subplots(1, len(specs), figsize=(3.2 * len(specs), 3.0), squeeze=False)
    for k, (ax, sp) in enumerate(zip(axs[0], specs)):
        shape, _, w = sp.partition(':'); win = [float(v) for v in w.split(',')] if w else [-1.6, 1.6, -1.6, 1.6]
        nel = panel(ax, shape, win)
        ax.set_title('(%s) %s, %d elements' % ('abcdefgh'[k], label(shape), nel), fontsize=9, loc='left')
    fig.tight_layout(); fig.savefig(out)
