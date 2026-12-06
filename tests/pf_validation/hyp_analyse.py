#!/usr/bin/env python3
"""Design 7.17 H: Pilobolus burst disc + tether vs the Video S3 sheet metrics.
Usage: hyp_analyse.py [dir] [figure]"""
import sys, glob
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = sys.argv[1] if len(sys.argv) > 1 else "build/pfval_out/h"
fig_out = sys.argv[2] if len(sys.argv) > 2 else "docs/img/sph_pilobolus_hyp.png"
RS = 0.3e-3
vid = np.genfromtxt("docs/data/pilobolus_video_sheet.csv", delimiter=",", names=True)

def load(f):
    hdr = open(f).readline().split()
    meta = dict(zip(hdr[1::2], hdr[2::2]))
    a = np.genfromtxt(f, delimiter=",", skip_header=2, invalid_raise=False)
    return meta, a[~np.isnan(a).any(axis=1)]

fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
tv = vid["t_s"] * 1e6
ax[0].plot(tv, vid["y_top_mm"], "ko", label="Video S3 (upper rim)")
ax[1].plot(tv, vid["x_spor_mm"] - vid["x_sheet_mm"], "ko", label="Video S3")
ax[2].plot(tv, vid["npix"] / np.nanmax(vid["npix"]), "ko", label="Video S3 sheet pixels / max")
print("criteria: r_max 1.2-1.8 mm at 100-300 us, retraction <20% before 450 us; lag(440) 0.4-1.2 mm; break 340-640 us")
print(f"{'run':>14} {'rmax mm':>8} {'t_rmax':>7} {'retr450':>8} {'lag440':>7} {'vlag':>6} {'t_break':>8}  r lag brk")
for f in sorted(glob.glob(f"{d}/disc_*.csv")):
    if "_t" in f.split("disc_")[1]: continue
    m, a = load(f)
    if len(a) < 5: continue
    t, r99, xc, vxc, big = a[:, 0] * 1e6, a[:, 3] * 1e3, a[:, 4] * 1e3, a[:, 5], a[:, 6]
    lag = RS * 1e3 - xc
    k = np.argmax(r99); rmax = r99[k]
    t95 = t[np.argmax(r99 >= 0.95 * rmax)]
    i450 = np.searchsorted(t, 450); retr = (rmax - r99[min(i450, len(t) - 1)]) / rmax if t[-1] >= 450 else np.nan
    lag440 = np.interp(440, t, lag) if t[-1] >= 440 else np.nan
    br = t[np.argmax(big < 0.5)] if (big < 0.5).any() else np.nan
    c1 = 1.2 <= rmax <= 1.8 and 100 <= t95 <= 300 and (retr < 0.2)
    c2 = 0.4 <= lag440 <= 1.2
    c3 = 340 <= br <= 640
    name = f.split("disc_")[1][:-4]
    print(f"{name:>14} {rmax:8.2f} {t95:7.0f} {retr:8.2f} {lag440:7.2f} {-vxc[-1]:6.2f} {br:8.0f}  {'Y' if c1 else 'n'} {'Y' if c2 else 'n'} {'Y' if c3 else 'n'}  (t_end {t[-1]:.0f})")
    ax[0].plot(t, r99, label=name); ax[1].plot(t, lag, label=name); ax[2].plot(t, big, label=name)
ax[0].set(xlabel="t (µs)", ylabel="rim radius (mm), r99", title="radius", xlim=(0, 600))
ax[1].set(xlabel="t (µs)", ylabel="lag behind sporangium centre (mm)", title="lag", xlim=(0, 600))
ax[2].set(xlabel="t (µs)", ylabel="largest connected fraction", title="break-up", xlim=(0, 600))
for x in ax: x.legend(fontsize=8)
fig.tight_layout(); fig.savefig(fig_out, dpi=130)
print("figure", fig_out)
