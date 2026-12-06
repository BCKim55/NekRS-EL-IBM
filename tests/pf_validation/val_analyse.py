#!/usr/bin/env python3
"""Design 7.17 V1 (Taylor-Culick) and V2 (drop on small target): table + figure.
Usage: val_analyse.py [dir] [figure]"""
import sys, glob, re, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = sys.argv[1] if len(sys.argv) > 1 else "build/pfval_out/v"
fig_out = sys.argv[2] if len(sys.argv) > 2 else "docs/img/sph_validation_v12.png"

def load(f):
    hdr = open(f).readline()
    meta = dict(zip(hdr.split()[1::2], hdr.split()[2::2]))
    a = np.genfromtxt(f, delimiter=",", skip_header=2, invalid_raise=False)
    a = a[~np.isnan(a).any(axis=1)] if a.ndim == 2 else a
    return {k: float(v) for k, v in meta.items()}, np.atleast_2d(a)

have_imp = any(os.path.getsize(f) > 300 for f in glob.glob(f"{d}/imp_We*_r??.csv"))
fig, ax = plt.subplots(1, 3 if have_imp else 1, figsize=(15 if have_imp else 6, 4.3), squeeze=False)
ax = ax[0]
print("V1 Taylor-Culick (pass: |V/VTC - 1| <= 0.10)")
print(f"{'h/dx':>5} {'VTC':>6} {'V_sim':>6} {'ratio':>6} pass")
for f in sorted(glob.glob(f"{d}/tc_h*.csv"), key=lambda s: int(re.findall(r"h(\d+)", s)[0])):
    m, a = load(f)
    if len(a) < 20: continue
    t, xl, xr = a[:, 0], a[:, 1], a[:, 2]
    ret = 0.5 * ((xl - xl[0]) + (xr[0] - xr))
    vtc = m["vTC"]; tau = m["h"] / vtc
    sel = t > 0.4 * t[-1]  # after start-up (t >> h/V)
    v = np.polyfit(t[sel], ret[sel], 1)[0]
    ok = abs(v / vtc - 1) <= 0.10
    print(f"{m['h/dx']:5.1f} {vtc:6.3f} {v:6.3f} {v/vtc:6.3f} {'yes' if ok else 'no'}")
    ax[0].plot(t / tau, ret / m["h"], label=f"h/dx {m['h/dx']:.0f}: V/V_TC {v/vtc:.2f}")
tt = np.linspace(0, ax[0].get_xlim()[1], 2)
ax[0].plot(tt, tt, "k--", label="Taylor–Culick")
ax[0].set(xlabel="t V_TC / h", ylabel="retraction / h", title="V1 sheet-edge retraction")
ax[0].legend(fontsize=8)

print("\nV2 drop on target (pass: d_max/d0 within 15% of sqrt(We/19), t_max/tau 0.40 +- 0.05)")
print(f"{'We':>5} {'d0/dx':>6} {'dmax/d0':>8} {'exp':>6} {'ratio':>6} {'Tmax':>6} pass")
for f in sorted(glob.glob(f"{d}/imp_We*_r??.csv")):
    m, a = load(f)
    if len(a) < 20: continue
    T, r99 = a[:, 1], a[:, 4]
    k = np.argmax(r99)
    dm = 2 * r99[k] / m["d0"]; ex = np.sqrt(m["We"] / 19)
    ok = abs(dm / ex - 1) <= 0.15 and abs(T[k] - 0.40) <= 0.05 and k < len(T) - 1
    print(f"{m['We']:5.0f} {m['d0/dx']:6.1f} {dm:8.2f} {ex:6.2f} {dm/ex:6.2f} {T[k]:6.3f}{'*' if k == len(T)-1 else ' '} {'yes' if ok else 'no'}")
    i = 1 if m["We"] > 600 else 2
    ax[i].plot(T, 2 * r99 / m["d0"], label=f"SPH d0/dx {m['d0/dx']:.0f}")
for i, We, meas in (((1, 810, 6.11), (2, 410, None)) if have_imp else ()):
    ax[i].axhline(np.sqrt(We / 19), color="k", ls="--", lw=1, label="√(We/19) (Vernay 2015)")
    ax[i].axvline(0.40, color="k", ls=":", lw=1, label="t_max = 0.40 τ")
    if meas: ax[i].plot(0.42, meas, "ko", label="measured, d0 3.7 mm")
    ax[i].set(xlabel="t / τ", ylabel="sheet diameter / d0 (r99)", title=f"V2 drop on target, We ≈ {We}")
    ax[i].legend(fontsize=8)
fig.tight_layout(); fig.savefig(fig_out, dpi=130)
print("\nfigure", fig_out)
