#!/usr/bin/env python3
"""Analyse the WCSPH reference tests (run_sph.sh): effective sigma from the l = 2
drop period, damping vs the viscous value, and Rayleigh-Plateau break-up vs
inviscid linear theory. Usage: sph_analyse.py <outdir> [--png file]"""
import argparse, glob, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.special import iv

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--png", default=None)
ap.add_argument("--sigma", type=float, default=0.072)
ap.add_argument("--rho", type=float, default=1000.0)
ap.add_argument("--mu", type=float, default=1e-3)
ap.add_argument("--sigma-ratio", type=float, default=3.57, help="effective/target sigma of the run (drop calibration)")
A = ap.parse_args()
sig, rho, mu = A.sigma, A.rho, A.mu


def hv(head, k):
    m = re.search(rf"{k} ([-+0-9.eE]+)", head)
    return float(m.group(1)) if m else np.nan


fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
print("drop oscillation (l = 2):")
for f in sorted(glob.glob(os.path.join(A.out, "sph_drop_dx*.csv"))):
    head = "".join(l for l in open(f) if l.startswith("#"))
    d = np.genfromtxt(f, delimiter=",", names=True, skip_header=1, invalid_raise=False)
    R, dx = hv(head, "R"), hv(head, "dx")
    t = d["t"]
    m = t <= 1.2e-3
    t, D = t[m], (d["Gxx"] - 0.5 * (d["Gyy"] + d["Gzz"]))[m]
    D = D / D[0]
    w0 = np.sqrt(8 * sig / (rho * R**3))
    # period from the extrema after the first half cycle; decay from successive |peaks|
    from scipy.signal import find_peaks
    mx, _ = find_peaks(D)
    mn, _ = find_peaks(-D)
    ext = np.sort(np.concatenate([mx, mn]))
    ext = ext[t[ext] > 0.3 * 2 * np.pi / w0]
    T = 2 * np.mean(np.diff(t[ext]))
    w = 2 * np.pi / T
    amp = np.abs(D[ext] - np.mean(D[ext[-4:]]) * 0)
    lam = -np.polyfit(t[ext], np.log(np.abs(amp)), 1)[0] if len(ext) > 2 else np.nan
    s_eff = rho * R**3 * w**2 / 8
    lam_v = 5 * mu / (rho * R**2)
    print(f"  dx {dx*1e6:4.1f} um  R/dx {R/dx:5.1f}  R/H {R/(4*dx):4.2f}: T {T*1e6:6.1f} us (water {2*np.pi/w0*1e6:.1f})"
          f"  sigma_eff {s_eff/sig:5.2f} sigma  decay {lam:7.0f}/s (viscous {lam_v:.0f})  extrema {len(ext)}")
    ax[0].plot(t * 1e6, D, label=f"dx {dx*1e6:.1f} $\\mu$m (R/dx {R/dx:.0f}): $\\sigma_{{eff}}$ {s_eff/sig:.2f}$\\sigma$")
tt = np.linspace(0, 1.2e-3, 400)
ax[0].plot(tt * 1e6, np.exp(-5 * mu / (rho * (150e-6) ** 2) * tt) * np.cos(np.sqrt(8 * sig / (rho * (150e-6) ** 3)) * tt), "k--", label="water, Rayleigh-Lamb")
ax[0].set_xlabel("t ($\\mu$s)")
ax[0].set_ylabel("deformation / initial")
ax[0].set_title("SPH drop R 150 $\\mu$m, l = 2")
ax[0].legend(fontsize=8)

print("Rayleigh-Plateau:")
for f in sorted(glob.glob(os.path.join(A.out, "sph_rp_*.csv"))):
    head = "".join(l for l in open(f) if l.startswith("#"))
    try:
        d = np.genfromtxt(f, delimiter=",", names=True, skip_header=1, invalid_raise=False)
        if d.size < 3:
            continue
    except (IndexError, ValueError):
        continue
    R, dx, kR, eps = hv(head, "R"), hv(head, "dx"), hv(head, "kR"), hv(head, "eps")
    x = kR
    om = np.sqrt(sig / (rho * R**3) * x * (1 - x * x) * iv(1, x) / iv(0, x))
    br = d["neck"] <= 0.5 * dx + 1e-12
    tb = d["t"][br][0] if br.any() else np.nan
    # linear-theory estimate of the pinch time: eps e^{om t} = 1
    tlin = np.log(1 / eps) / om
    tlin_eff = tlin / np.sqrt(A.sigma_ratio)
    print(f"  R {R*1e6:5.1f} um  dx {dx*1e6:4.1f}  R/dx {R/dx:4.1f}: break {tb*1e6:7.1f} us   linear estimate {tlin*1e6:6.1f} us water,"
          f" {tlin_eff*1e6:6.1f} us at {A.sigma_ratio:.2f} sigma  (1/omega water {1/om*1e6:.0f} us)")
    ax[1].plot(d["t"] * 1e6, d["neck"] / R, label=f"R {R*1e6:.0f} $\\mu$m, R/dx {R/dx:.0f}: break {tb*1e6:.0f} $\\mu$s (lin. {tlin*1e6:.0f})")
ax[1].set_xlabel("t ($\\mu$s)")
ax[1].set_ylabel("neck radius / R")
ax[1].set_title("SPH Rayleigh-Plateau, kR 0.7, $\\epsilon$ 0.1")
ax[1].legend(fontsize=8)
fig.tight_layout()
png = A.png or os.path.join(A.out, "sph_validation.png")
fig.savefig(png, dpi=130)
print("figure:", png)
