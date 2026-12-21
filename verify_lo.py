#!/usr/bin/env python3
"""
Dilute-limit check of the LO rcBK dipole-nucleus amplitudes (lo_mve, lo_mv1).

1) Per impact parameter: N_A(r,b) / [A T_A(b) sigma0/2 N_p(r)] -> 1 at small r, y = 0.
   (At y > 0 the ratio is not expected to stay exactly 1: the nonlinear differences
   at large r diffuse to small r in the linear evolution.)
2) b-integrated: { int_{b<bmax} d^2b N_A + A sigma0/2 N_p (1 - F) } / (A sigma0/2 N_p) -> 1 at small r,
   where F = int_{b<bmax} d^2b T_A and the b > bmax tail is the dilute limit N_A = A T_A sigma0/2 N_p
   (bmax = largest b with an evolved file).

Usage: python3 verify_lo.py [fit ...]     (default: all fits in SIGMA02_MB). Saves <fit>/verify_<nucleus>.png
"""
import glob
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

from dipole import NucleusDipole, ProtonDipole

FMGEV = 0.1973269804
SIGMA02_MB = {"lo_mve": 13.9, "lo_mv1": 18.81,          # same as generate_ic.py FITS
              "lo_mve_cc_set_0": 14.34348699299733454}
NUCLEI = {"Au": 197, "Pb": 208, "Ag": 107}
WS_PARAMS = {}                                          # same as generate_ic.py WS_PARAMS


def ws(nucleus):
    A = NUCLEI[nucleus]
    R, d = WS_PARAMS.get(nucleus, (1.12 * A**(1/3) - 0.86 * A**(-1/3), 0.54))
    return R / FMGEV, d / FMGEV


def make_TA(nucleus):
    R, d = ws(nucleus)
    un = lambda b: 2 * quad(lambda z: 1 / (1 + np.exp((np.hypot(b, z) - R) / d)), 0, R + 30*d + b, limit=200)[0]
    norm = 2*np.pi * quad(lambda b: b * un(b), 0, R + 30*d, limit=200)[0]
    return lambda b: un(b) / norm


def header_c(fit, nucleus):
    """A T_A(b) sigma0/2 written by generate_ic.py in the IC file headers."""
    out = {}
    for f in glob.glob(f"{fit}/{nucleus}/ic_{nucleus}_b_*.dat"):
        b = float(re.search(r"_b_([0-9.]+)\.dat$", f).group(1))
        with open(f) as fh:
            for line in fh:
                m = re.search(r"A T_A\(b\) sigma0/2 = ([0-9.eE+-]+)", line)
                if m:
                    out[b] = float(m.group(1))
                    break
    return out


def check(fit, nucleus):
    A = NUCLEI[nucleus]
    s02 = SIGMA02_MB[fit] * 0.1 / FMGEV**2               # GeV^-2
    TA = make_TA(nucleus)
    dp = ProtonDipole(fit)
    dA = NucleusDipole(fit, nucleus=nucleus)

    # consistency with the IC headers
    hc = header_c(fit, nucleus)
    for b in dA.b:
        assert abs(A * TA(b) * s02 / hc[b] - 1) < 1e-4, (fit, nucleus, b)

    bmax = dA.b.max()
    F = 2*np.pi * quad(lambda b: b * TA(b), 0, bmax, limit=200)[0]
    r = np.logspace(np.log10(dp.r_range[0]) + 0.05, np.log10(dp.r_range[1]) - 0.05, 300)
    bgrid = np.linspace(0, bmax, 4 * int(bmax) + 1)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axes[0]
    x0 = dp.x0
    Np0 = dp.N(x0, r)
    print(f"\n== {fit} {nucleus}: b = 0..{bmax:g} GeV^-1 ({len(dA.b)} files), F(b<bmax) = {F:.4f}")
    print("   y=0 per-b ratio N_A/(A T_A sigma0/2 N_p) at r = 1e-4, 1e-3, 1e-2 GeV^-1:")
    cmap = plt.get_cmap("viridis")
    for i, b in enumerate(dA.b):
        ratio = dA.N(x0, r, b) / (A * TA(b) * s02 * Np0)
        ax.plot(r, ratio, color=cmap(i / max(1, len(dA.b) - 1)), lw=1.2)
        rr = np.array([1e-4, 1e-3, 1e-2])
        rv = dA.N(x0, rr, b) / (A * TA(b) * s02 * dp.N(x0, rr))
        print(f"     b={b:4.0f}: " + "  ".join(f"{v:.4f}" for v in rv))
    ax.axhline(1, color="k", ls=":", lw=1)
    ax.set_xscale("log"); ax.set_ylim(0, 1.2)
    ax.set_xlabel(r"$r$ [GeV$^{-1}$]")
    ax.set_ylabel(r"$N_A(r,b) / [A T_A(b)\sigma_0/2\, N_p(r)]$")
    ax.set_title(f"{fit} {nucleus}, y = 0, b = 0 … {bmax:g} GeV$^{{-1}}$")

    ax = axes[1]
    print("   b-integrated ratio (tail added in dilute form) at r = 1e-4, 1e-3, 1e-2 GeV^-1:")
    for y, c in zip([0, 2, 5, 10], ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]):
        if y > dp.y.max() + 1e-6 or y > dA.y.max() + 1e-6:
            continue
        x = x0 * np.exp(-y)
        Np = dp.N(x, r)
        R_, B_ = np.meshgrid(r, bgrid, indexing="ij")
        inner = np.trapezoid(2*np.pi * B_ * dA.N(x, R_, B_), bgrid, axis=1)
        tot = (inner + A * s02 * Np * (1 - F)) / (A * s02 * Np)
        ax.plot(r, tot, color=c, lw=2, label=f"y = {y}")
        idx = [np.argmin(abs(r - v)) for v in (1e-4, 1e-3, 1e-2)]
        print(f"     y={y:2d}: " + "  ".join(f"{tot[k]:.4f}" for k in idx))
    ax.axhline(1, color="k", ls=":", lw=1)
    ax.set_xscale("log"); ax.set_ylim(0, 1.2)
    ax.set_xlabel(r"$r$ [GeV$^{-1}$]")
    ax.set_ylabel(r"$\int d^2b\, N_A \,/\, (A\,\sigma_0/2\, N_p)$")
    ax.set_title(f"b-integrated, tail $b>{bmax:g}$ GeV$^{{-1}}$ in dilute form")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(f"{fit}/verify_{nucleus}.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    for fit in (sys.argv[1:] or list(SIGMA02_MB)):
        for nucleus in NUCLEI:
            check(fit, nucleus)
