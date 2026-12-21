#!/usr/bin/env python3
"""
Dipole-nucleus initial conditions for (KC)BK evolution at fixed impact parameter,
Eq. (19) of arXiv:2311.10491 (optical Glauber):

  N_A(r,b) = 1 - exp[ -A T_A(b) sigma0/2 * (r^2 Qs0^2)^gamma / 4 * ln(1/(r Lambda) + e_c e) ]

used at all b (the large-b prescription N_A = A T_A sigma0/2 * N_p of the paper is NOT applied).

Parameters: MAP values of the KCBK fits of arXiv:2506.00487 (Table 1), x0 = 1.
(C^2 enters only the running coupling, i.e. the nlobk command line.)

Usage:  python3 generate_ic.py --nucleus Pb --fit pd
Output: ./<fit directory>/<nucleus>/ic_<nucleus>_b_<b>.dat, lines "r[GeV^-1] N" readable by nlobk `-ic FILE`.
"""
import argparse
import os
import numpy as np
from scipy.integrate import quad

# Mass numbers of the nuclei
NUCLEI = {"Au": 197, "Pb": 208, "Ag": 107}

# Woods-Saxon parameters for specific nuclei: radius R_A [fm], surface thickness d [fm].
# Nuclei not listed here use the default R_A = 1.12 A^{1/3} - 0.86 A^{-1/3} fm, d = 0.54 fm
# (as in arXiv:2311.10491).
WS_PARAMS = {
    # "X": {"R": <R_A in fm>, "d": <d in fm>},
}

# Parameters of the fits: Qs0^2 [GeV^2], gamma, sigma0/2 [mb], C^2, e_c (default 1), x0 (default 1).
# "B_AUTO": True -> impact parameters b = 0, BSTEP, ... up to and including the first b where
# A T_A(b) sigma0/2 < 1, i.e. where the nuclear saturation scale drops below that of the proton.
# Otherwise b = 0, 2, ..., 32 GeV^-1.
FITS = {
    "pd":  {"name": "KCBK+PD",     "dir": "kcbk_pd",  "ref": "arXiv:2506.00487 (MAP)",
            "QS0SQR": 0.090, "GAMMA": 1.6,  "SIGMA02_MB": 20.7, "C2": 663},
    "bal": {"name": "KCBK+Bal+SD", "dir": "kcbk_bal", "ref": "arXiv:2506.00487 (MAP)",
            "QS0SQR": 0.124, "GAMMA": 3.23, "SIGMA02_MB": 9.08, "C2": 1.74},
    "nlobk_mv_balsd": {"name": "NLOBK+MV+Bal+SD", "dir": "nlobk_mv_balsd", "ref": "arXiv:2604.22332 (MAP)",
            "QS0SQR": 0.00721, "GAMMA": 1.0, "SIGMA02_MB": 22.8, "C2": 9.83, "X0": 0.01},
    # LO rcBK (Balitsky rc), MVe: MAP of the 4-parameter (gamma=1) fit, Table 1 of arXiv:2311.10491
    "lo_mve": {"name": "LO rcBK MVe", "dir": "lo_mve", "ref": "arXiv:2311.10491 Table 1, gamma=1 (MAP)",
            "QS0SQR": 0.060, "GAMMA": 1.0, "SIGMA02_MB": 13.9, "C2": 4.60, "EC": 38.9, "X0": 0.01,
            "B_AUTO": True},
    # LO rcBK MVe, posterior sample 0 of arXiv:2311.10491 (gamma=1 fit),
    # github.com/camcasuga/bayesian_alldata LO_MVe/posteriorsamples.dat and LO_MVe/bks/0.dat
    "lo_mve_cc_set_0": {"name": "LO rcBK MVe posterior sample 0", "dir": "lo_mve_cc_set_0",
            "ref": "arXiv:2311.10491, camcasuga/bayesian_alldata LO_MVe sample 0",
            "QS0SQR": 0.05442448717799685, "GAMMA": 1.0, "SIGMA02_MB": 14.34348699299733454,
            "C2": 5.198474773289203, "EC": 58.53206606227086, "X0": 0.01, "B_AUTO": True},
    # LO rcBK (Balitsky rc), MV (gamma=1, e_c=1): Table 1 of arXiv:1309.6963
    "lo_mv1": {"name": "LO rcBK MV", "dir": "lo_mv1", "ref": "arXiv:1309.6963 Table 1, MV",
            "QS0SQR": 0.104, "GAMMA": 1.0, "SIGMA02_MB": 18.81, "C2": 14.5, "EC": 1.0, "X0": 0.01,
            "B_AUTO": True},
}
BSTEP = 2   # GeV^-1

parser = argparse.ArgumentParser()
parser.add_argument("--nucleus", choices=NUCLEI.keys(), required=True)
parser.add_argument("--fit", choices=FITS.keys(), required=True)
args = parser.parse_args()

NUCLEUS = args.nucleus
FIT = FITS[args.fit]

A = NUCLEI[NUCLEUS]
QS0SQR = FIT["QS0SQR"]          # GeV^2
GAMMA = FIT["GAMMA"]
EC = FIT.get("EC", 1.0)
X0 = FIT.get("X0", 1.0)
SIGMA02_MB = FIT["SIGMA02_MB"]  # mb
LAMBDA_QCD = 0.241           # GeV, same as nlobk config::LAMBDAQCD
FMGEV = 0.1973269804         # GeV fm
MB_TO_GEVM2 = 0.1 / FMGEV**2 # 1 mb = 0.1 fm^2

SIGMA02 = SIGMA02_MB * MB_TO_GEVM2   # GeV^-2

# Woods-Saxon: nucleus-specific values from WS_PARAMS, otherwise the default of arXiv:2311.10491
if NUCLEUS in WS_PARAMS:
    R_WS = WS_PARAMS[NUCLEUS]["R"] / FMGEV                 # GeV^-1
    D_WS = WS_PARAMS[NUCLEUS]["d"] / FMGEV                 # GeV^-1
else:
    R_WS = (1.12 * A**(1/3) - 0.86 * A**(-1/3)) / FMGEV    # GeV^-1
    D_WS = 0.54 / FMGEV                                    # GeV^-1


def T_A_unnorm(b):
    f = lambda z: 1.0 / (1.0 + np.exp((np.sqrt(b*b + z*z) - R_WS) / D_WS))
    return 2.0 * quad(f, 0, R_WS + 30*D_WS + b, limit=200)[0]


NORM = 2*np.pi * quad(lambda b: b * T_A_unnorm(b), 0, R_WS + 30*D_WS, limit=200)[0]


def T_A(b):
    """Thickness function in GeV^2 (inverse area), normalised to int d^2b T_A = 1 (b in GeV^-1)."""
    return T_A_unnorm(b) / NORM


def exponent_p(r):
    """Proton exponent of Eq. (10)."""
    return (r*r*QS0SQR)**GAMMA / 4.0 * np.log(1.0/(r*LAMBDA_QCD) + EC*np.e)


def N_A(r, b):
    return -np.expm1(-A * T_A(b) * SIGMA02 * exponent_p(r))


rvals = np.logspace(-7, 3, 600)   # GeV^-1; nlobk grid is 1e-5 ... 30 by default

if FIT.get("B_AUTO", False):
    bvals = [0]
    while A * T_A(bvals[-1]) * SIGMA02 >= 1.0:
        bvals.append(bvals[-1] + BSTEP)
else:
    bvals = list(range(0, 33, 2))

os.makedirs(f"./{FIT['dir']}/{NUCLEUS}", exist_ok=True)

for b in bvals:
    c = A * T_A(b) * SIGMA02
    nvals = N_A(rvals, b)
    mode = "Eq.(19), optical Glauber (used at all b)"
    fname = f"./{FIT['dir']}/{NUCLEUS}/ic_{NUCLEUS}_b_{b}.dat"
    with open(fname, "w") as f:
        f.write(f"# Dipole-nucleus IC, Eq. (19) of arXiv:2311.10491, A={A} ({NUCLEUS}), b={b} GeV^-1 = {b*FMGEV:.4f} fm\n")
        f.write(f"# {FIT['name']} ({FIT['ref']}): Qs0^2={QS0SQR} GeV^2 gamma={GAMMA} e_c={EC} "
                f"sigma0/2={SIGMA02_MB} mb={SIGMA02:.4f} GeV^-2 C^2={FIT['C2']} x0={X0} Lambda_QCD={LAMBDA_QCD} GeV\n")
        f.write(f"# Woods-Saxon R_A={R_WS*FMGEV:.4f} fm d={D_WS*FMGEV:.4f} fm;T_A(b)={T_A(b):.6e} GeV^2 = {T_A(b)/FMGEV**2:.6e} fm^-2; "
                f"A T_A(b) sigma0/2 = {c:.6f}\n")
        f.write(f"# Mode: {mode}\n")
        f.write("# r [GeV^-1]  N(r)\n")
        for r, n in zip(rvals, nvals):
            f.write(f"{r:.10e} {n:.10e}\n")
    print(f"b={b:2d} GeV^-1  T_A={T_A(b):.4e} GeV^2  A T_A sigma0/2={c:8.4f}  {mode.split(':')[0]}")
