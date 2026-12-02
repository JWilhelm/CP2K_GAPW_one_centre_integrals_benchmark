#!/usr/bin/env python3
"""0104: KG embedding with GAPW: is the one-centre XC term in the Kohn-Sham matrix? In the current CP2K master,
kg_ekin_embed calls qs_rho_update_rho -> calculate_rho_atom_coeff inside the Kohn-Sham build, which zeroes the
one-centre integrals that calculate_vxc_atom has just added; with the GAPW move (zeroing in prepare_gapw_den) they stay.
Test: RUN_TYPE DEBUG (analytical vs finite-difference forces and stress) for the KG GAPW regtests, current master (g0)
and move (g2); SCF converged tightly (EPS_SCF 1e-9, EPS_DEFAULT 1e-12) so that only the KS matrix decides.
Usage: make_0104.py <CP2K source tree> <run folder> [test ...]   (writes <test>_<build>/run.inp and list.txt)"""
import os, re, sys
SRC, OUT = sys.argv[1], os.path.join(sys.argv[2], "0104_kg_gapw_debug")
TESTS = ["H2-libxc-gapw-stress", "H2-kg-mgga-gapw-stress", "H2-libxc-gapw_xc-stress", "H2-kg-mgga-gapw_xc-stress",
         "H2_KG-1-gapw-stress", "H2_KG-1-gapw_xc-stress", "H2_H2O-kglri-gapw-stress", "H2_H2O-kglri-gapw_xc-stress"]
# GPW controls (METHOD GAPW -> GPW): show which stress errors do not come from the one-centre terms
GPW = {"H2_KG-1-gpw-stress": "H2_KG-1-gapw-stress", "H2_H2O-kglri-gpw-stress": "H2_H2O-kglri-gapw-stress"}
DEBUG = ("&DEBUG\n  DEBUG_FORCES T\n  DEBUG_STRESS_TENSOR T\n  DX 0.001\n  STOP_ON_MISMATCH F\n&END DEBUG\n")
lines = []
ONLY = set(sys.argv[3:])  # optional: write only these tests
for t in TESTS + list(GPW):
    s = open(os.path.join(SRC, "tests/QS/regtest-kg", GPW.get(t, t) + ".inp")).read()
    if t in GPW:
        s = re.sub(r"METHOD GAPW\b", "METHOD GPW", s)
    s = re.sub(r"RUN_TYPE \w+", "RUN_TYPE DEBUG", s)
    s = re.sub(r"EPS_SCF [\d.E+-]+", "EPS_SCF 1.0E-9", s)
    s = re.sub(r"MAX_SCF \d+", "MAX_SCF 200", s)
    s = re.sub(r"EPS_DEFAULT [\d.E+-]+", "EPS_DEFAULT 1.0E-12", s)
    s = DEBUG + s
    for b in ("g0", "g2"):
        d = os.path.join(OUT, f"{t}_{b}")
        os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "run.inp"), "w").write(s)
        if not ONLY or t in ONLY:
            lines.append(f"{b} {t}_{b}")
open(os.path.join(OUT, "list.txt"), "w").write("\n".join(lines) + "\n")
print(len(lines), "runs ->", OUT)
