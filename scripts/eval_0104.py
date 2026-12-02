#!/usr/bin/env python3
"""0104: analytical vs finite-difference forces (SUMMARY block) and pv_virial (stress) of RUN_TYPE DEBUG runs.
Prints per run: max |F_ana - F_num| in eV/A and max |pv_ana - pv_num| in meV (pv_virial = stress x volume)."""
import glob, os
HB = 51.42208619  # Ha/bohr -> eV/A
for d in sorted(glob.glob("*_g[02]")):
    f = os.path.join(d, "run.out")
    if not os.path.exists(f):
        print(f"{d:32s} no output"); continue
    L = open(f).read().splitlines()
    def mat(key):
        i = max(k for k, l in enumerate(L) if key in l)
        return [[float(x) for x in L[i + 1 + j].split()[1:4]] for j in range(3)]
    try:
        pn, pa = mat("Numerical pv_virial"), mat("Analytical pv_virial")
        dp = max(abs(pn[i][j] - pa[i][j]) for i in range(3) for j in range(3)) * 27211.386
        i0 = max(k for k, l in enumerate(L) if "BEGIN OF SUMMARY" in l)
        df = 0.0
        for l in L[i0 + 2:]:
            if "Sum of differences" in l or "END OF SUMMARY" in l: break
            df = max(df, abs(float(l.split()[5])))
        print(f"{d:32s} dF_max {df * HB:10.4f} eV/A   dpv_max {dp:10.3f} meV")
    except ValueError:
        print(f"{d:32s} incomplete")
