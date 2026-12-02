#!/usr/bin/env python3
"""0101: evaluate the GAPW double-KS-build benchmark (inputs from make_0101.py).
Ehrenfest: force at step 0 (first FORCES block of emd_<build>) minus the ground-state force (ef_master; ef_fix must be
equal), max over atoms and components, in eV/A. A case is wrong if the deviation exceeds 1 meV/A.
APT (control, no second KS build in this path): atomic polar tensors of apt_<build> (PRINT%APT .data file) minus
the reference from the six field runs, Z(n, i, j) = (F_j(+E_i) - F_j(-E_i)) / (2 E), max over all elements, in e
(the APT runs use EPS_SCF 1e-7, the field runs 1e-8), and the difference master - fix.
Usage: eval_0101.py <run folder>/0101_gapw_double_build   (prints one line per case, the counts, writes table.csv)"""
import glob, os, sys

HA_BOHR_TO_EV_A = 51.42208619083232
E_FIELD = 1.0e-4
TOL_F = 1.0e-3  # eV/A
R = sys.argv[1]


def force_blocks(path):
    """All FORCES| blocks of a CP2K output as lists of [fx, fy, fz] in Ha/bohr."""
    blocks, cur = [], None
    if not os.path.exists(path):
        return blocks
    for line in open(path, errors="replace"):
        w = line.split()
        if line.startswith(" FORCES| Atomic forces"):
            cur = []
        elif cur is not None and line.startswith(" FORCES|") and len(w) == 6 and w[1].isdigit():
            cur.append([float(x) for x in w[2:5]])
        elif cur is not None and line.startswith(" FORCES| Sum"):
            blocks.append(cur)
            cur = None
    return blocks


def apt_tensor(folder):
    files = glob.glob(os.path.join(folder, "*apt*.data"))
    if not files:
        return None
    rows = [l.split() for l in open(files[0]) if l.strip()]
    z, i = [], 0
    while i < len(rows) and len(rows[i]) == 3 and rows[i][0].isdigit():
        z.append([[float(x) for x in rows[i + k]] for k in (1, 2, 3)])
        i += 4
    return z


def maxdiff(a, b, scale=1.0):
    if a is None or b is None or len(a) != len(b) or not a:
        return None
    flat = lambda x: [v for r in x for v in (r if not isinstance(r[0], list) else [u for s in r for u in s])]
    return max(abs(p - q) for p, q in zip(flat(a), flat(b))) * scale


cases = sorted(d for d in os.listdir(R) if os.path.isdir(os.path.join(R, d)))
lines = ["case,emd_master_eV_A,emd_fix_eV_A,ef_master_vs_fix_eV_A,apt_master_e,apt_fix_e,apt_master_vs_fix_e,apt_ref_sum_rule_e"]
count = {"emd_master": 0, "emd_fix": 0, "apt_diff": 0}
n_emd = n_apt = 0
print(f"{'case':8s} {'EMD master':>11s} {'EMD fix':>11s} {'EF m-f':>9s} {'APT master':>11s} {'APT fix':>11s} {'APT m-f':>9s}   (eV/A, e)")
for c in cases:
    p = lambda r: os.path.join(R, c, r)
    ef = force_blocks(p("ef_master/run.out"))
    ef_fix = force_blocks(p("ef_fix/run.out"))
    ref_f = ef[-1] if ef else None
    d = {}
    for b in ("master", "fix"):
        emd = force_blocks(p(f"emd_{b}/run.out"))
        d[f"emd_{b}"] = maxdiff(emd[0] if emd else None, ref_f, HA_BOHR_TO_EV_A)
    d["ef"] = maxdiff(ef[-1] if ef else None, ef_fix[-1] if ef_fix else None, HA_BOHR_TO_EV_A)
    fields = {}
    for ax in "xyz":
        for sg in "pm":
            fb = force_blocks(p(f"field_{ax}{sg}/run.out"))
            fields[ax + sg] = fb[-1] if fb else None
    zref, sumrule = None, None
    if all(v is not None for v in fields.values()):
        nat = len(fields["xp"])
        zref = [[[(fields[ax + "p"][n][j] - fields[ax + "m"][n][j]) / (2 * E_FIELD) for j in range(3)]
                 for ax in "xyz"] for n in range(nat)]
        sumrule = max(abs(sum(zref[n][i][i] for n in range(nat))) for i in range(3))
    for b in ("master", "fix"):
        d[f"apt_{b}"] = maxdiff(apt_tensor(p(f"apt_{b}")), zref)
    d["apt_diff"] = maxdiff(apt_tensor(p("apt_master")), apt_tensor(p("apt_fix")))
    if d["emd_master"] is not None and d["emd_fix"] is not None:
        n_emd += 1
        count["emd_master"] += d["emd_master"] > TOL_F
        count["emd_fix"] += d["emd_fix"] > TOL_F
    if d["apt_diff"] is not None:
        n_apt += 1
        count["apt_diff"] += d["apt_diff"] > 1.0e-6
    f = lambda x, w=11, fmt=".2e": f"{x:{w}{fmt}}" if x is not None else f"{'n/a':>{w}s}"
    print(f"{c:8s} {f(d['emd_master'])} {f(d['emd_fix'])} {f(d['ef'], 9)} {f(d['apt_master'])} {f(d['apt_fix'])} {f(d['apt_diff'], 9)}")
    g = lambda x: "" if x is None else f"{x:.6e}"
    lines.append(",".join([c, g(d["emd_master"]), g(d["emd_fix"]), g(d["ef"]), g(d["apt_master"]), g(d["apt_fix"]),
                           g(d["apt_diff"]), g(sumrule)]))
print(f"Ehrenfest step-0 force off by > {TOL_F * 1000:.0f} meV/A: master {count['emd_master']} of {n_emd}, "
      f"fix {count['emd_fix']} of {n_emd}")
print(f"APT (finite differences, control): master and fix differ by > 1e-6 e in {count['apt_diff']} of {n_apt}")
open(os.path.join(R, "table.csv"), "w").write("\n".join(lines) + "\n")
