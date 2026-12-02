#!/usr/bin/env python3
"""0101: benchmark for the GAPW bug "one-centre integrals counted twice when two Kohn-Sham builds follow one density
update" (rho_atom_set%ga_Vlocal_gb_h/s are zeroed only in calculate_rho_atom_coeff).
20 GAPW cases (9 all-electron molecules 6-31G**, 9 GTH molecules DZVP-MOLOPT-SR-GTH, Si8 diamond periodic GTH without
and with FORCE_PAW), PBE,
geometries displaced at random by 0.05 A (sigma, fixed seed) so that all forces are non-zero; SCF: OT (CG,
FULL_ALL), EPS_SCF 1e-8 (APT runs 1e-7), MAX_SCF 300.
Per case and build (master = current CP2K master, fix = master + zero_rho_atom_integrals in qs_ks_build_kohn_sham_matrix):
  emd_<b>   Ehrenfest dynamics, 1 step; the force printed at step 0 must equal the ground-state force
  ef_<b>    ENERGY_FORCE (one KS build per density update in both builds)
  apt_<b>   PROPERTIES%LINRES%DCDR%APT_FD: atomic polar tensors from forces at +-E (qs_calc_energy_force with
            consistent_energies = second KS build)
  field_<x|y|z><p|m>  ENERGY_FORCE in a periodic field +-E (master only): reference atomic polar tensors
            Z(n, i, j) = (F_j(+E_i) - F_j(-E_i)) / (2 E), as in fdiff_2pnt of qs_apt_fdiff_methods.F
Usage: make_0101.py <run folder>   (writes <case>/<run>/run.inp and list.txt with "<build> <folder>" per line)"""
import os, random, sys

AE = {
    "H2O": [("O", 0, 0, 0.1173), ("H", 0, 0.7572, -0.4692), ("H", 0, -0.7572, -0.4692)],
    "NH3": [("N", 0, 0, 0.1162), ("H", 0, 0.9377, -0.2711), ("H", 0.8121, -0.4689, -0.2711),
            ("H", -0.8121, -0.4689, -0.2711)],
    "CH4": [("C", 0, 0, 0), ("H", 0.629, 0.629, 0.629), ("H", -0.629, -0.629, 0.629), ("H", -0.629, 0.629, -0.629),
            ("H", 0.629, -0.629, -0.629)],
    "HF": [("F", 0, 0, 0), ("H", 0, 0, 0.917)],
    "CO": [("C", 0, 0, 0), ("O", 0, 0, 1.128)],
    "LiH": [("Li", 0, 0, 0), ("H", 0, 0, 1.595)],
    "HCN": [("H", 0, 0, -1.064), ("C", 0, 0, 0), ("N", 0, 0, 1.156)],
    "C2H4": [("C", 0, 0, 0.667), ("C", 0, 0, -0.667), ("H", 0, 0.923, 1.237), ("H", 0, -0.923, 1.237),
             ("H", 0, 0.923, -1.237), ("H", 0, -0.923, -1.237)],
    "H2CO": [("C", 0, 0, 0), ("O", 0, 0, 1.205), ("H", 0, 0.943, -0.587), ("H", 0, -0.943, -0.587)],
}
GTH = {
    "HCl": [("Cl", 0, 0, 0), ("H", 0, 0, 1.275)],
    "H2S": [("S", 0, 0, 0.103), ("H", 0, 0.966, -0.825), ("H", 0, -0.966, -0.825)],
    "PH3": [("P", 0, 0, 0.127), ("H", 0, 1.19, -0.63), ("H", 1.03, -0.595, -0.63), ("H", -1.03, -0.595, -0.63)],
    "SiH4": [("Si", 0, 0, 0), ("H", 0.855, 0.855, 0.855), ("H", -0.855, -0.855, 0.855), ("H", -0.855, 0.855, -0.855),
             ("H", 0.855, -0.855, -0.855)],
    "NaCl": [("Na", 0, 0, 0), ("Cl", 0, 0, 2.361)],
    "CO2": [("C", 0, 0, 0), ("O", 0, 0, 1.16), ("O", 0, 0, -1.16)],
    "SO2": [("S", 0, 0, 0), ("O", 0, 1.237, 0.71), ("O", 0, -1.237, 0.71)],
    "CH3OH": [("C", -0.047, 0.665, 0), ("O", -0.047, -0.758, 0), ("H", -1.09, 0.94, 0), ("H", 0.44, 1.08, 0.89),
              ("H", 0.44, 1.08, -0.89), ("H", 0.87, -1.05, 0)],
    "N2O": [("N", 0, 0, -1.128), ("N", 0, 0, 0), ("O", 0, 0, 1.184)],
}
A_SI = 5.43
SI8 = [("Si", *(A_SI * x for x in p)) for p in [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0), (.25, .25, .25),
                                                  (.25, .75, .75), (.75, .25, .75), (.75, .75, .25)]]
BOX = 10.0
E_FIELD = 1.0e-4  # a.u., APT_FD_DE and the reference field


def rattled(atoms, seed, center):
    rnd = random.Random(seed)
    shift = BOX / 2 if center else 0.0
    return [(el, *(c + rnd.gauss(0.0, 0.05) + shift for c in xyz)) for el, *xyz in atoms]


def kind_block(elements, all_electron):
    s = ""
    for el in sorted(elements):
        basis, pot = ("6-31Gxx", "ALL") if all_electron else ("DZVP-MOLOPT-SR-GTH", "GTH-PBE")
        s += f"    &KIND {el}\n      BASIS_SET {basis}\n      POTENTIAL {pot}\n    &END KIND\n"
    return s


def write_input(path, case, atoms, all_electron, periodic, run, force_paw=False):
    os.makedirs(path, exist_ok=True)
    run_type = "EHRENFEST_DYN" if run.startswith("emd") else "ENERGY"
    if run.startswith(("ef", "field")):
        run_type = "ENERGY_FORCE"
    pbc = "XYZ" if (periodic or run.startswith(("apt", "field"))) else "NONE"
    cell = f"{A_SI} {A_SI} {A_SI}" if periodic else f"{BOX} {BOX} {BOX}"
    poisson = "PERIODIC" if pbc == "XYZ" else "WAVELET"
    extra = ""
    if run.startswith("field"):
        axis, sign = run[6], run[7]
        pol = {"x": "1 0 0", "y": "0 1 0", "z": "0 0 1"}[axis]
        intensity = E_FIELD if sign == "p" else -E_FIELD
        extra = f"    &PERIODIC_EFIELD\n      INTENSITY {intensity:.1E}\n      POLARISATION {pol}\n    &END PERIODIC_EFIELD\n"
    if run.startswith("emd"):
        extra += ("    &REAL_TIME_PROPAGATION\n      EPS_ITER 1.0E-9\n      EXP_ACCURACY 1.0E-10\n"
                  "      INITIAL_WFN SCF_WFN\n      MAT_EXP PADE\n      MAX_ITER 50\n      PROPAGATOR ETRS\n"
                  "    &END REAL_TIME_PROPAGATION\n")
    # OT for all runs: a periodic field needs OT (qs_environment.F), and diagonalisation with direct P mixing did not
    # converge HCN, N2O and Si8 in 100 steps (OT DIIS: HCN and Si8 not in 100 steps either); the builds compared here
    # contain no SCF change, so the SCF method does not change the number of KS builds
    scf_method = "      &OT\n        MINIMIZER CG\n        PRECONDITIONER FULL_ALL\n      &END OT\n"
    # APT runs at 1e-7: in a periodic field the OT gradient of CO stalls at ~6e-7 (noise floor, 300 steps at constant
    # energy), the reference field runs reach 1e-8
    eps_scf = "1.0E-7" if run.startswith("apt") else "1.0E-8"
    paw = "      FORCE_PAW TRUE\n" if force_paw else ""
    props = ""
    if run.startswith("apt"):
        props = (f"  &PROPERTIES\n    &LINRES\n      &DCDR\n        APT_FD\n        APT_FD_DE {E_FIELD:.1E}\n"
                 "        &PRINT\n          &APT\n          &END APT\n        &END PRINT\n      &END DCDR\n"
                 "    &END LINRES\n  &END PROPERTIES\n")
    motion = ("&MOTION\n  &MD\n    ENSEMBLE NVE\n    STEPS 1\n    TEMPERATURE 0.0\n    TIMESTEP [au_t] 0.25\n"
              "  &END MD\n&END MOTION\n") if run.startswith("emd") else ""
    coords = "".join(f"      {el:2s} {x:14.8f} {y:14.8f} {z:14.8f}\n" for el, x, y, z in atoms)
    basis_file, pot_file = ("EMSL_BASIS_SETS", "POTENTIAL") if all_electron else ("BASIS_MOLOPT", "GTH_POTENTIALS")
    text = f"""&GLOBAL
  PRINT_LEVEL LOW
  PROJECT {case}_{run}
  RUN_TYPE {run_type}
&END GLOBAL
{motion}&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME {basis_file}
    POTENTIAL_FILE_NAME {pot_file}
{extra}    &MGRID
      CUTOFF 300
      REL_CUTOFF 50
    &END MGRID
    &POISSON
      PERIODIC {pbc}
      POISSON_SOLVER {poisson}
    &END POISSON
    &QS
      EPS_DEFAULT 1.0E-12
      METHOD GAPW
{paw}    &END QS
    &SCF
      EPS_SCF {eps_scf}
      MAX_SCF 300
      SCF_GUESS ATOMIC
{scf_method}    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
{props}  &PRINT
    &FORCES ON
    &END FORCES
  &END PRINT
  &SUBSYS
    &CELL
      ABC {cell}
      PERIODIC {pbc}
    &END CELL
    &COORD
{coords}    &END COORD
{kind_block({a[0] for a in atoms}, all_electron)}  &END SUBSYS
&END FORCE_EVAL
"""
    open(os.path.join(path, "run.inp"), "w").write(text)


def main():
    out = os.path.join(sys.argv[1], "0101_gapw_double_build")
    cases = [(n, a, True, False) for n, a in AE.items()] + [(n, a, False, False) for n, a in GTH.items()]
    cases.append(("Si8", SI8, False, True))
    # Si8 with GTH and MOLOPT has no hard atoms (no one-centre terms); Si8_paw forces GAPW one-centre terms on Si
    cases.append(("Si8_paw", SI8, False, True))
    lines = []
    for seed, (name, atoms, ae, periodic) in enumerate(cases, start=1):
        geo = rattled(atoms, seed, center=not periodic)
        runs = [f"{r}_{b}" for r in ("apt", "emd", "ef") for b in ("master", "fix")]
        runs += [f"field_{ax}{sg}" for ax in "xyz" for sg in "pm"]
        for run in runs:
            write_input(os.path.join(out, name, run), name, geo, ae, periodic, run, force_paw=name.endswith("_paw"))
            build = "g2" if run.endswith("_fix") else "g0"
            lines.append(f"{build} {name}/{run}")
    open(os.path.join(out, "list.txt"), "w").write("\n".join(lines) + "\n")
    print(len(cases), "cases,", len(lines), "runs ->", out)


if __name__ == "__main__":
    main()
