# CP2K GAPW one-centre integrals benchmark

Benchmark calculations for a bug in the GAPW (Gaussian and augmented plane waves) method of CP2K and for its fix.

CP2K pull request: https://github.com/cp2k/cp2k/pulls (link follows)

## The bug and the fix

GAPW splits the electron density of atoms with hard basis functions (all-electron atoms, or pseudopotential atoms with `FORCE_PAW`) into a smooth part on the plane-wave grid and one-centre (atomic) parts on radial and Lebedev grids. In every Kohn-Sham (KS) build, `calculate_vxc_atom` (one-centre exchange-correlation potential) and `integrate_vhg0_rspace` (Hartree potential of the compensation charges) add their contributions to the one-centre integral arrays `rho_atom_set%ga_Vlocal_gb_h/s`; `update_ks_atom` then puts these integrals into the KS matrix and, with forces, into the force term `vhxc_atom`. In the current CP2K master (commit 9d1a1cc6b2) these arrays are set to zero only in the density update (`calculate_rho_atom_coeff`), not in the KS build. When two KS builds follow one density update, the one-centre integrals are counted twice: the KS matrix and the forces are wrong (the `vhxc_atom` force contribution is exactly doubled). This happens at the first step of Ehrenfest dynamics (`RUN_TYPE EHRENFEST_DYN`) with `METHOD GAPW` or `GAPW_XC`, where the force build follows the KS build of the same density; the forces of the first step are wrong, and with them the whole trajectory. Ground-state `ENERGY_FORCE`, `GEO_OPT` and `MD` runs are not affected, because a density update always comes between the last KS build of the SCF and the force build. The fix (`gapw_reset.diff`, 8 added lines in `src/qs_ks_methods.F`) calls the existing routine `zero_rho_atom_integrals` in `qs_ks_build_kohn_sham_matrix` right after `prepare_gapw_den`, so every KS build starts from one-centre integrals equal to zero.

## The two CP2K builds

| Name in the tables | Name in `runs/list.txt` | Source |
|---|---|---|
| current master | `g0` | the current CP2K master, commit 9d1a1cc6b2 |
| fix | `g1` | the same commit with `gapw_reset.diff` applied |

## Cases

20 GAPW cases with PBE. All geometries are displaced at random by 0.05 Å (standard deviation of a Gaussian, fixed seed per case) so that every force component is non-zero.

- 9 all-electron molecules with the 6-31G\*\* basis set: H₂O, NH₃, CH₄, HF, CO, LiH, HCN, C₂H₄, H₂CO.
- 9 molecules with GTH pseudopotentials and the DZVP-MOLOPT-SR-GTH basis set: HCl, H₂S, PH₃, SiH₄, NaCl, CO₂, SO₂, CH₃OH, N₂O.
- Si₈ diamond cell, periodic, GTH pseudopotentials: once as it is (no hard atoms, hence no one-centre terms; this case cannot be affected) and once with `FORCE_PAW TRUE` (one-centre terms on Si).

Settings: molecules in a 10 Å box, non-periodic (wavelet Poisson solver); `CUTOFF` 300 Ry, `REL_CUTOFF` 50; SCF with orbital transformation (CG minimizer, `FULL_ALL` preconditioner), `EPS_SCF` 1e-8.

## What is computed per case

12 runs per case, 240 runs in total.

- `emd_master`, `emd_fix`: Ehrenfest dynamics, 1 step (ETRS propagator, time step 0.25 a.u.), with both builds. The force printed at step 0 belongs to the ground-state density and must equal the ground-state force.
- `ef_master`, `ef_fix`: ground-state forces (`RUN_TYPE ENERGY_FORCE`) with both builds. They are identical to all printed digits in all 20 cases and serve as the reference.
- `apt_master`, `apt_fix` (control): atomic polar tensors from `PROPERTIES%LINRES%DCDR%APT_FD` (finite differences of forces in a periodic electric field of ±1e-4 a.u.; molecules in a periodic 10 Å box). This path is not affected by the bug, because `qs_calc_energy_force` does no second KS build when forces are requested.
- `field_xp`, `field_xm`, `field_yp`, `field_ym`, `field_zp`, `field_zm`: six `ENERGY_FORCE` runs in the field ±E along x, y, z (current master only), giving the reference atomic polar tensors Z(n,i,j) = (F_j(+E_i) − F_j(−E_i)) / (2E) for atom n, field direction i and force component j. The APT runs use `EPS_SCF` 1e-7, because the OT gradient of CO stalls at about 6e-7 in the field; the reference runs use 1e-8.

Criterion: a case is wrong if max |F(Ehrenfest, step 0) − F(ground state)| over all atoms and Cartesian components exceeds 1 meV/Å.

## Results

Columns 4 and 5: max |F(Ehrenfest, step 0) − F(ground state)| in eV/Å. Columns 7 and 8: largest deviation of an atomic polar tensor element from the reference of the six field runs, in units of the elementary charge e. Column 9: largest difference of the atomic polar tensors of the two builds, in e.

| Case | Folder | Class | Ehrenfest force error, current master (eV/Å) | Ehrenfest force error, fix (eV/Å) | current master / fix | APT − reference, current master (e) | APT − reference, fix (e) | APT, current master − fix (e) |
|---|---|---|---|---|---|---|---|---|
| C₂H₄ | `C2H4` | all-electron, 6-31G\*\* | 9.78 | 4.6e-07 | wrong / right | 7.5e-04 | 7.5e-04 | 0 |
| CH₃OH | `CH3OH` | GTH, DZVP-MOLOPT-SR-GTH | 1.99 | 1.2e-07 | wrong / right | 1.4e-04 | 1.4e-04 | 0 |
| CH₄ | `CH4` | all-electron, 6-31G\*\* | 2.22 | 4.2e-07 | wrong / right | 3.7e-04 | 3.7e-04 | 0 |
| CO | `CO` | all-electron, 6-31G\*\* | 35.1 | 8.2e-07 | wrong / right | 4.1e-04 | 4.1e-04 | 0 |
| CO₂ | `CO2` | GTH, DZVP-MOLOPT-SR-GTH | 4.57 | 2.0e-06 | wrong / right | 1.6e-03 | 1.6e-03 | 0 |
| H₂CO | `H2CO` | all-electron, 6-31G\*\* | 22.8 | 1.3e-06 | wrong / right | 8.5e-04 | 8.5e-04 | 0 |
| H₂O | `H2O` | all-electron, 6-31G\*\* | 6.75 | 9.3e-08 | wrong / right | 2.0e-04 | 2.0e-04 | 0 |
| H₂S | `H2S` | GTH, DZVP-MOLOPT-SR-GTH | 1.30 | 3.5e-07 | wrong / right | 2.6e-04 | 2.6e-04 | 0 |
| HCN | `HCN` | all-electron, 6-31G\*\* | 21.2 | 7.3e-06 | wrong / right | 2.7e-04 | 2.7e-04 | 0 |
| HCl | `HCl` | GTH, DZVP-MOLOPT-SR-GTH | 1.18 | 8.1e-08 | wrong / right | 1.1e-04 | 1.1e-04 | 0 |
| HF | `HF` | all-electron, 6-31G\*\* | 6.77 | 2.8e-07 | wrong / right | 1.6e-04 | 1.6e-04 | 0 |
| LiH | `LiH` | all-electron, 6-31G\*\* | 0.0121 | 8.6e-08 | wrong / right | 1.9e-05 | 1.9e-05 | 0 |
| N₂O | `N2O` | GTH, DZVP-MOLOPT-SR-GTH | 2.94 | 9.2e-07 | wrong / right | 3.6e-03 | 3.6e-03 | 0 |
| NH₃ | `NH3` | all-electron, 6-31G\*\* | 4.96 | 1.0e-06 | wrong / right | 1.8e-04 | 1.8e-04 | 0 |
| NaCl | `NaCl` | GTH, DZVP-MOLOPT-SR-GTH | 0.724 | 4.2e-08 | wrong / right | 1.4e-05 | 1.4e-05 | 0 |
| PH₃ | `PH3` | GTH, DZVP-MOLOPT-SR-GTH | 1.07 | 1.2e-06 | wrong / right | 1.2e-04 | 1.2e-04 | 0 |
| SO₂ | `SO2` | GTH, DZVP-MOLOPT-SR-GTH | 2.69 | 6.2e-07 | wrong / right | 4.0e-04 | 4.0e-04 | 0 |
| Si₈ | `Si8` | GTH, DZVP-MOLOPT-SR-GTH, periodic, no hard atoms | 2.2e-06 | 2.2e-06 | right / right | 3.2e-03 | 3.2e-03 | 0 |
| Si₈ (`FORCE_PAW`) | `Si8_paw` | GTH, DZVP-MOLOPT-SR-GTH, periodic, `FORCE_PAW` | 0.185 | 5.3e-07 | wrong / right | 1.9e-03 | 1.9e-03 | 0 |
| SiH₄ | `SiH4` | GTH, DZVP-MOLOPT-SR-GTH | 0.410 | 1.9e-07 | wrong / right | 7.2e-05 | 7.2e-05 | 0 |

Counts:

- Ehrenfest force at step 0: wrong in 19 of 20 cases with the current CP2K master (9d1a1cc6b2), right in all 20 with the fix. The 20th case, Si₈ without hard atoms, has no one-centre terms and cannot be affected.
- By class: all-electron molecules 9 of 9 wrong, pseudopotential molecules 9 of 9 wrong, Si₈ with `FORCE_PAW` wrong, Si₈ without hard atoms right; with the fix all right.
- Ground-state forces (`ENERGY_FORCE`): identical with both builds in 20 of 20 cases.
- Control `APT_FD`: the current master and the fix give identical atomic polar tensors in 20 of 20 cases; both agree with the reference of the six field runs to within 0.004 e.

The same numbers with more digits are in `runs/table.csv` (also with the difference of the ground-state forces of the two builds and the acoustic sum rule of the reference tensors); the printed output of the evaluation is in `runs/eval_0101.txt`.

## Directory layout

```
README.md
gapw_reset.diff               the fix (patch for src/qs_ks_methods.F)
scripts/make_0101.py          writes all inputs and list.txt
scripts/farm_builds.sbatch    Slurm job: many runs with two builds in one node
scripts/eval_0101.py          evaluation, writes table.csv
runs/<case>/<run>/run.inp     input
runs/<case>/<run>/run.out     output
runs/list.txt                 one line "<build> <folder>" per run
runs/table.csv                per-case table
runs/eval_0101.txt            printed output of eval_0101.py
```

## How to reproduce

1. Build CP2K twice: commit 9d1a1cc6b2 of the current CP2K master (build `g0`), and the same commit after `git apply gapw_reset.diff` (build `g1`).
2. Write the inputs: `python3 scripts/make_0101.py <run folder>` creates `<run folder>/0101_gapw_double_build/<case>/<run>/run.inp` and `list.txt` there, with one line `<build> <folder>` per run, e.g. `g0 H2O/emd_master` and `g1 H2O/emd_fix`.
3. Run all lines of `list.txt`. `scripts/farm_builds.sbatch` does this in one exclusive node; it takes the binary `$M/runtime_<build>/cp2k.psmp` and the data directory `$M/source<BUILD>/data` (set `M` in the script to your build folder). From `<run folder>/0101_gapw_double_build`: `LIST=list.txt NPAR=32 NMPI=4 sbatch --export=ALL -p normal -A <project> -t 1:00:00 farm_builds.sbatch` (32 runs at the same time on 4 MPI ranks each; folders that already contain `run.out` are skipped).
4. Evaluate: `python3 scripts/eval_0101.py <run folder>/0101_gapw_double_build` prints one line per case and the counts and writes `table.csv`.
