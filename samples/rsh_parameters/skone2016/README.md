# Skone–Govoni–Galli Table I RSH parameter files

Source: [Phys. Rev. B 93, 235106 (2016), Table I](https://doi.org/10.1103/PhysRevB.93.235106). The versioned selection format pins that table; it is not a generic HSE omega database.

`parameters.csv` contains all 23 rows. Empty fit cells are unpublished values, not zero. Each available table cell has an explicit `<material>-<column>.rsh` selector, read natively by SALMON. The reader contains the same immutable versioned values; CTest checks every distributed selector and table value against the independent saved CSV. Editing the CSV alone does not modify the runtime values.

Use a selector in a **new GS** and retain the same file in RT:

```fortran
&functional
 xc='pbe0'
 pbe0_rsh_file='/path/to/skone2016/Si-erfc-fit.rsh'
/
```

Empty `pbe0_rsh_file` retains ordinary PBE0. Select ordinary HSE06 with `xc='hse06'`, `hse_omega=0.11d0`, and no RSH file. For unlisted materials use the separate LDA/LSDA W-derived record. Do not silently substitute another material or missing column.

The short-range exchange fraction is beta=0.25, the long-range fraction is alpha=1/epsilon_infinity, and mu is in bohr^-1 regardless of `unit_system`. The kernel is `[beta erfc(mu r) + alpha erf(mu r)]/r`. Available column choices: `ws`, `tf`, `erfc-fit`, `tf-fit`. No column is automatically selected.

These files reproduce tabulated parameters for the phases and definitions studied in the source. Formula labels do not validate other polymorphs, amorphous phases, or liquid water; H2O is not a universal water preset. The current RSH GS/RT path is fixed-ion, unpolarized native CPU; magnetic/SOC materials in the catalogue do not imply their propagation is supported. Some alpha values exceed beta: the existing finite-cutoff positivity checks remain mandatory and may reject a sampled kernel. No automatic clipping or fallback is allowed.

The validated Si example with coordinate-orbit symmetry and learned ACE interval 16 is in `../../pbe0_rsh_si/literature_k4/`. The comparison-only rigid gap shift does not change this functional.

| Material | epsilon infinity | alpha LR | mu WS | mu TF | mu erfc-fit | mu TF-fit |
|---|---:|---:|---:|---:|---:|---:|
| Si | 11.76 | 0.08503401 | [0.50](Si-ws.rsh) | [0.55](Si-tf.rsh) | [0.64](Si-erfc-fit.rsh) | [0.64](Si-tf-fit.rsh) |
| AlP | 7.23 | 0.13831259 | [0.50](AlP-ws.rsh) | [0.55](AlP-tf.rsh) | [0.65](AlP-erfc-fit.rsh) | [0.64](AlP-tf-fit.rsh) |
| SiC | 6.50 | 0.15384615 | [0.62](SiC-ws.rsh) | [0.62](SiC-tf.rsh) | [0.77](SiC-erfc-fit.rsh) | [0.77](SiC-tf-fit.rsh) |
| TiO2 | 6.56 | 0.15243902 | [0.68](TiO2-ws.rsh) | [0.65](TiO2-tf.rsh) | — | — |
| NiO | 5.49 | 0.18214936 | [0.82](NiO-ws.rsh) | [0.71](NiO-tf.rsh) | — | — |
| C | 5.61 | 0.17825312 | [0.76](C-ws.rsh) | [0.68](C-tf.rsh) | [0.93](C-erfc-fit.rsh) | [0.97](C-tf-fit.rsh) |
| CoO | 4.92 | 0.20325203 | [0.78](CoO-ws.rsh) | [0.69](CoO-tf.rsh) | — | — |
| GaN | 5.14 | 0.19455253 | [0.60](GaN-ws.rsh) | [0.61](GaN-tf.rsh) | — | — |
| ZnS | 4.95 | 0.20202020 | [0.65](ZnS-ws.rsh) | [0.63](ZnS-tf.rsh) | — | — |
| MnO | 4.45 | 0.22471910 | [0.72](MnO-ws.rsh) | [0.66](MnO-tf.rsh) | — | — |
| WO3 | 4.72 | 0.21186441 | [0.66](WO3-ws.rsh) | [0.63](WO3-tf.rsh) | — | — |
| BN | 4.40 | 0.22727273 | [0.75](BN-ws.rsh) | [0.68](BN-tf.rsh) | [0.91](BN-erfc-fit.rsh) | [0.95](BN-tf-fit.rsh) |
| HfO2 | 3.97 | 0.25188917 | [0.66](HfO2-ws.rsh) | [0.63](HfO2-tf.rsh) | — | — |
| AlN | 4.16 | 0.24038462 | [0.49](AlN-ws.rsh) | [0.55](AlN-tf.rsh) | — | — |
| ZnO | 3.46 | 0.28901734 | [0.78](ZnO-ws.rsh) | [0.69](ZnO-tf.rsh) | — | — |
| Al2O3 | 3.01 | 0.33222591 | [0.71](Al2O3-ws.rsh) | [0.66](Al2O3-tf.rsh) | — | — |
| MgO | 2.81 | 0.35587189 | [0.64](MgO-ws.rsh) | [0.63](MgO-tf.rsh) | [0.75](MgO-erfc-fit.rsh) | [0.72](MgO-tf-fit.rsh) |
| LiCl | 2.77 | 0.36101083 | [0.53](LiCl-ws.rsh) | [0.57](LiCl-tf.rsh) | — | — |
| NaCl | 2.29 | 0.43668122 | [0.49](NaCl-ws.rsh) | [0.54](NaCl-tf.rsh) | [0.63](NaCl-erfc-fit.rsh) | [0.64](NaCl-tf-fit.rsh) |
| LiF | 1.86 | 0.53763441 | [0.68](LiF-ws.rsh) | [0.64](LiF-tf.rsh) | [0.80](LiF-erfc-fit.rsh) | [0.83](LiF-tf-fit.rsh) |
| H2O | 1.68 | 0.59523810 | [0.55](H2O-ws.rsh) | [0.58](H2O-tf.rsh) | [0.52](H2O-erfc-fit.rsh) | [0.53](H2O-tf-fit.rsh) |
| Ar | 1.66 | 0.60240964 | [0.52](Ar-ws.rsh) | [0.56](Ar-tf.rsh) | [0.72](Ar-erfc-fit.rsh) | [0.73](Ar-tf-fit.rsh) |
| Ne | 1.21 | 0.82644628 | [0.61](Ne-ws.rsh) | [0.61](Ne-tf.rsh) | [0.83](Ne-erfc-fit.rsh) | [0.89](Ne-tf-fit.rsh) |
