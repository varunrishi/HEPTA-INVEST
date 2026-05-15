# Data Dictionary — HEPTA-INVEST Datasets

Both CSV files share the same 17-column schema. All values are from
**Table S1 of the Supporting Information** (`jz5c00827_si_001.pdf`) and
correspond to **EOM-CCSD/cc-pVDZ** calculations.

---

## Identifier columns

| Column | Type | Description |
|---|---|---|
| `molecule` | str | Molecule directory identifier, e.g. `2T-7N-CF3`. The unsubstituted parent heptazine is `2T-7N`. |
| `substitution_type` | str | `mono`, `di`, or `tri` — number of substituents on the heptazine core |
| `substituent_1` | str | First substituent. `H` denotes the unsubstituted parent. |
| `substituent_2` | str | Second substituent (di/tri only; blank for mono) |
| `substituent_3` | str | Third substituent (tri only; blank for mono and di) |
| `in_benchmark` | bool | `True` for all 15 monosubstituted molecules (the HEPTA-INVEST15 benchmark set) |
| `method` | str | `EOM-CCSD` — all rows use the high-level coupled-cluster method |

---

## Excitation energies and singlet–triplet gap

| Column | Units | Description |
|---|---|---|
| `delta_EST_eV` | eV | S₁–T₁ energy gap: `E_S1 − E_T1`. **Negative = inverted gap (INVEST).** 37 of 44 molecules have inverted gaps; the 7 exceptions are mixed-substituent systems with competing electron-donating/withdrawing groups. |
| `E_S1_eV` | eV | Vertical excitation energy of the first excited singlet state (S₁) |
| `E_T1_eV` | eV | Vertical excitation energy of the first excited triplet state (T₁) |

---

## THEODORE charge-transfer descriptors

| Column | Units | Description |
|---|---|---|
| `CT_S1` | dimensionless | **THEODORE charge-transfer index for S₁.** The primary ICT descriptor. Quantifies the fraction of the excitation that involves charge transfer between molecular fragments. Higher CT → stronger intramolecular charge-transfer character. |
| `CT_T1` | dimensionless | THEODORE charge-transfer index for T₁ |
| `delta_CT` | dimensionless | `CT_S1 − CT_T1`. Difference in ICT character between S₁ and T₁. Strongly correlated with `delta_EST_eV` (R² > 0.94). |
| `Om_S1` | dimensionless | THEODORE Ω (electron-hole overlap integral) for S₁. Related to the squared norm of the 1-particle transition density matrix: Ω ≈ ‖γ‖². |
| `Om_T1` | dimensionless | Ω for T₁ |

---

## EOM-CCSD excitation character

| Column | Units | Description |
|---|---|---|
| `percent_R1_S1` | % | Single-excitation character of S₁: R1² × 100. The deviation from 100% quantifies the double-excitation (R2²) contribution, which drives the inverted gap mechanism. |
| `percent_R1_T1` | % | Single-excitation character of T₁. Consistently higher than `percent_R1_S1` across all molecules, reflecting the greater double-excitation character of S₁. |

---

## Notes

**Molecules with positive ΔEST (non-INVEST at EOM-CCSD):**

| Molecule | ΔEST (eV) |
|---|---|
| 2T-7N-CN-NH₂ | +0.03 |
| 2T-7N-NH₂-NH₂ | +0.01 |
| 2T-7N-CF₃-CF₃-NH₂ | 0.00 |
| 2T-7N-CF₃-CN-NH₂ | +0.04 |
| 2T-7N-CF₃-NH₂-NH₂ | +0.12 |
| 2T-7N-CN-CN-NH₂ | +0.04 |
| 2T-7N-NH₂-NH₂-CN | +0.20 |

These represent cases where strong electron-donating NH₂ groups compete with withdrawing groups, altering the relative double-excitation character of S₁ and T₁.

**Extended descriptors:** `scripts/build_dataset.py` extracts additional raw descriptors from the Q-Chem and THEODORE output files (higher-precision energies, PR, RMSeh, norm_1TDM, LibWFA dH-E, σH, σE) not included in the published table.

**Source of truth:** All values in these CSVs match the published Supporting Information exactly. Run `python scripts/extract_si_table.py` to regenerate them.
