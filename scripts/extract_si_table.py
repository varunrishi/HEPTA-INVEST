#!/usr/bin/env python3
"""
extract_si_table.py
Build HEPTA-INVEST15.csv and HEPTA-INVEST44.csv from Table S1 in the
Supporting Information (data/jz5c00827_si_001.pdf).

All values are EOM-CCSD/cc-pVDZ from the published paper:
  Rishi et al., J. Phys. Chem. Lett. 2025, DOI: 10.1021/acs.jpclett.5c00827

Columns reproduced from Table S1:
  delta_EST_eV, E_S1_eV, E_T1_eV, CT_S1, CT_T1, Om_S1, Om_T1,
  percent_R1_S1, percent_R1_T1

Usage (from repo root):
    python scripts/extract_si_table.py
"""

from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent

# ---------------------------------------------------------------------------
# Table S1 data — all values from the published SI (EOM-CCSD/cc-pVDZ)
# Columns: molecule, sub1, sub2, sub3, delta_EST, E_S1, E_T1,
#          CT_S1, CT_T1, Om_S1, Om_T1, R1_S1, R1_T1
# ---------------------------------------------------------------------------

RAW = [
    # ── Monosubstituted (15) ────────────────────────────────────────────────
    # molecule          s1      s2    s3   dEST   ES1   ET1  CTS1  CTT1  OmS1 OmT1  R1S1   R1T1
    ("2T-7N-CN",       "CN",   None, None, -0.12, 2.75, 2.87, 0.88, 0.85, 0.77, 0.78, 89.23, 90.50),
    ("2T-7N-CF3",      "CF3",  None, None, -0.15, 2.81, 2.96, 0.88, 0.86, 0.77, 0.79, 89.30, 90.52),
    ("2T-7N-COOH",     "COOH", None, None, -0.12, 2.72, 2.84, 0.88, 0.85, 0.77, 0.78, 89.29, 90.59),
    ("2T-7N-COMe",     "COMe", None, None, -0.13, 2.74, 2.87, 0.88, 0.85, 0.77, 0.78, 89.28, 90.53),
    ("2T-7N-CHO",      "CHO",  None, None, -0.12, 2.72, 2.85, 0.88, 0.85, 0.77, 0.78, 89.26, 90.54),
    ("2T-7N-F",        "F",    None, None, -0.17, 3.05, 3.22, 0.88, 0.86, 0.78, 0.79, 89.36, 90.60),
    ("2T-7N",          "H",    None, None, -0.17, 2.83, 3.00, 0.88, 0.87, 0.77, 0.79, 89.27, 90.46),
    ("2T-7N-Ph",       "Ph",   None, None, -0.17, 2.87, 3.03, 0.88, 0.87, 0.77, 0.78, 89.27, 90.42),
    ("2T-7N-OMe",      "OMe",  None, None, -0.12, 3.16, 3.27, 0.88, 0.84, 0.78, 0.79, 89.41, 90.79),
    ("2T-7N-OCF3",     "OCF3", None, None, -0.17, 3.05, 3.22, 0.88, 0.86, 0.78, 0.79, 89.38, 90.61),
    ("2T-7N-OH",       "OH",   None, None, -0.13, 3.16, 3.29, 0.88, 0.84, 0.78, 0.79, 89.41, 90.79),
    ("2T-7N-PH2",      "PH2",  None, None, -0.17, 2.88, 3.05, 0.88, 0.87, 0.77, 0.79, 89.29, 90.51),
    ("2T-7N-SH",       "SH",   None, None, -0.17, 2.98, 3.15, 0.88, 0.87, 0.78, 0.79, 89.33, 90.56),
    ("2T-7N-NH2",      "NH2",  None, None, -0.08, 3.25, 3.33, 0.87, 0.82, 0.78, 0.79, 89.43, 90.96),
    ("2T-7N-NMe2",     "NMe2", None, None, -0.05, 3.31, 3.36, 0.87, 0.81, 0.78, 0.79, 89.45, 91.02),
    # ── Disubstituted (13) ──────────────────────────────────────────────────
    ("2T-7N-CF3-CF3",  "CF3",  "CF3",  None,  -0.14, 2.79, 2.93, 0.87, 0.85, 0.77, 0.78, 89.33, 90.55),
    ("2T-7N-CF3-CN",   "CF3",  "CN",   None,  -0.13, 2.73, 2.86, 0.87, 0.85, 0.77, 0.78, 89.27, 90.51),
    ("2T-7N-CF3-F",    "CF3",  "F",    None,  -0.13, 3.02, 3.15, 0.88, 0.84, 0.78, 0.79, 89.39, 90.69),
    ("2T-7N-CF3-SH",   "CF3",  "SH",   None,  -0.14, 2.96, 3.10, 0.88, 0.85, 0.78, 0.79, 89.36, 90.66),
    ("2T-7N-CN-CN",    "CN",   "CN",   None,  -0.12, 2.68, 2.79, 0.87, 0.84, 0.77, 0.78, 89.21, 90.51),
    ("2T-7N-CN-F",     "CN",   "F",    None,  -0.09, 2.96, 3.05, 0.87, 0.83, 0.77, 0.79, 89.32, 90.67),
    ("2T-7N-CN-NH2",   "CN",   "NH2",  None,   0.03, 3.16, 3.13, 0.86, 0.79, 0.77, 0.79, 89.37, 91.05),
    ("2T-7N-CN-SH",    "CN",   "SH",   None,  -0.10, 2.90, 3.00, 0.87, 0.83, 0.77, 0.78, 89.29, 90.65),
    ("2T-7N-NH2-CF3",  "NH2",  "CF3",  None,  -0.02, 3.23, 3.25, 0.86, 0.80, 0.78, 0.79, 89.45, 91.08),
    ("2T-7N-NH2-F",    "NH2",  "F",    None,  -0.06, 3.50, 3.56, 0.87, 0.80, 0.78, 0.80, 89.53, 91.12),
    ("2T-7N-NH2-NH2",  "NH2",  "NH2",  None,   0.01, 3.66, 3.65, 0.87, 0.76, 0.78, 0.80, 89.61, 91.42),
    ("2T-7N-NH2-SH",   "NH2",  "SH",   None,  -0.09, 3.39, 3.48, 0.88, 0.82, 0.78, 0.79, 89.48, 90.96),
    ("2T-7N-SH-SH",    "SH",   "SH",   None,  -0.18, 3.12, 3.30, 0.89, 0.87, 0.78, 0.79, 89.38, 90.57),
    # ── Trisubstituted (16) ─────────────────────────────────────────────────
    ("2T-7N-CF3-CF3-CN",    "CF3", "CF3", "CN",  -0.13, 2.71, 2.84, 0.87, 0.85, 0.77, 0.78, 89.27, 90.50),
    ("2T-7N-CF3-CF3-F",     "CF3", "CF3", "F",   -0.12, 3.00, 3.12, 0.87, 0.84, 0.78, 0.79, 89.41, 90.73),
    ("2T-7N-CF3-CF3-NH2",   "CF3", "CF3", "NH2",  0.00, 3.21, 3.21, 0.85, 0.80, 0.78, 0.79, 89.48, 91.13),
    ("2T-7N-CF3-CF3-SH",    "CF3", "CF3", "SH",  -0.13, 2.94, 3.07, 0.87, 0.85, 0.77, 0.79, 89.39, 90.70),
    ("2T-7N-CF3-CN-F",      "CF3", "CN",  "F",   -0.09, 2.93, 3.02, 0.87, 0.83, 0.77, 0.79, 89.33, 90.67),
    ("2T-7N-CF3-CN-NH2",    "CF3", "CN",  "NH2",  0.04, 3.14, 3.10, 0.85, 0.79, 0.77, 0.79, 89.39, 91.06),
    ("2T-7N-CF3-CN-SH",     "CF3", "CN",  "SH",  -0.10, 2.88, 2.98, 0.87, 0.83, 0.77, 0.78, 89.31, 90.67),
    ("2T-7N-CF3-NH2-NH2",   "CF3", "NH2", "NH2",  0.12, 3.64, 3.52, 0.86, 0.74, 0.78, 0.80, 89.64, 91.59),
    ("2T-7N-CN-CN-CN",      "CN",  "CN",  "CN",  -0.13, 2.62, 2.75, 0.87, 0.85, 0.77, 0.78, 89.17, 90.40),
    ("2T-7N-CN-CN-F",       "CN",  "CN",  "F",   -0.08, 2.88, 2.97, 0.87, 0.83, 0.77, 0.78, 89.27, 90.63),
    ("2T-7N-CN-CN-NH2",     "CN",  "CN",  "NH2",  0.04, 3.09, 3.04, 0.85, 0.79, 0.77, 0.79, 89.33, 91.03),
    ("2T-7N-CN-CN-SH",      "CN",  "CN",  "SH",  -0.09, 2.83, 2.92, 0.87, 0.84, 0.77, 0.78, 89.25, 90.62),
    ("2T-7N-NH2-NH2-CN",    "NH2", "NH2", "CN",   0.20, 3.54, 3.34, 0.84, 0.73, 0.78, 0.80, 89.50, 91.52),
    ("2T-7N-NH2-NH2-F",     "NH2", "NH2", "F",   -0.15, 3.95, 4.11, 0.89, 0.80, 0.79, 0.80, 89.74, 91.22),
    ("2T-7N-NH2-NH2-NH2",   "NH2", "NH2", "NH2", -0.27, 4.11, 4.38, 0.89, 0.90, 0.79, 0.80, 89.84, 90.86),
    ("2T-7N-NH2-NH2-SH",    "NH2", "NH2", "SH",  -0.08, 3.81, 3.88, 0.88, 0.79, 0.79, 0.80, 89.67, 91.18),
]

COLS = [
    "molecule", "substituent_1", "substituent_2", "substituent_3",
    "delta_EST_eV", "E_S1_eV", "E_T1_eV",
    "CT_S1", "CT_T1", "Om_S1", "Om_T1",
    "percent_R1_S1", "percent_R1_T1",
]


def sub_type(s1, s2, s3):
    if s2 is None:
        return "mono"
    if s3 is None:
        return "di"
    return "tri"


def build_df():
    rows = []
    for entry in RAW:
        mol, s1, s2, s3, dest, es1, et1, cts1, ctt1, oms1, omt1, r1s1, r1t1 = entry
        rows.append({
            "molecule":          mol,
            "substitution_type": sub_type(s1, s2, s3),
            "substituent_1":     s1,
            "substituent_2":     s2,
            "substituent_3":     s3,
            "in_benchmark":      sub_type(s1, s2, s3) == "mono",
            "method":            "EOM-CCSD",
            "delta_EST_eV":      dest,
            "E_S1_eV":           es1,
            "E_T1_eV":           et1,
            "CT_S1":             cts1,
            "CT_T1":             ctt1,
            "Om_S1":             oms1,
            "Om_T1":             omt1,
            "percent_R1_S1":     r1s1,
            "percent_R1_T1":     r1t1,
            "delta_CT":          round(cts1 - ctt1, 2),
        })
    return pd.DataFrame(rows)


def main():
    df = build_df()
    assert len(df) == 44, f"Expected 44 rows, got {len(df)}"

    data_dir = REPO_ROOT / "data"
    data_dir.mkdir(exist_ok=True)

    # HEPTA-INVEST44: all 44 molecules
    df.to_csv(data_dir / "HEPTA-INVEST44.csv", index=False)
    print(f"HEPTA-INVEST44: {len(df)} rows → data/HEPTA-INVEST44.csv")

    # HEPTA-INVEST15: monosubstituted only (15 molecules)
    df15 = df[df["in_benchmark"]].reset_index(drop=True)
    assert len(df15) == 15, f"Expected 15 benchmark rows, got {len(df15)}"
    df15.to_csv(data_dir / "HEPTA-INVEST15.csv", index=False)
    print(f"HEPTA-INVEST15: {len(df15)} rows → data/HEPTA-INVEST15.csv")

    print("\nHEPTA-INVEST15 (benchmark set):")
    print(df15[["molecule", "delta_EST_eV", "E_S1_eV", "E_T1_eV",
                "CT_S1", "CT_T1", "Om_S1", "percent_R1_S1"]].to_string(index=False))

    print("\nΔE_ST summary by substitution type:")
    print(df.groupby("substitution_type")["delta_EST_eV"].describe().round(3))


if __name__ == "__main__":
    main()
