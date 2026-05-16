#!/usr/bin/env python3
"""
build_dataset.py
Generate HEPTA-INVEST15 and HEPTA-INVEST44 CSV datasets from raw
Q-Chem (test.out) and THEODORE/LibWFA output files.

Usage (from repo root):
    python scripts/build_dataset.py

Outputs:
    data/HEPTA-INVEST15.csv   – 15 monosubstituted heptazines, EOM-CCSD only
    data/HEPTA-INVEST44.csv   – 44 molecules × 2 methods (88 rows, long format)
"""

from pathlib import Path
import re
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent

# Molecules excluded from the benchmark (present in repo but not in HEPTA-INVEST15)
# They ARE included in HEPTA-INVEST44 if data exists.
BENCHMARK_EXCLUSIONS = {"2T-7N-NO", "2T-7N-NO2"}


# ── EOM-CCSD parsers ──────────────────────────────────────────────────────────

def parse_eomccsd_tden_summ(path: Path) -> dict:
    """
    Extract THEODORE descriptors for S1 and T1 from EOM-CCSD tden_summ.txt.

    State labels are truncated: 'nglets-1-1' = singlet S1, 'iplets-1-1' = triplet T1.
    """
    result = {}
    try:
        lines = path.read_text().splitlines()
        data_lines = [l for l in lines if l.strip() and not l.startswith("state") and not l.startswith("-")]
        singlets = [l for l in data_lines if "ng" in l]   # singlets
        triplets = [l for l in data_lines if "ip" in l]   # triplets
        for prefix, rows, label in [("S1", singlets, "S1"), ("T1", triplets, "T1")]:
            if not rows:
                continue
            cols = rows[0].split()
            # columns: state dE f Om POS PR CT COH CTnt PRNTO Z_HE RMSeh
            # f can be '-'
            result[f"E_{label}_eV_theo"] = float(cols[1])
            result[f"Om_{label}"]        = float(cols[3])
            result[f"PR_{label}"]        = float(cols[5])
            result[f"CT_{label}"]        = float(cols[6])
            result[f"COH_{label}"]       = float(cols[7])
            result[f"RMSeh_{label}"]     = float(cols[11])
    except Exception as e:
        print(f"  Warning: could not parse {path}: {e}")
    return result


def parse_eomccsd_test_out(path: Path) -> dict:
    """
    Extract from EOM-CCSD Q-Chem output:
      - E_S1, E_T1  (from 'Excitation energy = X.XXXX eV' lines)
      - percent_R1  (from 'R1^2 = X' lines, one per state: S1, S2, T1, T2)
      - norm_1TDM   (from 'Norm of one-particle transition density matrix / A->B:' lines)
    """
    result = {}
    try:
        text = path.read_text()

        # Excitation energies – appear as two blocks (singlets then triplets)
        ee_pattern = re.compile(r"Excitation energy\s*=\s*([\d.]+)\s*eV")
        ee_vals = [float(m) for m in ee_pattern.findall(text)]
        # Order: S1, S2, T1, T2
        if len(ee_vals) >= 1:
            result["E_S1_eV"] = ee_vals[0]
        if len(ee_vals) >= 3:
            result["E_T1_eV"] = ee_vals[2]

        # %R1 – one line per converged state (S1, S2, T1, T2)
        r1_pattern = re.compile(r"R1\^2\s*=\s*([\d.]+)")
        r1_vals = [float(m) for m in r1_pattern.findall(text)]
        if len(r1_vals) >= 1:
            result["percent_R1_S1"] = round(r1_vals[0] * 100, 4)
        if len(r1_vals) >= 3:
            result["percent_R1_T1"] = round(r1_vals[2] * 100, 4)

        # Norm of 1-TDM – 4 blocks (S1, S2, T1, T2); take A->B value
        norm_pattern = re.compile(
            r"Norm of one-particle transition density matrix:\s*\n\s*A->B:\s*([\d.]+)"
        )
        norm_vals = [float(m) for m in norm_pattern.findall(text)]
        if len(norm_vals) >= 1:
            result["norm_1TDM_S1"] = norm_vals[0]
        if len(norm_vals) >= 3:
            result["norm_1TDM_T1"] = norm_vals[2]

    except Exception as e:
        print(f"  Warning: could not parse {path}: {e}")
    return result


# ── TDDFT parsers ─────────────────────────────────────────────────────────────

def parse_tddft_libwfa_summ(path: Path) -> dict:
    """
    Extract excitation energies and LibWFA descriptors for S1 and T1
    from TDDFT libwfa_summ.txt.

    State labels: 'S_1' = first singlet (S1), 'T_1' = first triplet (T1).
    Columns: state dE(eV) f Om_ nu nunl PRNTO Z_HE dexc dH-E sigH sigE COV Corr p sigD sigA
    """
    result = {}
    try:
        lines = path.read_text().splitlines()
        data_lines = [l for l in lines if l.strip() and not l.startswith("state") and not l.startswith("-")]
        for target_label, out_label in [("S_1", "S1"), ("T_1", "T1")]:
            for line in data_lines:
                cols = line.split()
                if cols and cols[0] == target_label:
                    result[f"E_{out_label}_eV"]   = float(cols[1])
                    result[f"f_{out_label}"]       = float(cols[2]) if cols[2] != "-" else np.nan
                    result[f"PRNTO_{out_label}"]   = float(cols[6])
                    result[f"Z_HE_{out_label}"]    = float(cols[7])
                    result[f"dexc_{out_label}"]    = float(cols[8])
                    result[f"dH_E_{out_label}"]    = float(cols[9])
                    result[f"sigH_{out_label}"]    = float(cols[10])
                    result[f"sigE_{out_label}"]    = float(cols[11])
                    break
    except Exception as e:
        print(f"  Warning: could not parse {path}: {e}")
    return result


def parse_tddft_tden_summ(path: Path) -> dict:
    """
    Extract THEODORE CT descriptors for S1 and T1 from TDDFT tden_summ.txt
    (NTO analysis). The first 'Singlet' row → S1 character; first 'Triplet' → T1.
    Energy values in this file are NTO eigenvalue sums, not excitation energies.
    """
    result = {}
    try:
        lines = path.read_text().splitlines()
        data_lines = [l for l in lines if l.strip() and not l.startswith("state") and not l.startswith("-")]
        found_s1, found_t1 = False, False
        for line in data_lines:
            cols = line.split()
            if not cols:
                continue
            # columns: state dE f Om POS PR CT COH CTnt PRNTO Z_HE RMSeh
            if cols[0] == "Singlet" and not found_s1:
                result["Om_S1"]    = float(cols[3])
                result["PR_S1"]    = float(cols[5])
                result["CT_S1"]    = float(cols[6])
                result["COH_S1"]   = float(cols[7])
                result["RMSeh_S1"] = float(cols[11])
                found_s1 = True
            elif cols[0] == "Triplet" and not found_t1:
                result["Om_T1"]    = float(cols[3])
                result["PR_T1"]    = float(cols[5])
                result["CT_T1"]    = float(cols[6])
                result["COH_T1"]   = float(cols[7])
                result["RMSeh_T1"] = float(cols[11])
                found_t1 = True
            if found_s1 and found_t1:
                break
    except Exception as e:
        print(f"  Warning: could not parse {path}: {e}")
    return result


def parse_tddft_test_out(path: Path) -> dict:
    """
    Extract E_S1 and E_T1 from TDDFT Q-Chem output as a cross-check
    (primary source is libwfa_summ.txt; this is a fallback).
    """
    result = {}
    try:
        text = path.read_text()
        # Pattern: "Excited state N: excitation energy (eV) = X.XXXX\n...\nMultiplicity: Singlet/Triplet"
        pattern = re.compile(
            r"Excited state\s+\d+:\s+excitation energy \(eV\)\s*=\s*([\d.]+)"
            r".*?Multiplicity:\s*(\w+)",
            re.DOTALL,
        )
        triplet_eV = singlet_eV = None
        for energy, mult in pattern.findall(text):
            if mult == "Triplet" and triplet_eV is None:
                triplet_eV = float(energy)
            elif mult == "Singlet" and singlet_eV is None:
                singlet_eV = float(energy)
            if triplet_eV is not None and singlet_eV is not None:
                break
        if singlet_eV is not None:
            result["E_S1_eV"] = singlet_eV
        if triplet_eV is not None:
            result["E_T1_eV"] = triplet_eV
    except Exception as e:
        print(f"  Warning: could not parse {path}: {e}")
    return result


# ── Molecule name utilities ───────────────────────────────────────────────────

def parse_substituents(mol_name: str) -> list[str]:
    """Return list of substituent names from a molecule directory name.

    The unsubstituted parent (2T-7N) is treated as mono with substituent 'H'
    so it is included in the monosubstituted benchmark set.
    """
    if mol_name == "2T-7N":
        return ["H"]
    # Remove "2T-7N-" prefix and split remaining by "-"
    remainder = mol_name[len("2T-7N-"):]
    return remainder.split("-")


def sub_type_label(n_subs: int) -> str:
    return {1: "mono", 2: "di", 3: "tri"}.get(n_subs, f"{n_subs}-sub")


# ── Record collectors ─────────────────────────────────────────────────────────

def collect_eomccsd(sub_dir: str) -> list[dict]:
    """Collect EOM-CCSD records from monosub/disub/trisub eomccsd directories."""
    base = REPO_ROOT / "data" / "raw_data" / sub_dir / "eomccsd"
    records = []
    for mol_dir in sorted(base.iterdir()):
        if not mol_dir.is_dir():
            continue
        mol = mol_dir.name
        subs = parse_substituents(mol)
        print(f"  EOM-CCSD {mol}")

        rec = {
            "molecule":           mol,
            "substitution_type":  sub_type_label(len(subs)),
            "substituent_1":      subs[0] if len(subs) > 0 else np.nan,
            "substituent_2":      subs[1] if len(subs) > 1 else np.nan,
            "substituent_3":      subs[2] if len(subs) > 2 else np.nan,
            "in_benchmark":       (sub_dir == "monosub" and mol not in BENCHMARK_EXCLUSIONS),
            "method":             "EOM-CCSD",
        }

        tden = parse_eomccsd_tden_summ(mol_dir / "tden_summ.txt")
        tout = parse_eomccsd_test_out(mol_dir / "test.out")

        # Prefer test.out energies (more decimal places); fall back to THEODORE
        rec["E_S1_eV"]       = tout.get("E_S1_eV", tden.get("E_S1_eV_theo", np.nan))
        rec["E_T1_eV"]       = tout.get("E_T1_eV", tden.get("E_T1_eV_theo", np.nan))
        rec["delta_EST_eV"]  = round(rec["E_S1_eV"] - rec["E_T1_eV"], 6) if not (np.isnan(rec["E_S1_eV"]) or np.isnan(rec["E_T1_eV"])) else np.nan
        rec["f_S1"]          = np.nan   # not available from THEODORE for EOM-CCSD

        for key in ["Om_S1", "PR_S1", "CT_S1", "COH_S1", "RMSeh_S1",
                    "Om_T1", "PR_T1", "CT_T1", "COH_T1", "RMSeh_T1"]:
            rec[key] = tden.get(key, np.nan)

        rec["delta_CT"]       = round(rec["CT_S1"] - rec["CT_T1"], 6) if not (np.isnan(rec.get("CT_S1", np.nan)) or np.isnan(rec.get("CT_T1", np.nan))) else np.nan
        rec["percent_R1_S1"] = tout.get("percent_R1_S1", np.nan)
        rec["percent_R1_T1"] = tout.get("percent_R1_T1", np.nan)
        rec["norm_1TDM_S1"]  = tout.get("norm_1TDM_S1", np.nan)
        rec["norm_1TDM_T1"]  = tout.get("norm_1TDM_T1", np.nan)

        # LibWFA descriptors not available for EOM-CCSD
        for col in ["PRNTO_S1", "Z_HE_S1", "dexc_S1", "dH_E_S1", "sigH_S1", "sigE_S1",
                    "PRNTO_T1", "Z_HE_T1", "dexc_T1", "dH_E_T1", "sigH_T1", "sigE_T1"]:
            rec[col] = np.nan

        records.append(rec)
    return records


def collect_tddft(sub_dir: str) -> list[dict]:
    """Collect TDDFT records from monosub/disub/trisub tddft directories."""
    base = REPO_ROOT / "data" / "raw_data" / sub_dir / "tddft"
    records = []
    for mol_dir in sorted(base.iterdir()):
        if not mol_dir.is_dir():
            continue
        mol = mol_dir.name
        subs = parse_substituents(mol)
        print(f"  TDDFT     {mol}")

        s0_dir = mol_dir / "S0"

        rec = {
            "molecule":           mol,
            "substitution_type":  sub_type_label(len(subs)),
            "substituent_1":      subs[0] if len(subs) > 0 else np.nan,
            "substituent_2":      subs[1] if len(subs) > 1 else np.nan,
            "substituent_3":      subs[2] if len(subs) > 2 else np.nan,
            "in_benchmark":       (sub_dir == "monosub" and mol not in BENCHMARK_EXCLUSIONS),
            "method":             "TDDFT-CAM-B3LYP",
        }

        libwfa = parse_tddft_libwfa_summ(s0_dir / "libwfa_summ.txt")
        tden   = parse_tddft_tden_summ(s0_dir / "tden_summ.txt")

        rec["E_S1_eV"]      = libwfa.get("E_S1_eV", np.nan)
        rec["E_T1_eV"]      = libwfa.get("E_T1_eV", np.nan)
        rec["delta_EST_eV"] = round(rec["E_S1_eV"] - rec["E_T1_eV"], 6) if not (np.isnan(rec["E_S1_eV"]) or np.isnan(rec["E_T1_eV"])) else np.nan
        rec["f_S1"]         = libwfa.get("f_S1", np.nan)

        for key in ["Om_S1", "PR_S1", "CT_S1", "COH_S1", "RMSeh_S1",
                    "Om_T1", "PR_T1", "CT_T1", "COH_T1", "RMSeh_T1"]:
            rec[key] = tden.get(key, np.nan)

        rec["delta_CT"] = round(rec["CT_S1"] - rec["CT_T1"], 6) if not (np.isnan(rec.get("CT_S1", np.nan)) or np.isnan(rec.get("CT_T1", np.nan))) else np.nan

        # %R1 and norm_1TDM not available for TDDFT
        for col in ["percent_R1_S1", "percent_R1_T1", "norm_1TDM_S1", "norm_1TDM_T1"]:
            rec[col] = np.nan

        # LibWFA descriptors
        for key in ["PRNTO_S1", "Z_HE_S1", "dexc_S1", "dH_E_S1", "sigH_S1", "sigE_S1",
                    "PRNTO_T1", "Z_HE_T1", "dexc_T1", "dH_E_T1", "sigH_T1", "sigE_T1"]:
            rec[key] = libwfa.get(key, np.nan)

        records.append(rec)
    return records


# ── Main ──────────────────────────────────────────────────────────────────────

COLUMN_ORDER = [
    "molecule", "substitution_type", "substituent_1", "substituent_2", "substituent_3",
    "in_benchmark", "method",
    "E_S1_eV", "E_T1_eV", "delta_EST_eV", "f_S1",
    "Om_S1", "PR_S1", "CT_S1", "COH_S1", "RMSeh_S1",
    "Om_T1", "PR_T1", "CT_T1", "COH_T1", "RMSeh_T1",
    "delta_CT",
    "percent_R1_S1", "percent_R1_T1",
    "norm_1TDM_S1", "norm_1TDM_T1",
    "PRNTO_S1", "Z_HE_S1", "dexc_S1", "dH_E_S1", "sigH_S1", "sigE_S1",
    "PRNTO_T1", "Z_HE_T1", "dexc_T1", "dH_E_T1", "sigH_T1", "sigE_T1",
]


def main():
    records = []
    for sub_dir in ["monosub", "disub", "trisub"]:
        print(f"\n=== {sub_dir} ===")
        records.extend(collect_eomccsd(sub_dir))
        records.extend(collect_tddft(sub_dir))

    df = pd.DataFrame(records)[COLUMN_ORDER]

    data_dir = REPO_ROOT / "data"
    data_dir.mkdir(exist_ok=True)

    df.to_csv(data_dir / "HEPTA-INVEST44.csv", index=False)
    print(f"\nHEPTA-INVEST44: {len(df)} rows saved to data/HEPTA-INVEST44.csv")

    df15 = df[
        (df["substitution_type"] == "mono") &
        (df["method"] == "EOM-CCSD") &
        (df["in_benchmark"] == True)
    ].reset_index(drop=True)
    df15.to_csv(data_dir / "HEPTA-INVEST15.csv", index=False)
    print(f"HEPTA-INVEST15: {len(df15)} rows saved to data/HEPTA-INVEST15.csv")

    print("\nSample delta_EST_eV values (HEPTA-INVEST15, EOM-CCSD):")
    print(df15[["molecule", "E_S1_eV", "E_T1_eV", "delta_EST_eV", "CT_S1", "CT_T1", "delta_CT"]].to_string(index=False))


if __name__ == "__main__":
    main()
