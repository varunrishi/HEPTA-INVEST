# HEPTA-INVEST

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/)

Dataset and analysis code from:

> **Quantifying Design Principles for Light-Emitting Materials with Inverted Singlet–Triplet Energy Gaps**
>
> Varun Rishi, Ali Abou Taka, Hrant P. Hratchian, Laura M. McCaslin
> *Journal of Physical Chemistry Letters*, 2025, DOI: 10.1021/acs.jpclett.5c00827

---

## Overview

Organic molecules with **inverted singlet–triplet energy gaps (INVEST)** have the first excited singlet state (S₁) lying *below* the lowest triplet (T₁), enabling efficient reverse intersystem crossing and enhanced fluorescence. This repository provides:

- Curated quantum-chemical datasets for 44 heptazine-based INVEST molecules
- Raw Q-Chem and THEODORE/LibWFA output files for full reproducibility
- The analysis notebook that links molecular structure to ΔEST through an intramolecular charge-transfer (ICT) descriptor

**Key finding:** A strong linear correlation (R² > 0.94) exists between ΔEST and the degree of intramolecular charge transfer, quantified by the THEODORE CT index and the norm of the 1-particle transition density matrix (%R1). These physically meaningful descriptors provide a mechanistic foundation for ML-driven INVEST emitter design.

---

## Datasets

| File | Molecules | Method | Rows | Description |
|---|---|---|---|---|
| `data/HEPTA-INVEST15.csv` | 15 | EOM-CCSD/cc-pVDZ | 15 | Benchmark set: all monosubstituted heptazines |
| `data/HEPTA-INVEST44.csv` | 44 | EOM-CCSD/cc-pVDZ | 44 | Full set: mono-, di-, and tri-substituted heptazines |

Both datasets contain the values from **Table S1 of the Supporting Information** (the authoritative published values). Raw Q-Chem output files are included for full reproducibility.

See [`data/data_dictionary.md`](data/data_dictionary.md) for column definitions and units.

### Quick start

```python
import pandas as pd
import matplotlib.pyplot as plt

# Load the datasets
df44 = pd.read_csv("data/HEPTA-INVEST44.csv")   # all 44 molecules
df15 = pd.read_csv("data/HEPTA-INVEST15.csv")   # 15-molecule benchmark

# Molecules with inverted gaps (37 of 44 have delta_EST < 0)
invest = df44[df44["delta_EST_eV"] < 0]

# Reproduce the key ICT correlation from the paper (R² > 0.94)
plt.scatter(df15["CT_S1"], df15["delta_EST_eV"])
plt.xlabel("CT(S₁)  [THEODORE charge-transfer index]")
plt.ylabel("ΔE_ST  (eV)")
plt.title("ICT descriptor vs inverted singlet–triplet gap (HEPTA-INVEST15)")
plt.tight_layout()
plt.show()
```

---

## Repository Structure

```
HEPTA-INVEST/
├── data/
│   ├── HEPTA-INVEST15.csv        # 15-molecule EOM-CCSD benchmark
│   ├── HEPTA-INVEST44.csv        # 44-molecule full dataset (EOM-CCSD, Table S1)
│   ├── jz5c00827_si_001.pdf      # Published Supporting Information (source of truth)
│   ├── data_dictionary.md        # Column definitions and units
│   └── raw_data/
│       ├── monosub/              # Monosubstituted heptazines (15 molecules)
│       │   ├── eomccsd/          # EOM-CCSD: Q-Chem outputs, THEODORE analysis
│       │   └── tddft/            # TDDFT-CAM-B3LYP: Q-Chem outputs, LibWFA analysis
│       ├── disub/                # Disubstituted heptazines (13 molecules)
│       │   ├── eomccsd/
│       │   └── tddft/
│       └── trisub/               # Trisubstituted heptazines (16 molecules)
│           ├── eomccsd/
│           └── tddft/
│
└── scripts/
    ├── extract_si_table.py       # Parses Table S1 from SI PDF → canonical CSVs
    ├── build_dataset.py          # Extracts extended descriptors from raw Q-Chem files
    ├── intramolecularCT.ipynb    # Main analysis and figure notebook
    ├── extract_EE.py             # Parse excitation energies from Q-Chem TDDFT output
    └── extract_charges_delta.py  # Parse Mulliken charge deltas from Q-Chem output
```

Each molecule directory contains:
- `test.inp` / `test.out` — Q-Chem input and output files
- `*.xyz` — Optimized molecular geometry (Cartesian coordinates)
- `tden_summ.txt`, `OmFrag.txt`, `ehFrag.txt` — THEODORE transition density analysis
- `libwfa_summ.txt` — LibWFA excited-state analysis (TDDFT only)
- `ctnum_mulliken.om` — Mulliken charge-number analysis

---

## Substituents Studied

| Type | Electron-withdrawing | Electron-donating / Neutral |
|---|---|---|
| Monosubstituted | CF₃, CHO, CN, COMe, COOH, F, OCF₃ | NH₂, NMe₂, OH, OMe, Ph, PH₂, SH, H (parent) |
| Disubstituted | CF₃-CF₃, CF₃-CN, CF₃-F, CF₃-SH, CN-CN, CN-F, CN-SH, SH-SH | CN-NH₂, NH₂-CF₃, NH₂-F, NH₂-NH₂, NH₂-SH |
| Trisubstituted | CF₃-CF₃-CN, CF₃-CF₃-F, CF₃-CF₃-SH, CF₃-CN-F, CF₃-CN-SH, CN-CN-CN, CN-CN-F, CN-CN-SH | CF₃-CF₃-NH₂, CF₃-CN-NH₂, CF₃-NH₂-NH₂, CN-CN-NH₂, NH₂-NH₂-CN, NH₂-NH₂-F, NH₂-NH₂-NH₂, NH₂-NH₂-SH |

---

## Reproducing the Analysis

### 1. Install dependencies

```bash
pip install -r requirements.txt
```

> **Note:** The analysis notebook also requires [TheoDORE](https://theodore-qc.sourceforge.net/) (v3.1.1+) for rerunning THEODORE transition density analysis from scratch. The pre-computed CSV datasets do not require TheoDORE.

### 2. Regenerate the CSV datasets

**From the published SI table** (canonical values, matches the paper exactly):
```bash
python scripts/extract_si_table.py
```

**From raw Q-Chem/THEODORE output files** (higher precision, additional descriptors):
```bash
python scripts/build_dataset.py
```

### 3. Run the analysis notebook

```bash
jupyter notebook scripts/intramolecularCT.ipynb
```

The notebook reproduces all figures from the paper: the ICT vs ΔEST correlation, %R1 trends, and substituent comparisons.

---

## Computational Details

| Parameter | Value |
|---|---|
| High-level method | EOM-CCSD/cc-pVDZ |
| DFT method | TDDFT/CAM-B3LYP/cc-pVDZ |
| Software | Q-Chem 6.x |
| Geometry optimization | CAM-B3LYP/cc-pVDZ (ground state, S₀) |
| Excited-state analysis | THEODORE 3.1.1 (CT, Ω, %R1), LibWFA (dH-E, σH, σE) |

---

## Citation

If you use this dataset or code, please cite:

```bibtex
@article{rishi2025invest,
  title   = {Quantifying Design Principles for Light-Emitting Materials with
             Inverted Singlet--Triplet Energy Gaps},
  author  = {Rishi, Varun and Abou Taka, Ali and Hratchian, Hrant P. and McCaslin, Laura M.},
  journal = {Journal of Physical Chemistry Letters},
  year    = {2025},
  doi     = {10.1021/acs.jpclett.5c00827}
}
```

---

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
