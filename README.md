# Antibody Affinity Maturation Agent & In Silico Selection Engine

A pure Python computational antibody engineering, biophysical developability screening, and deep mutational scanning (DMS) optimization engine implementing:
- **Degenerate Codon Mutagenesis Library Design:**
  - Evaluates NNK, NDT, NNS, and DBK degenerate schemes.
  - Calculates theoretical DNA diversity ($N_{\text{codons}}^L$), unique amino acid diversity ($N_{\text{AAs}}^L$), stop codon frequency, and per-position Shannon entropy ($H = -\sum p_i \log_2 p_i$).
- **In Silico Binding Affinity ($\Delta\Delta G$ & $K_d$ Fold Improvement):**
  - Miyazawa-Jernigan pairwise statistical contact potentials across paratope-epitope interfaces:
    $$\Delta\Delta G = E_{\text{mut}} - E_{\text{wt}}$$
    $$\frac{K_{d,\text{mut}}}{K_{d,\text{wt}}} = \exp\left(\frac{\Delta\Delta G}{R \cdot T}\right) \quad (RT \approx 0.593\text{ kcal/mol at } 298\text{ K})$$
  - Negative $\Delta\Delta G$ values denote improved binding affinity.
- **Antibody Developability Index (DI):**
  - Evaluates Kyte-Doolittle Grand Average of Hydropathicity (GRAVY), formal net charge at physiological pH (7.4), and contiguous hydrophobic aggregation patch propensities.
- **Deep Mutational Scanning (DMS) Epistasis:**
  - Quantifies pairwise epistasis ($\epsilon = f_{12} - (f_1 + f_2)$) to classify synergistic ($\epsilon > +0.5$) vs antagonistic ($\epsilon < -0.5$) mutational coupling.
- **Phage / Yeast Display Biopanning Trajectory Analytics:**
  - Tracks round-over-round clonal enrichment, Shannon diversity loss, and population convergence.
- **High-Throughput Batch Variant CSV Processing:** Screens CDR-H3 variant libraries for affinity and developability liabilities.

Requires Python standard library only (zero external runtime dependencies).

---

## Biophysical & Mutagenesis Metrics

| Module | Primary Metric | Mathematical Formulation | Optimization Target |
|:-------|:---------------|:-------------------------|:--------------------|
| **Mutagenesis** | Shannon Entropy ($H$) | $H = -\sum p_i \log_2 p_i$ | Maximize amino acid diversity while eliminating stop codons (NDT strategy) |
| **Binding Affinity** | $\Delta\Delta G$ | $\sum_{i,j} \epsilon(A_{\text{mut}}, B) - \sum_{i,j} \epsilon(A_{\text{wt}}, B)$ | $\Delta\Delta G < 0\text{ kcal/mol}$ (tighter complex binding) |
| **Developability** | Developability Index | $\text{DI} = 1.0 - \text{penalties}(\text{GRAVY}, |\text{charge}| > 3, \text{agg})$ | $\text{DI} \ge 0.70$ (low aggregation & non-specific binding risk) |
| **Epistasis** | Coupling ($\epsilon$) | $\epsilon = \text{Fitness}_{12} - (\text{Fitness}_1 + \text{Fitness}_2)$ | $\epsilon > +0.5$ (synergistic beneficial mutations) |

---

## Features

- **Mutagenesis Library Optimizer:** Compares NNK vs NDT strategies to maximize functional sequence exploration.
- **Pareto Multi-Objective Ranking:** Discovers non-dominated antibody clones balancing affinity, humanness, and solubility.
- **Clonal Convergence Tracking:** Analyzes Next-Generation Sequencing (NGS) count matrices across biopanning selection rounds.
- **Batch CSV Processing:** High-throughput variant triage with automated developability flagging.

---

## Installation & Requirements

- Python 3.10+ (tested on 3.10, 3.11, 3.12)
- Zero external runtime dependencies. `pytest` is optional for running tests.

```bash
git clone https://github.com/abusuraihsakhri/antibody-affinity-maturation-agent.git
cd antibody-affinity-maturation-agent
```

---

## CLI Usage

### 1. Run Complete In Silico Affinity Maturation Demo
```bash
python cli.py --demo --json
```

### 2. Design Degenerate Mutagenesis Library
```bash
# Evaluate 4 positions with NDT strategy
python cli.py --library 4 NDT
```

### 3. Estimate Binding Free Energy Shift ($\Delta\Delta G$)
```bash
# Format: <wt_seq> <mut_seq> <epitope_seq>
python cli.py --ddg CARDGYYYFDYW CARDGWWYFDYW TRVRETYK
```

### 4. Batch Variant CSV Processing
```bash
python cli.py --batch sample.csv results.csv
```

---

## Python API Quickstart

```python
from antibody_maturation_agent import (
    design_mutagenesis_library,
    estimate_binding_ddg,
    evaluate_developability_index,
)

# 1. Design Mutagenesis Library
lib = design_mutagenesis_library(num_positions=4, strategy="NDT")
print(f"Unique Peptides: {lib.unique_aa_combinations}, Stop Codons: {lib.stop_codon_frequency_pct}%")

# 2. Binding Free Energy Shift
ddg, kd_fold = estimate_binding_ddg("CARDGYYYFDYW", "CARDGWWYFDYW", "TRVRETYK")
print(f"ddG: {ddg} kcal/mol, Kd Fold Improvement: {kd_fold}x")

# 3. Developability Check
dev_index = evaluate_developability_index("CARDGWWYFDYW")
print(f"Developability Index: {dev_index}")
```

---

## Running Tests

Run the test suite using standard `unittest` or `pytest`:

```bash
pytest -v
```

