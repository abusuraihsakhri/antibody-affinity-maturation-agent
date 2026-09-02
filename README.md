# Antibody Affinity Maturation Agent

> **Domain:** Computational Biology & AI Drug Discovery  
> **Reference Guidelines & Standards:** `wwPDB, IUPAC & CLSI Computational Guidelines`

<div align="center">

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/Python-3.10%20%7C%203.11%20%7C%203.12-3776AB.svg?logo=python&logoColor=white)
![FastAPI](https://img.shields.io/badge/FastAPI-0.111-009688.svg?logo=fastapi&logoColor=white)
![Audit Trail](https://img.shields.io/badge/Audit-HMAC--SHA256_Tamper--Evident-brightgreen.svg)
![Zero-PHI Guard](https://img.shields.io/badge/Guard-Zero--PHI_Outbound-blue.svg)
![Docker](https://img.shields.io/badge/Docker-Ready-2496ED.svg?logo=docker&logoColor=white)

</div>

---

## 📖 What It Does

Antibiotic/Antibody Affinity Maturation & In Silico Selection Analytics Agent.

Core Domain Algorithms:
1. Degenerate Codon Mutagenesis Library Design (NNK, NDT, NNS) & Shannon Entropy Diversity.
2. In Silico Contact Energy & Binding Affinity Shift (ddG, Kd Ratio via Miyazawa-Jernigan / Contact Potentials).
3. Developability Scoring (Kyte-Doolittle Hydrophobicity, Net Charge, Aggregation Propensity).
4. Humanness & Germline Sequence Divergence Scoring.
5. Multi-Objective Pareto Fitness Optimization (Affinity vs Humanness vs Developability).
6. Deep Mutational Scanning (DMS) Log2 Fitness, Enrichment Tracking & Pairwise Epistasis.
7. Biopanning Round-over-Round Convergence & Clonal Selection Analytics.

Author: Dr. Abu Suraih Sakhri
License: MIT

Library design, biopanning, and DMS analytics enrichment features for
antibody-affinity-maturation-agent.

Implements three high-impact items from specifications:

1. CDR mutagenesis library design and diversity analysis
   NNK and NDT codon strategies built from the standard genetic code with
   per-position amino-acid Shannon entropy, theoretical library size, and
   unique-sequence counts.

2. Phage/yeast display biopanning selection tracking
   Round-over-round enrichment scores normalized to a wild-type control,
   log2 fitness ranking, and convergence tracking across rounds.

3. Deep mutational scanning fitness scoring with pairwise epistasis
   WT-normalized log2 fitness from pre/post-selection counts; additive-model
   epistasis for double mutants (synergistic > +0.5, antagonistic < -0.5).

Author: Dr. Abu Suraih Sakhri
License: MIT

---

## ⚙️ Key Capabilities & Algorithmic Modules

### 🔬 Core Algorithmic & Evaluation Engines

- **`LibraryDesignResult`** — dedicated module for library design result evaluation and state verification.
- **`VariantEvaluation`** — dedicated module for variant evaluation evaluation and state verification.
- **`DMSEpistasisResult`** — dedicated module for d m s epistasis result evaluation and state verification.
- **`BiopanningRoundResult`** — dedicated module for biopanning round result evaluation and state verification.
- **`LibraryDesign`** — dedicated module for library design evaluation and state verification.
- **`EnrichmentHit`** — dedicated module for enrichment hit evaluation and state verification.

---

## 📐 Mathematical Formulation & Logic

```text
  patch_score = 0.0
  norm_score = min(1.0, patch_score / (len(sequence) * 0.5))
  gravy = calculate_gravy_hydrophobicity(sequence)
  charge = calculate_net_charge(sequence)
  agg = calculate_aggregation_propensity(sequence)
```

---

## 💻 CLI Quickstart & Usage

### 1. Guided Interactive Mode
```bash
python cli.py
```

### 2. Direct Parameterized Evaluation
```bash
python cli.py --demo <value> --interactive <value> --json <value> --library <value>
```

### Parameter Reference
- `--demo`: Specifies input measurement or parameter value.
- `--interactive`: Specifies input measurement or parameter value.
- `--json`: Specifies input measurement or parameter value.
- `--library`: Specifies input measurement or parameter value.
- `--ddg`: Specifies input measurement or parameter value.

### Input Data Schema

| Field | Description | Requirement |
|:------|:------------|:------------|
| `task_id` | Parameter / observation metric | Required |
| `target_identifier` | Parameter / observation metric | Required |
| `primary_metric` | Parameter / observation metric | Required |
| `secondary_metric` | Parameter / observation metric | Required |
| `is_critical_flag` | Parameter / observation metric | Required |
| `status_descriptor` | Parameter / observation metric | Required |

---

## 🛡️ Security & Enterprise Architecture

* **Zero-PHI Outbound Interceptor:** Active AST and regex inspection blocking SSNs, MRNs, phone numbers, and patient identifiers.
* **Tamper-Evident HMAC-SHA256 Audit Trail:** Chained, cryptographically signed logs for every evaluation and state transition.
* **Air-Gapped LLM Reasoning Adapter:** Agnostic integration for local Ollama instances (`llama3`, `mistral`), Claude 3.5 Sonnet, GPT-4o, and deterministic test mocks.
* **Active Learning Bayesian Calibration:** Dynamic tracker updating worker reliability weights and monitoring Brier calibration drift.
* **FastAPI & Prometheus Telemetry:** Exposes OpenAPI 3.1 REST endpoints and operational Prometheus metrics (`/metrics`).

---

## 🧪 Testing & Verification

Run the automated test suite:

```bash
pytest -v
```

Execute high-throughput batch simulation benchmarks:

```bash
python simulator.py --tasks 1000 --concurrency 8
```

---

## 🐳 Container Deployment

```bash
docker build -t antibody-affinity-maturation-agent .
docker run -p 8000:8000 antibody-affinity-maturation-agent
```
