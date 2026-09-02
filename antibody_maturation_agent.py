#!/usr/bin/env python3
"""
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
"""

from __future__ import annotations

import enum
import json
import math
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from itertools import combinations, product
from typing import Any, Callable, Dict, List, Optional, Sequence, Set, Tuple


# =====================================================================
# 1. BIOLOGICAL CONSTANTS & GENETIC CODE
# =====================================================================

STANDARD_GENETIC_CODE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Kyte-Doolittle hydropathy index
KYTE_DOOLITTLE: Dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2
}

# Isoelectric charges at pH 7.4
AA_CHARGES: Dict[str, float] = {
    "R": 1.0, "K": 1.0, "H": 0.1,
    "D": -1.0, "E": -1.0,
    "A": 0.0, "C": 0.0, "F": 0.0, "G": 0.0, "I": 0.0,
    "L": 0.0, "M": 0.0, "N": 0.0, "P": 0.0, "Q": 0.0,
    "S": 0.0, "T": 0.0, "V": 0.0, "W": 0.0, "Y": 0.0
}

# Simplified Miyazawa-Jernigan pairwise contact energy matrix (kcal/mol approximation)
# Negative values represent attractive contact potentials
MJ_CONTACT_ENERGIES: Dict[str, Dict[str, float]] = {
    "W": {"W": -3.2, "Y": -2.8, "F": -2.7, "L": -2.4, "I": -2.3, "R": -1.8, "K": -1.2, "D": -1.4, "E": -1.3},
    "Y": {"W": -2.8, "Y": -2.5, "F": -2.4, "L": -2.1, "I": -2.0, "R": -1.9, "K": -1.3, "D": -1.5, "E": -1.4},
    "F": {"W": -2.7, "Y": -2.4, "F": -2.3, "L": -2.2, "I": -2.1, "R": -1.5, "K": -1.0, "D": -1.1, "E": -1.0},
    "R": {"D": -3.5, "E": -3.2, "W": -1.8, "Y": -1.9, "F": -1.5, "R": 1.2, "K": 0.8},
    "K": {"D": -3.2, "E": -3.0, "W": -1.2, "Y": -1.3, "F": -1.0, "R": 0.8, "K": 1.0},
    "D": {"R": -3.5, "K": -3.2, "H": -2.0, "D": 1.2, "E": 1.0},
    "E": {"R": -3.2, "K": -3.0, "H": -1.8, "D": 1.0, "E": 1.2},
    "H": {"D": -2.0, "E": -1.8, "W": -1.5, "Y": -1.4, "F": -1.2},
}


# =====================================================================
# 2. DATA MODELS
# =====================================================================

@dataclass
class LibraryDesignResult:
    strategy: str
    num_positions: int
    theoretical_dna_diversity: int
    unique_aa_combinations: int
    mean_shannon_entropy_bits: float
    stop_codon_frequency_pct: float
    accessible_amino_acids: List[str]

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class VariantEvaluation:
    variant_id: str
    mutations: List[str]  # e.g. ["H:Y102W", "H:D52E"]
    ddg_kcal_mol: float
    kd_fold_improvement: float
    humanness_score: float
    developability_index: float
    gravy_hydrophobicity: float
    net_charge: float
    aggregation_propensity_score: float
    composite_pareto_fitness: float
    is_pareto_optimal: bool = False

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class DMSEpistasisResult:
    mut1: str
    mut2: str
    fitness_mut1: float
    fitness_mut2: float
    fitness_double: float
    epistasis_score: float
    interaction_type: str  # "Synergistic", "Antagonistic", "Additive"

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class BiopanningRoundResult:
    round_number: int
    target_concentration_nm: float
    top_clones_enrichment: Dict[str, float]
    diversity_entropy_bits: float
    convergence_index: float

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


# =====================================================================
# 3. DEGENERATE CODON MUTAGENESIS LIBRARY DESIGN
# =====================================================================

def get_degenerate_codons(strategy: str) -> List[str]:
    """Generates triplet codon sequences for degenerate DNA strategies."""
    strat = strategy.strip().upper()
    bases = "ACGT"
    if strat == "NNK":
        # N = A/C/G/T, N = A/C/G/T, K = G/T (32 codons, 20 AAs + 1 TAG stop)
        return [a + b + c for a in bases for b in bases for c in "GT"]
    elif strat == "NDT":
        # N = A/C/G/T, D = A/G/T, T = T (12 codons, 12 AAs, 0 stops)
        return [a + d + "T" for a in bases for d in "AGT"]
    elif strat == "NNS":
        # N = A/C/G/T, N = A/C/G/T, S = C/G (32 codons, 20 AAs + 1 stop)
        return [a + b + c for a in bases for b in bases for c in "CG"]
    elif strat == "DBK":
        # D = A/G/T, B = C/G/T, K = G/T (18 codons)
        return [d + b + k for d in "AGT" for b in "CGT" for k in "GT"]
    else:
        raise ValueError(f"Unsupported mutagenesis strategy '{strategy}'. Use NNK, NDT, NNS, or DBK.")


def design_mutagenesis_library(num_positions: int, strategy: str = "NNK") -> LibraryDesignResult:
    """
    Computes theoretical sequence diversity, accessible amino acid set,
    Shannon entropy, and stop codon burden across randomized CDR positions.
    """
    if num_positions <= 0:
        raise ValueError("Number of randomized positions must be >= 1.")

    codons = get_degenerate_codons(strategy)
    total_codons = len(codons)

    aa_counts: Dict[str, int] = {}
    stops = 0
    for c in codons:
        aa = STANDARD_GENETIC_CODE.get(c, "*")
        if aa == "*":
            stops += 1
        else:
            aa_counts[aa] = aa_counts.get(aa, 0) + 1

    unique_aas = sorted(aa_counts.keys())
    stop_freq = (stops / total_codons) * 100.0

    # Shannon Entropy H = -sum(p * log2(p))
    entropy = -sum((cnt / total_codons) * math.log2(cnt / total_codons) for cnt in aa_counts.values())

    theoretical_dna = total_codons ** num_positions
    unique_peptides = len(unique_aas) ** num_positions

    return LibraryDesignResult(
        strategy=strategy.upper(),
        num_positions=num_positions,
        theoretical_dna_diversity=theoretical_dna,
        unique_aa_combinations=unique_peptides,
        mean_shannon_entropy_bits=round(entropy, 4),
        stop_codon_frequency_pct=round(stop_freq, 2),
        accessible_amino_acids=unique_aas
    )


# =====================================================================
# 4. IN SILICO BINDING AFFINITY & ENERGY SCORING (ddG)
# =====================================================================

def compute_contact_energy(aa1: str, aa2: str) -> float:
    """Retrieves pairwise contact potential between two amino acids."""
    pair1 = MJ_CONTACT_ENERGIES.get(aa1, {})
    if aa2 in pair1:
        return pair1[aa2]
    pair2 = MJ_CONTACT_ENERGIES.get(aa2, {})
    if aa1 in pair2:
        return pair2[aa1]
    # Default hydrophobic / generic contact
    h1 = KYTE_DOOLITTLE.get(aa1, 0.0)
    h2 = KYTE_DOOLITTLE.get(aa2, 0.0)
    if h1 > 0 and h2 > 0:
        return -0.4 * math.sqrt(h1 * h2)
    return 0.0


def estimate_binding_ddg(
    wt_sequence: str,
    mut_sequence: str,
    target_epitope_sequence: str,
    contact_map: Optional[List[Tuple[int, int]]] = None
) -> Tuple[float, float]:
    """
    Estimates delta delta G (ddG in kcal/mol) and Kd fold improvement.
    ddG = E_mut - E_wt.
    Negative ddG indicates tighter binding affinity (favorable).
    Kd_mut / Kd_wt = exp(ddG / (R * T)) where R*T = 0.593 kcal/mol at 298K.
    """
    if len(wt_sequence) != len(mut_sequence):
        raise ValueError("WT and Mutant sequences must have equal length.")

    n_paratope = len(wt_sequence)
    n_epitope = len(target_epitope_sequence)

    # If no explicit contact map provided, assume adjacent interface alignment
    if contact_map is None:
        contacts = []
        for i in range(n_paratope):
            ep_idx = i % n_epitope
            contacts.append((i, ep_idx))
    else:
        contacts = contact_map

    e_wt = 0.0
    e_mut = 0.0

    for p_idx, e_idx in contacts:
        if p_idx < n_paratope and e_idx < n_epitope:
            wt_aa = wt_sequence[p_idx]
            mut_aa = mut_sequence[p_idx]
            ep_aa = target_epitope_sequence[e_idx]

            e_wt += compute_contact_energy(wt_aa, ep_aa)
            e_mut += compute_contact_energy(mut_aa, ep_aa)

    ddg = e_mut - e_wt
    # RT at 298.15 K = 0.592 kcal/mol
    rt = 0.592
    kd_fold = math.exp(-ddg / rt)  # > 1 means improved binding affinity

    return round(ddg, 3), round(kd_fold, 2)


# =====================================================================
# 5. DEVELOPABILITY & HUMANNESS SCORING
# =====================================================================

def calculate_gravy_hydrophobicity(sequence: str) -> float:
    """Grand Average of Hydropathicity (GRAVY) via Kyte-Doolittle scale."""
    if not sequence:
        return 0.0
    scores = [KYTE_DOOLITTLE.get(aa, 0.0) for aa in sequence]
    return round(sum(scores) / len(sequence), 3)


def calculate_net_charge(sequence: str) -> float:
    """Estimates net formal charge at physiological pH 7.4."""
    return round(sum(AA_CHARGES.get(aa, 0.0) for aa in sequence), 2)


def calculate_aggregation_propensity(sequence: str) -> float:
    """
    Approximates spatial aggregation propensity (SAP) based on consecutive
    hydrophobic patches (e.g. W, F, Y, L, I, V clusters).
    Score in range [0.0, 1.0] where lower is better developability.
    """
    if len(sequence) == 0:
        return 0.0

    hydrophobic_aas = {"W", "F", "Y", "L", "I", "V"}
    patch_score = 0.0
    current_run = 0

    for aa in sequence:
        if aa in hydrophobic_aas:
            current_run += 1
            patch_score += current_run * 0.2
        else:
            current_run = 0

    # Bounded score
    norm_score = min(1.0, patch_score / (len(sequence) * 0.5))
    return round(norm_score, 3)


def calculate_humanness_score(sequence: str, human_germline_ref: Optional[str] = None) -> float:
    """
    Computes sequence identity / humanness score against human germline reference.
    Returns value in [0.0, 1.0] (1.0 = fully human matching).
    """
    if not sequence:
        return 0.0
    if not human_germline_ref:
        # Default human consensus background
        human_favored = {"A", "S", "G", "T", "Y", "D", "E", "Q", "N", "L", "V"}
        favored_count = sum(1 for aa in sequence if aa in human_favored)
        return round(favored_count / len(sequence), 3)

    min_len = min(len(sequence), len(human_germline_ref))
    matches = sum(1 for i in range(min_len) if sequence[i] == human_germline_ref[i])
    return round(matches / float(max(len(sequence), len(human_germline_ref))), 3)


def evaluate_developability_index(sequence: str) -> float:
    """
    Composite Developability Index (DI) in [0.0, 1.0].
    Penalizes extreme hydrophobicity, severe net charges (|charge| > 4),
    and high aggregation patches.
    """
    gravy = calculate_gravy_hydrophobicity(sequence)
    charge = calculate_net_charge(sequence)
    agg = calculate_aggregation_propensity(sequence)

    di = 1.0
    # Penalty for extreme hydrophobicity (GRAVY > 0.5)
    if gravy > 0.5:
        di -= min(0.4, (gravy - 0.5) * 0.4)
    # Penalty for high aggregation propensity
    di -= agg * 0.3
    # Penalty for extreme net charge imbalance
    if abs(charge) > 3.0:
        di -= min(0.3, (abs(charge) - 3.0) * 0.1)

    return max(0.05, round(di, 3))


# =====================================================================
# 6. MULTI-OBJECTIVE PARETO OPTIMIZATION
# =====================================================================

def evaluate_antibody_variants(
    wt_sequence: str,
    variants: List[Tuple[str, str]],  # (variant_id, mut_sequence)
    target_epitope: str,
    human_ref: Optional[str] = None,
    weight_affinity: float = 0.5,
    weight_humanness: float = 0.25,
    weight_developability: float = 0.25
) -> List[VariantEvaluation]:
    """
    Evaluates a library of antibody variants on affinity ddG, humanness, and developability,
    ranking them via multi-objective composite Pareto fitness.
    """
    evaluations: List[VariantEvaluation] = []

    for var_id, mut_seq in variants:
        # Detect point mutations
        mut_list = []
        for i, (w_aa, m_aa) in enumerate(zip(wt_sequence, mut_seq), 1):
            if w_aa != m_aa:
                mut_list.append(f"{w_aa}{i}{m_aa}")

        ddg, kd_fold = estimate_binding_ddg(wt_sequence, mut_seq, target_epitope)
        humanness = calculate_humanness_score(mut_seq, human_ref)
        di = evaluate_developability_index(mut_seq)
        gravy = calculate_gravy_hydrophobicity(mut_seq)
        charge = calculate_net_charge(mut_seq)
        agg = calculate_aggregation_propensity(mut_seq)

        # Composite Fitness = w_aff * (-ddG) + w_hum * (humanness * 4) + w_dev * (di * 4)
        # Scaled so that 1 kcal/mol affinity gain is worth ~1 unit
        norm_aff = -ddg  # Lower ddG is higher fitness
        fitness = (weight_affinity * norm_aff) + (weight_humanness * humanness * 3.0) + (weight_developability * di * 3.0)

        evaluations.append(VariantEvaluation(
            variant_id=var_id,
            mutations=mut_list,
            ddg_kcal_mol=ddg,
            kd_fold_improvement=kd_fold,
            humanness_score=humanness,
            developability_index=di,
            gravy_hydrophobicity=gravy,
            net_charge=charge,
            aggregation_propensity_score=agg,
            composite_pareto_fitness=round(fitness, 3)
        ))

    # Identify Pareto optimal frontier (non-dominated on ddG, humanness, developability)
    for v1 in evaluations:
        dominated = False
        for v2 in evaluations:
            if v1 == v2:
                continue
            # v2 dominates v1 if v2 is >= on all objectives and strictly > on at least one
            if (v2.ddg_kcal_mol <= v1.ddg_kcal_mol and
                v2.humanness_score >= v1.humanness_score and
                v2.developability_index >= v1.developability_index):
                if (v2.ddg_kcal_mol < v1.ddg_kcal_mol or
                    v2.humanness_score > v1.humanness_score or
                    v2.developability_index > v1.developability_index):
                    dominated = True
                    break
        v1.is_pareto_optimal = not dominated

    return sorted(evaluations, key=lambda x: x.composite_pareto_fitness, reverse=True)


# =====================================================================
# 7. DEEP MUTATIONAL SCANNING (DMS) & PAIRWISE EPISTASIS
# =====================================================================

def calculate_dms_log2_fitness(
    count_post: int,
    total_post: int,
    count_pre: int,
    total_pre: int,
    wt_enrichment: float
) -> float:
    """
    Computes WT-normalized log2 fitness from pre- and post-selection sequencing counts.
    Fitness = log2( (count_post/total_post) / (count_pre/total_pre) / wt_enrichment )
    """
    if count_pre <= 0 or total_pre <= 0 or total_post <= 0 or wt_enrichment <= 0:
        return -10.0  # Lethal / depleted mutant floor

    freq_post = count_post / float(total_post)
    freq_pre = count_pre / float(total_pre)
    enrichment = freq_post / max(1e-9, freq_pre)
    norm_enrich = enrichment / wt_enrichment

    if norm_enrich <= 0:
        return -10.0
    return round(math.log2(norm_enrich), 3)


def calculate_pairwise_epistasis(
    mut1_name: str,
    fitness1: float,
    mut2_name: str,
    fitness2: float,
    fitness_double: float
) -> DMSEpistasisResult:
    """
    Additive model epistasis: epsilon = Fitness_double - (Fitness_1 + Fitness_2).
    - Synergistic: epsilon > +0.5
    - Antagonistic: epsilon < -0.5
    - Additive / Independent: -0.5 <= epsilon <= +0.5
    """
    epistasis = fitness_double - (fitness1 + fitness2)
    epistasis_val = round(epistasis, 3)

    if epistasis_val > 0.5:
        interaction = "Synergistic"
    elif epistasis_val < -0.5:
        interaction = "Antagonistic"
    else:
        interaction = "Additive"

    return DMSEpistasisResult(
        mut1=mut1_name,
        mut2=mut2_name,
        fitness_mut1=fitness1,
        fitness_mut2=fitness2,
        fitness_double=fitness_double,
        epistasis_score=epistasis_val,
        interaction_type=interaction
    )


# =====================================================================
# 8. BIOPANNING ROUND-OVER-ROUND CONVERGENCE
# =====================================================================

def analyze_biopanning_trajectory(
    round_counts: List[Dict[str, int]],
    target_concentrations_nm: List[float]
) -> List[BiopanningRoundResult]:
    """
    Tracks enrichment scores, sequence diversity entropy, and convergence
    across iterative rounds of phage/yeast display selection.
    """
    results: List[BiopanningRoundResult] = []
    n_rounds = len(round_counts)

    for r_idx in range(n_rounds):
        counts = round_counts[r_idx]
        total_counts = sum(counts.values())
        conc = target_concentrations_nm[r_idx] if r_idx < len(target_concentrations_nm) else 10.0

        if total_counts == 0:
            continue

        freqs = {k: v / float(total_counts) for k, v in counts.items()}
        entropy = -sum(p * math.log2(p) for p in freqs.values() if p > 0)

        # Convergence index = 1.0 - (Entropy / log2(N_clones))
        max_entropy = math.log2(len(counts)) if len(counts) > 1 else 1.0
        convergence = round(1.0 - (entropy / max_entropy), 3) if max_entropy > 0 else 1.0

        top_enrich = {k: round(v * 100.0, 2) for k, v in sorted(freqs.items(), key=lambda x: x[1], reverse=True)[:5]}

        results.append(BiopanningRoundResult(
            round_number=r_idx + 1,
            target_concentration_nm=conc,
            top_clones_enrichment=top_enrich,
            diversity_entropy_bits=round(entropy, 3),
            convergence_index=max(0.0, min(1.0, convergence))
        ))

    return results
