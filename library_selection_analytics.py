#!/usr/bin/env python3
"""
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
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import combinations, product
from typing import Dict, List, Optional, Sequence, Tuple

STANDARD_CODE: Dict[str, str] = {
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


def codon_strategy_table(strategy: str) -> List[str]:
    bases = "ACGT"
    strategy = strategy.upper()
    if strategy == "NNK":
        return [a + b + c for a in bases for b in bases for c in "GT"]
    if strategy == "NDT":
        return [a + d + t for a in bases for d in "AGT" for t in "T"]
    raise ValueError("supported strategies: NNK, NDT")


def amino_acid_set(codons: Sequence[str]) -> List[str]:
    return sorted({STANDARD_CODE[c] for c in codons if STANDARD_CODE[c] != "*"})


def shannon_entropy(probabilities: Sequence[float]) -> float:
    return -sum(p * math.log2(p) for p in probabilities if p > 0)


@dataclass(frozen=True)
class LibraryDesign:
    strategy: str
    positions: int
    theoretical_size: int
    unique_aa_sequences: int
    mean_aa_entropy_bits: float


def design_library(positions: int, strategy: str = "NNK") -> LibraryDesign:
    """Feature 1: degenerate-codon library statistics over m CDR positions."""
    codons = codon_strategy_table(strategy)
    aas = amino_acid_set(codons)
    counts: Dict[str, int] = {}
    for codon in codons:
        aa = STANDARD_CODE[codon]
        if aa != "*":
            counts[aa] = counts.get(aa, 0) + 1
    total_codons = len(codons)
    entropy = shannon_entropy([c / total_codons for c in counts.values()])
    return LibraryDesign(
        strategy=strategy,
        positions=positions,
        theoretical_size=len(codons) ** positions,
        unique_aa_sequences=len(aas) ** positions,
        mean_aa_entropy_bits=round(entropy, 4),
    )


@dataclass(frozen=True)
class EnrichmentHit:
    variant: str
    enrichment_ratio: float
    log2_fitness: float


class BiopanningTracker:
    """Feature 2: round-by-round enrichment relative to wild-type control."""

    def __init__(self, wt_id: str) -> None:
        self.wt_id = wt_id
        self.round_frequencies: List[Dict[str, float]] = []

    def add_round(self, frequencies: Dict[str, float]) -> None:
        total = sum(frequencies.values())
        if total <= 0:
            raise ValueError("round frequencies must sum to a positive value")
        self.round_frequencies.append({k: v / total for k, v in frequencies.items()})

    def enrichment_vs_round0(self) -> List[EnrichmentHit]:
        if len(self.round_frequencies) < 2:
            raise ValueError("need at least two rounds")
        first, last = self.round_frequencies[0], self.round_frequencies[-1]
        wt_shift = last.get(self.wt_id, 1e-12) / max(first.get(self.wt_id, 1e-12), 1e-12)
        hits: List[EnrichmentHit] = []
        for variant in set(first) | set(last):
            f0 = max(first.get(variant, 1e-12), 1e-12)
            fn = max(last.get(variant, 1e-12), 1e-12)
            ratio = (fn / f0) / wt_shift
            hits.append(EnrichmentHit(
                variant=variant,
                enrichment_ratio=round(ratio, 3),
                log2_fitness=round(math.log2(ratio), 3),
            ))
        return sorted(hits, key=lambda h: h.log2_fitness, reverse=True)

    def convergence_index(self, top_n: int = 5) -> float:
        """Fraction of the current top-N that was also top-N in the prior round."""
        hits_now = self.enrichment_vs_round0()[:top_n]
        prev_last = len(self.round_frequencies) - 2
        snapshot_freqs = list(self.round_frequencies[:prev_last + 1])
        tracker_prev = BiopanningTracker(self.wt_id)
        for freqs in snapshot_freqs:
            tracker_prev.add_round(freqs)
        hits_prev = {h.variant for h in tracker_prev.enrichment_vs_round0()[:top_n]}
        overlap = sum(1 for h in hits_now if h.variant in hits_prev)
        return round(overlap / top_n, 3)


def dms_fitness_scores(counts_pre: Dict[str, int], counts_post: Dict[str, int],
                       wt_id: str) -> Dict[str, float]:
    """Feature 3: WT-normalized log2 fitness from deep-sequencing counts."""
    n_pre = sum(counts_pre.values())
    n_post = sum(counts_post.values())
    wt_pre = max(counts_pre.get(wt_id, 1), 1) / n_pre
    wt_post = max(counts_post.get(wt_id, 1), 1) / n_post

    fitness: Dict[str, float] = {}
    for variant in set(counts_pre) | set(counts_post):
        v_pre = max(counts_pre.get(variant, 1), 1) / n_pre
        v_post = max(counts_post.get(variant, 1), 1) / n_post
        ratio = (v_post / v_pre) / (wt_post / wt_pre)
        fitness[variant] = round(math.log2(ratio), 3)
    return fitness


def classify_fitness(value: float) -> str:
    if value > 0.5:
        return "beneficial"
    if value < -0.5:
        return "deleterious"
    return "neutral"


def pairwise_epistasis(singles_fitness: Dict[str, float],
                       doubles_fitness: Dict[str, float]) -> List[Dict[str, object]]:
    """Additive-model epistasis: eps = f_AB - f_A - f_B."""
    results: List[Dict[str, object]] = []
    for pair in combinations(sorted(singles_fitness), 2):
        double_key = "".join(pair)
        if double_key not in doubles_fitness:
            continue
        eps = doubles_fitness[double_key] - sum(singles_fitness[m] for m in pair)
        kind = ("synergistic" if eps > 0.5 else
                "antagonistic" if eps < -0.5 else "approximately_additive")
        results.append({"double_variant": double_key, "epistasis": round(eps, 3),
                        "kind": kind})
    return results


def _demo() -> None:
    nnk_lib = design_library(positions=6, strategy="NNK")
    ndt_lib = design_library(positions=6, strategy="NDT")
    print({"NNK": {"theoretical": nnk_lib.theoretical_size,
                   "unique_aa": nnk_lib.unique_aa_sequences,
                   "entropy_bits_per_position": nnk_lib.mean_aa_entropy_bits}})
    print({"NDT": {"theoretical": ndt_lib.theoretical_size,
                   "unique_aa": ndt_lib.unique_aa_sequences}})

    tracker = BiopanningTracker(wt_id="WT")
    tracker.add_round({"WT": 500, "Y100F": 40, "S52P": 25, "D54N": 10, "G98A": 15})
    tracker.add_round({"WT": 480, "Y100F": 260, "S52P": 90, "D54N": 8, "G98A": 60})
    tracker.add_round({"WT": 300, "Y100F": 900, "S52P": 210, "G98A": 180, "D54N": 5})
    for hit in tracker.enrichment_vs_round0():
        print({"variant": hit.variant, "enrichment": hit.enrichment_ratio,
               "log2_fitness": hit.log2_fitness})
    print({"convergence_top5": tracker.convergence_index(top_n=3)})

    singles = dms_fitness_scores(
        counts_pre={"WT": 900, "A": 50, "B": 60},
        counts_post={"WT": 850, "A": 120, "B": 30}, wt_id="WT")
    doubles = dms_fitness_scores(
        counts_pre={"WT": 900, "AB": 45},
        counts_post={"WT": 850, "AB": 400}, wt_id="WT")
    print({k: classify_fitness(v) for k, v in singles.items()})
    print(pairwise_epistasis({"A": singles["A"], "B": singles["B"]},
                             {"AB": doubles["AB"]}))


if __name__ == "__main__":
    _demo()
