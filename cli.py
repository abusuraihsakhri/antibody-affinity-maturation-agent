#!/usr/bin/env python3
"""
Antibody Affinity Maturation Agent - Command Line Interface (CLI)

Mutagenesis library design (NNK/NDT/NNS), in silico affinity maturation (ddG, Kd),
developability index, DMS epistasis, and biopanning convergence tracking.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from typing import List

from antibody_maturation_agent import (
    analyze_biopanning_trajectory,
    calculate_dms_log2_fitness,
    calculate_gravy_hydrophobicity,
    calculate_net_charge,
    calculate_pairwise_epistasis,
    design_mutagenesis_library,
    estimate_binding_ddg,
    evaluate_antibody_variants,
    evaluate_developability_index,
)



def run_demo_benchmark(json_out: bool = False) -> None:
    """Demonstrates complete in silico antibody affinity maturation pipeline."""
    # 1. Mutagenesis Library Design
    lib_nnk = design_mutagenesis_library(num_positions=4, strategy="NNK")
    lib_ndt = design_mutagenesis_library(num_positions=4, strategy="NDT")

    # 2. In Silico Variant Evaluation & Pareto Ranking
    wt_cdr3 = "CARDGYYYFDYW"
    epitope = "TRVRETYK"
    variants = [
        ("WT", "CARDGYYYFDYW"),
        ("VAR-01", "CARDGWWYFDYW"),  # Y102W
        ("VAR-02", "CARDGYYRFDYW"),  # Y103R
        ("VAR-03", "CARDGWWKFDYW"),  # Double mutant
        ("VAR-04", "CARDGDDDFDYW"),  # Poly-anionic (low developability)
    ]
    ranked = evaluate_antibody_variants(wt_cdr3, variants, epitope)

    # 3. DMS Epistasis Analysis
    epistasis = calculate_pairwise_epistasis(
        mut1_name="Y102W", fitness1=1.45,
        mut2_name="Y103R", fitness2=0.85,
        fitness_double=2.90  # > 1.45 + 0.85 = 2.30 -> synergistic (+0.60)
    )

    # 4. Biopanning Trajectory Tracking
    panning = analyze_biopanning_trajectory(
        round_counts=[
            {"WT": 500, "VAR-01": 20, "VAR-02": 15, "VAR-03": 10, "VAR-04": 25},
            {"WT": 300, "VAR-01": 80, "VAR-02": 60, "VAR-03": 95, "VAR-04": 10},
            {"WT": 80, "VAR-01": 250, "VAR-02": 180, "VAR-03": 450, "VAR-04": 2},
            {"WT": 10, "VAR-01": 310, "VAR-02": 190, "VAR-03": 820, "VAR-04": 0},
        ],
        target_concentrations_nm=[100.0, 20.0, 5.0, 1.0]
    )

    if json_out:
        out = {
            "library_design": [lib_nnk.to_dict(), lib_ndt.to_dict()],
            "variant_evaluations": [v.to_dict() for v in ranked],
            "dms_epistasis": epistasis.to_dict(),
            "biopanning_rounds": [r.to_dict() for r in panning]
        }
        print(json.dumps(out, indent=2))
        return

    print("=" * 76)
    print("   ANTIBODY AFFINITY MATURATION & SELECTION ANALYTICS DOSSIER        ")
    print("=" * 76)
    print(" 1. MUTAGENESIS LIBRARY DESIGN BENCHMARKS:")
    print("-" * 76)
    print(f"  NNK (4 positions): DNA Diversity: {lib_nnk.theoretical_dna_diversity:,} | Peptide Combinations: {lib_nnk.unique_aa_combinations:,} | Stop%: {lib_nnk.stop_codon_frequency_pct}% | Entropy: {lib_nnk.mean_shannon_entropy_bits} bits")
    print(f"  NDT (4 positions): DNA Diversity: {lib_ndt.theoretical_dna_diversity:,} | Peptide Combinations: {lib_ndt.unique_aa_combinations:,} | Stop%: {lib_ndt.stop_codon_frequency_pct}% | Entropy: {lib_ndt.mean_shannon_entropy_bits} bits")
    print("-" * 76)
    print(" 2. IN SILICO BINDING AFFINITY & PARETO MULTI-OBJECTIVE RANKING:")
    print("-" * 76)
    for v in ranked:
        pareto_mark = "[PARETO OPTIMAL]" if v.is_pareto_optimal else ""
        print(f"  {v.variant_id:8s} | ddG: {v.ddg_kcal_mol:6.2f} kcal/mol | Kd Fold: {v.kd_fold_improvement:5.1f}x | DevIndex: {v.developability_index:.2f} | Fitness: {v.composite_pareto_fitness:.2f} {pareto_mark}")
    print("-" * 76)
    print(" 3. DEEP MUTATIONAL SCANNING (DMS) EPISTASIS INTERACTION:")
    print("-" * 76)
    print(f"  Mutant 1: {epistasis.mut1} (F={epistasis.fitness_mut1:.2f})")
    print(f"  Mutant 2: {epistasis.mut2} (F={epistasis.fitness_mut2:.2f})")
    print(f"  Double  : {epistasis.mut1}+{epistasis.mut2} (Observed F={epistasis.fitness_double:.2f})")
    print(f"  Epistasis Score : {epistasis.epistasis_score:+.2f} ({epistasis.interaction_type})")
    print("-" * 76)
    print(" 4. BIOPANNING ROUND-OVER-ROUND SELECTION CONVERGENCE:")
    print("-" * 76)
    for r in panning:
        print(f"  Round {r.round_number} [{r.target_concentration_nm} nM target]: Diversity Entropy: {r.diversity_entropy_bits:.2f} bits | Convergence: {r.convergence_index*100:.1f}%")
        print(f"    Top Clones: {r.top_clones_enrichment}")
    print("=" * 76)


def interactive_cli() -> None:
    print("Antibody Affinity Maturation Interactive CLI. Type 'help' for commands, 'exit' to quit.\n")
    while True:
        try:
            line = input("ab-mature> ").strip()
        except (EOFError, KeyboardInterrupt):
            print("\nExiting.")
            break

        if not line:
            continue
        if line.lower() in ("exit", "quit"):
            break
        elif line.lower() == "help":
            print("Commands:")
            print("  demo                      - Run full affinity maturation demo dossier")
            print("  library <positions> [NNK/NDT/NNS] - Calculate degenerate library stats")
            print("  ddg <wt_seq> <mut_seq> <epitope>  - Estimate binding ddG and Kd fold")
            print("  dev <seq>                 - Calculate Developability Index")
            print("  exit                      - Quit CLI")
        elif line.lower() == "demo":
            run_demo_benchmark(False)
        elif line.lower().startswith("library "):
            parts = line.split()[1:]
            try:
                pos = int(parts[0])
                strat = parts[1] if len(parts) > 1 else "NNK"
                res = design_mutagenesis_library(pos, strat)
                print(f"Strategy: {res.strategy}, DNA: {res.theoretical_dna_diversity:,}, Peptides: {res.unique_aa_combinations:,}, Stops: {res.stop_codon_frequency_pct}%")
            except Exception as ex:
                print(f"Error: {ex}")
        elif line.lower().startswith("ddg "):
            parts = line.split()[1:]
            if len(parts) < 3:
                print("Usage: ddg <wt_seq> <mut_seq> <epitope>")
                continue
            try:
                ddg, kd = estimate_binding_ddg(parts[0], parts[1], parts[2])
                print(f"ddG: {ddg} kcal/mol, Kd Fold Improvement: {kd}x")
            except Exception as ex:
                print(f"Error: {ex}")
        elif line.lower().startswith("dev "):
            seq = line.split()[1]
            di = evaluate_developability_index(seq)
            print(f"Developability Index: {di}")
        else:
            print(f"Unknown command: {line}. Type 'help'.")


def process_batch(input_csv: str, output_csv: str) -> None:
    import csv
    with open(input_csv, mode="r", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    out_fields = fieldnames + ["developability_index", "hydrophobicity_gravy", "net_charge", "predicted_status"]
    out_rows = []
    for r in rows:
        row_dict = dict(r)
        seq = r.get("cdr3_sequence") or r.get("sequence") or "CARDGYYYFDYW"
        dev = evaluate_developability_index(seq)
        gravy = calculate_gravy_hydrophobicity(seq)
        charge = calculate_net_charge(seq)
        status = "FAVORABLE" if dev >= 0.70 else "BORDERLINE"

        row_dict["developability_index"] = dev
        row_dict["hydrophobicity_gravy"] = gravy
        row_dict["net_charge"] = charge
        row_dict["predicted_status"] = status
        out_rows.append(row_dict)

    with open(output_csv, mode="w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_fields)
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"Processed {len(out_rows)} variants -> {output_csv}")


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Antibody Affinity Maturation & In Silico Selection Analytics Agent")
    parser.add_argument("--demo", action="store_true", help="Execute complete affinity maturation demonstration")
    parser.add_argument("--interactive", "-i", action="store_true", help="Launch interactive CLI")
    parser.add_argument("--json", action="store_true", help="Output results in JSON format")
    parser.add_argument("--library", nargs="+", help="Mutagenesis Library Design: <num_positions> [strategy: NNK/NDT/NNS]")
    parser.add_argument("--ddg", nargs=3, metavar=("WT_SEQ", "MUT_SEQ", "EPITOPE"), help="Estimate binding ddG")
    parser.add_argument("--batch", "-b", nargs=2, metavar=("INPUT_CSV", "OUTPUT_CSV"), help="Batch process variant CSV")

    args = parser.parse_args(argv)

    if args.batch:
        process_batch(args.batch[0], args.batch[1])
        return 0
    elif args.library:
        pos = int(args.library[0])
        strat = args.library[1] if len(args.library) > 1 else "NNK"
        res = design_mutagenesis_library(pos, strat)
        if args.json:
            print(json.dumps(res.to_dict(), indent=2))
        else:
            print(f"Library Design [{res.strategy}, {res.num_positions} positions]:")
            print(f" Theoretical DNA Diversity   : {res.theoretical_dna_diversity:,}")
            print(f" Unique Peptide Combinations : {res.unique_aa_combinations:,}")
            print(f" Stop Codon Frequency        : {res.stop_codon_frequency_pct}%")
            print(f" Shannon Entropy             : {res.mean_shannon_entropy_bits} bits")
        return 0
    elif args.ddg:
        wt, mut, ep = args.ddg
        ddg, kd = estimate_binding_ddg(wt, mut, ep)
        print(f"WT: {wt} | Mut: {mut} | Epitope: {ep}")
        print(f"Estimated ddG : {ddg} kcal/mol ({'Tighter Binding' if ddg < 0 else 'Reduced Affinity'})")
        print(f"Kd Fold Ratio : {kd}x")
        return 0
    elif args.interactive:
        interactive_cli()
        return 0
    else:
        run_demo_benchmark(json_out=args.json)
        return 0


if __name__ == "__main__":
    sys.exit(main())

