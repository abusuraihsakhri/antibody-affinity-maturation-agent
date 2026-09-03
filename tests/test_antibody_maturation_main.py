#!/usr/bin/env python3
"""
Comprehensive Unit Test Suite for Antibody Affinity Maturation Agent.
"""

import math
import unittest
from antibody_maturation_agent import (
    analyze_biopanning_trajectory,
    calculate_aggregation_propensity,
    calculate_dms_log2_fitness,
    calculate_gravy_hydrophobicity,
    calculate_humanness_score,
    calculate_net_charge,
    calculate_pairwise_epistasis,
    compute_contact_energy,
    design_mutagenesis_library,
    estimate_binding_ddg,
    evaluate_antibody_variants,
    evaluate_developability_index,
    get_degenerate_codons,
)


class TestMutagenesisLibraryDesign(unittest.TestCase):
    def test_nnk_codon_table(self):
        codons = get_degenerate_codons("NNK")
        self.assertEqual(len(codons), 32)
        # Verify only G and T at 3rd position
        self.assertTrue(all(c[2] in "GT" for c in codons))

    def test_ndt_codon_table(self):
        codons = get_degenerate_codons("NDT")
        self.assertEqual(len(codons), 12)
        # All 3rd positions are T
        self.assertTrue(all(c[2] == "T" for c in codons))

    def test_unsupported_strategy_raises(self):
        with self.assertRaises(ValueError):
            get_degenerate_codons("XYZ")

    def test_design_library_nnk(self):
        res = design_mutagenesis_library(num_positions=3, strategy="NNK")
        self.assertEqual(res.strategy, "NNK")
        self.assertEqual(res.theoretical_dna_diversity, 32 ** 3)
        self.assertEqual(res.unique_aa_combinations, 20 ** 3)
        self.assertAlmostEqual(res.stop_codon_frequency_pct, (1 / 32) * 100, delta=0.1)
        self.assertTrue(res.mean_shannon_entropy_bits > 4.0)

    def test_design_library_ndt_zero_stops(self):
        res = design_mutagenesis_library(num_positions=2, strategy="NDT")
        self.assertEqual(res.strategy, "NDT")
        self.assertEqual(res.stop_codon_frequency_pct, 0.0)
        self.assertEqual(res.unique_aa_combinations, 12 ** 2)

    def test_invalid_num_positions_raises(self):
        with self.assertRaises(ValueError):
            design_mutagenesis_library(num_positions=0)


class TestBindingFreeEnergy(unittest.TestCase):
    def test_identical_sequences_zero_ddg(self):
        wt = "CARDGYYYFDYW"
        ep = "TRVRETYK"
        ddg, kd = estimate_binding_ddg(wt, wt, ep)
        self.assertEqual(ddg, 0.0)
        self.assertEqual(kd, 1.0)

    def test_favorable_mutation_negative_ddg(self):
        wt = "CARDGAAAFDYW"
        mut = "CARDGWWYFDYW"  # Inserting high-contact Trp/Tyr against aromatic/basic target
        ep = "TRVRETYK"
        ddg, kd = estimate_binding_ddg(wt, mut, ep)
        self.assertTrue(ddg < 0.0)
        self.assertTrue(kd > 1.0)

    def test_mismatched_sequence_lengths_raises(self):
        with self.assertRaises(ValueError):
            estimate_binding_ddg("CARDG", "CARD", "EPITOPE")

    def test_custom_contact_map(self):
        wt = "CARD"
        mut = "CAWD"
        ep = "WXYZ"
        contacts = [(2, 0)]  # Contact between pos 2 (R->W) and epitope pos 0 (W)
        ddg, kd = estimate_binding_ddg(wt, mut, ep, contact_map=contacts)
        self.assertTrue(isinstance(ddg, float))
        self.assertTrue(kd > 0)


class TestDevelopabilityAndHumanness(unittest.TestCase):
    def test_gravy_hydrophobicity(self):
        hydrophobic_seq = "IILLVVFF"
        hydrophilic_seq = "RRKKDDEE"
        self.assertTrue(calculate_gravy_hydrophobicity(hydrophobic_seq) > 2.0)
        self.assertTrue(calculate_gravy_hydrophobicity(hydrophilic_seq) < -2.0)

    def test_net_charge(self):
        # 2 Arg (+2), 2 Lys (+2), 1 Asp (-1), 1 Glu (-1) -> net +2.0
        seq = "RRKKDEAA"
        self.assertEqual(calculate_net_charge(seq), 2.0)

    def test_aggregation_propensity(self):
        clustered = "WWWWWW"
        dispersed = "GSGSGS"
        self.assertTrue(calculate_aggregation_propensity(clustered) > calculate_aggregation_propensity(dispersed))

    def test_developability_index_bounds(self):
        good_seq = "GSGASGAYG"
        bad_seq = "WWWWLLLLIIII"
        di_good = evaluate_developability_index(good_seq)
        di_bad = evaluate_developability_index(bad_seq)
        self.assertTrue(0.05 <= di_good <= 1.0)
        self.assertTrue(0.05 <= di_bad <= 1.0)
        self.assertTrue(di_good > di_bad)

    def test_humanness_score_reference_matching(self):
        seq = "CARDGYYYFDYW"
        ref = "CARDGYYYFDYW"
        self.assertEqual(calculate_humanness_score(seq, ref), 1.0)

        partial_ref = "CARDGAAAFDYW"
        self.assertTrue(0.0 < calculate_humanness_score(seq, partial_ref) < 1.0)


class TestParetoOptimization(unittest.TestCase):
    def test_evaluate_variants_ranking(self):
        wt = "CARDGYYYFDYW"
        ep = "TRVRETYK"
        variants = [
            ("WT", "CARDGYYYFDYW"),
            ("MUT-A", "CARDGWWYFDYW"),
            ("MUT-B", "CARDGAAAFDYW")
        ]
        ranked = evaluate_antibody_variants(wt, variants, ep)
        self.assertEqual(len(ranked), 3)
        self.assertTrue(ranked[0].composite_pareto_fitness >= ranked[-1].composite_pareto_fitness)
        # At least one should be Pareto optimal
        self.assertTrue(any(v.is_pareto_optimal for v in ranked))


class TestDMSEpistasis(unittest.TestCase):
    def test_dms_log2_fitness_calculation(self):
        # 100 post / 10,000 total vs 10 pre / 10,000 total (10x enrichment, WT = 1.0x -> log2(10) ~ 3.32)
        fit = calculate_dms_log2_fitness(count_post=100, total_post=10000, count_pre=10, total_pre=10000, wt_enrichment=1.0)
        self.assertAlmostEqual(fit, 3.322, delta=0.01)

    def test_dms_depleted_mutant_floor(self):
        fit = calculate_dms_log2_fitness(count_post=0, total_post=10000, count_pre=50, total_pre=10000, wt_enrichment=1.0)
        self.assertEqual(fit, -10.0)

    def test_epistasis_synergistic(self):
        res = calculate_pairwise_epistasis("M1", 1.0, "M2", 1.0, fitness_double=3.0)
        # 3.0 - (1.0 + 1.0) = +1.0 > 0.5 -> Synergistic
        self.assertEqual(res.epistasis_score, 1.0)
        self.assertEqual(res.interaction_type, "Synergistic")

    def test_epistasis_antagonistic(self):
        res = calculate_pairwise_epistasis("M1", 1.0, "M2", 1.0, fitness_double=1.2)
        # 1.2 - 2.0 = -0.8 < -0.5 -> Antagonistic
        self.assertEqual(res.epistasis_score, -0.8)
        self.assertEqual(res.interaction_type, "Antagonistic")


class TestBiopanningConvergence(unittest.TestCase):
    def test_biopanning_trajectory_analysis(self):
        rounds = [
            {"CloneA": 100, "CloneB": 100, "CloneC": 100},
            {"CloneA": 500, "CloneB": 50, "CloneC": 20},
            {"CloneA": 950, "CloneB": 10, "CloneC": 0}
        ]
        concs = [100.0, 10.0, 1.0]
        results = analyze_biopanning_trajectory(rounds, concs)
        self.assertEqual(len(results), 3)
        # Diversity entropy should decrease over selection rounds
        self.assertTrue(results[0].diversity_entropy_bits > results[-1].diversity_entropy_bits)
        # Convergence index should increase
        self.assertTrue(results[-1].convergence_index > results[0].convergence_index)


class TestCLICommands(unittest.TestCase):
    def test_cli_demo_json(self):
        from cli import main
        import io
        from unittest.mock import patch
        with patch("sys.stdout", new=io.StringIO()) as fake_out:
            code = main(["--demo", "--json"])
            self.assertEqual(code, 0)
            self.assertIn("library_design", fake_out.getvalue())

    def test_cli_library(self):
        from cli import main
        code = main(["--library", "3", "NNK"])
        self.assertEqual(code, 0)

    def test_cli_batch(self):
        from cli import main
        import os
        import tempfile
        sample_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sample.csv")
        with tempfile.TemporaryDirectory() as tmpdir:
            out_file = os.path.join(tmpdir, "out_batch.csv")
            code = main(["--batch", sample_path, out_file])
            self.assertEqual(code, 0)
            self.assertTrue(os.path.exists(out_file))


if __name__ == "__main__":
    unittest.main()

