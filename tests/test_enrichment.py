"""
Automated Pytest for antibody-affinity-maturation-agent Enrichment Modules.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent))

import pytest
from enrichment import (
    CdrMutagenesisLibraryDesignDiversityAnalysisEngine,
    StructuralModelingDockingIntegrationEngine,
    PhageDisplayYeastDisplaySelectionTrackingEngine,
    DeepMutationalScanningDmsAnalyticsEngine,
    KineticOptimizationSprbliIntegrationEngine,
    ImmunogenicityRiskAssessmentForEngineeredAntibodiesEngine,
    MachineLearningguidedAffinityPredictionEngine,
    DevelopabilityMultiattributeOptimizationEngine,
    AntibodyaffinitymaturationagentEnrichmentSuite,
    enrichment_suite,
)

def test_enrichment_suite_execution():
    suite = AntibodyaffinitymaturationagentEnrichmentSuite()
    res = suite.execute_all(primary_val=0.5, secondary_val=0.2)
    assert len(res) >= 1
    for k, v in res.items():
        assert v.status in ["OPTIMAL", "WARNING", "CRITICAL_ALERT"]
        assert isinstance(v.recommendations, list)

def test_enrichment_threshold_escalation():
    suite = AntibodyaffinitymaturationagentEnrichmentSuite()
    res = suite.execute_all(primary_val=10.0, secondary_val=5.0)
    for k, v in res.items():
        assert v.status in ["WARNING", "CRITICAL_ALERT"]
        assert len(v.alerts) > 0
