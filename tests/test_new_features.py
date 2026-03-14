"""Tests for all 17 new enhancements."""

import os
import json
import numpy as np
import pandas as pd
import networkx as nx
import anndata
import pytest

from sc_integrated_network.validation import validate_gwas, validate_ppi, generate_qc_report
from sc_integrated_network.coexpression import (
    coexpression_weights, differential_coexpression, _extract_dense_matrix,
)
from sc_integrated_network.network import (
    build_network, compute_centrality, random_walk_restart, _merge_multi_gwas,
)
from sc_integrated_network.community import (
    detect_communities, community_robustness, cross_validate_communities,
)
from sc_integrated_network.enrichment import run_enrichment
from sc_integrated_network.gene_mapping import (
    detect_id_type, build_mapper, harmonize_gene_ids,
)
from sc_integrated_network.export import (
    export_network, compute_stats, write_reproducibility_manifest,
    generate_html_report,
)
from sc_integrated_network.pipeline import run_pipeline


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def gwas_df():
    return pd.DataFrame({
        "gene": ["A", "B", "C", "D", "E"],
        "pval": [0.001, 0.01, 0.05, 0.5, 0.9],
    })


@pytest.fixture
def gwas_df2():
    return pd.DataFrame({
        "gene": ["A", "B", "C", "F"],
        "pval": [0.02, 0.001, 0.1, 0.005],
    })


@pytest.fixture
def ppi_df():
    return pd.DataFrame({
        "protein1": ["A", "A", "B", "C"],
        "protein2": ["B", "C", "C", "D"],
    })


@pytest.fixture
def ppi_with_scores():
    return pd.DataFrame({
        "protein1": ["A", "A", "B", "C"],
        "protein2": ["B", "C", "C", "D"],
        "combined_score": [900, 700, 500, 300],
    })


@pytest.fixture
def adata_obj():
    np.random.seed(0)
    X = np.random.rand(20, 5)
    obs = pd.DataFrame({
        "cell_type": (["TypeA"] * 10) + (["TypeB"] * 10),
    })
    var = pd.DataFrame(index=["A", "B", "C", "D", "E"])
    return anndata.AnnData(X=X, obs=obs, var=var)


@pytest.fixture
def adata_with_condition():
    np.random.seed(42)
    X = np.random.rand(40, 5)
    obs = pd.DataFrame({
        "cell_type": (["TypeA"] * 20) + (["TypeB"] * 20),
        "condition": (["case"] * 10 + ["control"] * 10) * 2,
    })
    var = pd.DataFrame(index=["A", "B", "C", "D", "E"])
    return anndata.AnnData(X=X, obs=obs, var=var)


@pytest.fixture
def tmp_data(gwas_df, ppi_df, adata_obj, tmp_path):
    gwas_path = tmp_path / "gwas.csv"
    ppi_path = tmp_path / "ppi.csv"
    adata_path = tmp_path / "data.h5ad"
    outdir = tmp_path / "output"

    gwas_df.to_csv(gwas_path, index=False)
    ppi_df.to_csv(ppi_path, index=False)
    adata_obj.write_h5ad(adata_path)

    return str(gwas_path), str(ppi_path), str(adata_path), str(outdir)


@pytest.fixture
def simple_graph():
    G = nx.Graph()
    G.add_nodes_from(["A", "B", "C", "D", "E"],
                     weight=3.0)
    G.add_edges_from([("A", "B"), ("A", "C"), ("B", "C"), ("C", "D")],
                     coexpression=0.5)
    return G


# ---------------------------------------------------------------------------
# #1 - Pathway enrichment
# ---------------------------------------------------------------------------

class TestEnrichment:
    def test_enrichment_fallback(self, simple_graph):
        comms = detect_communities(simple_graph)
        result = run_enrichment(simple_graph, comms)
        assert isinstance(result, dict)

    def test_enrichment_empty_graph(self):
        G = nx.Graph()
        result = run_enrichment(G)
        assert result == {}

    def test_enrichment_saves_files(self, simple_graph, tmp_path):
        comms = detect_communities(simple_graph)
        outdir = str(tmp_path / "enr_test")
        os.makedirs(outdir)
        run_enrichment(simple_graph, comms, outdir=outdir, prefix="test")
        assert os.path.exists(os.path.join(outdir, "test_enrichment_summary.json"))


# ---------------------------------------------------------------------------
# #2 - RWR gene prioritization
# ---------------------------------------------------------------------------

class TestRWR:
    def test_rwr_basic(self, simple_graph):
        scores = random_walk_restart(simple_graph)
        assert len(scores) == simple_graph.number_of_nodes()
        assert all(v >= 0 for v in scores.values())
        assert sum(scores.values()) > 0

    def test_rwr_with_seeds(self, simple_graph):
        scores = random_walk_restart(simple_graph, seed_genes=["A"])
        assert scores["A"] > scores["E"]  # seed should rank higher

    def test_rwr_empty_graph(self):
        G = nx.Graph()
        scores = random_walk_restart(G)
        assert scores == {}

    def test_rwr_sets_node_attribute(self, simple_graph):
        random_walk_restart(simple_graph)
        for node in simple_graph.nodes():
            assert "rwr_score" in simple_graph.nodes[node]


# ---------------------------------------------------------------------------
# #3 - Differential co-expression
# ---------------------------------------------------------------------------

class TestDifferentialCoexpression:
    def test_diff_coexpr_basic(self, adata_with_condition):
        result = differential_coexpression(
            adata_with_condition, ["A", "B", "C"],
            condition_col="condition", case_label="case", control_label="control")
        assert isinstance(result, dict)
        assert len(result) > 0
        for pair, vals in result.items():
            assert "case_corr" in vals
            assert "control_corr" in vals
            assert "diff" in vals
            assert "abs_diff" in vals

    def test_diff_coexpr_missing_column(self, adata_obj):
        with pytest.raises(ValueError, match="has no 'condition' column"):
            differential_coexpression(adata_obj, ["A", "B"])

    def test_diff_coexpr_missing_label(self, adata_with_condition):
        with pytest.raises(ValueError, match="No cells"):
            differential_coexpression(
                adata_with_condition, ["A", "B"],
                case_label="nonexistent")


# ---------------------------------------------------------------------------
# #4 - STRING confidence scoring
# ---------------------------------------------------------------------------

class TestStringScores:
    def test_build_with_string_scores(self, gwas_df, ppi_with_scores, adata_obj):
        G = build_network(gwas_df, ppi_with_scores, adata_obj,
                          coexpression=False, use_string_scores=True)
        for u, v, data in G.edges(data=True):
            assert "string_score" in data
            assert "composite_weight" in data
            assert 0.0 <= data["string_score"] <= 1.0


# ---------------------------------------------------------------------------
# #5 - Multiple GWAS integration
# ---------------------------------------------------------------------------

class TestMultiGWAS:
    def test_merge_two_gwas(self, gwas_df, gwas_df2):
        merged = _merge_multi_gwas([gwas_df, gwas_df2])
        # Unique genes: A, B, C, D, E, F = 6
        assert len(merged) == 6
        assert "pval_trait0" in merged.columns
        assert "pval_trait1" in merged.columns

    def test_build_with_multi_gwas(self, gwas_df, gwas_df2, ppi_df, adata_obj):
        G = build_network([gwas_df, gwas_df2], ppi_df, adata_obj, coexpression=False)
        assert G.number_of_nodes() > 0


# ---------------------------------------------------------------------------
# #6 - Centrality metrics
# ---------------------------------------------------------------------------

class TestCentrality:
    def test_centrality_basic(self, simple_graph):
        df = compute_centrality(simple_graph)
        assert isinstance(df, pd.DataFrame)
        assert len(df) == simple_graph.number_of_nodes()
        for col in ["degree", "betweenness", "closeness", "eigenvector", "pagerank"]:
            assert col in df.columns

    def test_centrality_empty_graph(self):
        G = nx.Graph()
        df = compute_centrality(G)
        assert len(df) == 0

    def test_centrality_sets_attributes(self, simple_graph):
        compute_centrality(simple_graph)
        for node in simple_graph.nodes():
            assert "pagerank" in simple_graph.nodes[node]
            assert "betweenness" in simple_graph.nodes[node]


# ---------------------------------------------------------------------------
# #7/#8/#9 - Parallel co-expression, sparse, pre-filter
# ---------------------------------------------------------------------------

class TestCoexpressionAdvanced:
    def test_sparse_matrix_handling(self, adata_obj):
        from scipy import sparse
        adata_sparse = adata_obj.copy()
        adata_sparse.X = sparse.csr_matrix(adata_sparse.X)
        weights = coexpression_weights(adata_sparse, ["A", "B", "C"])
        assert isinstance(weights, dict)
        assert len(weights) > 0

    def test_prefilter_ppi_genes(self, adata_obj):
        weights = coexpression_weights(adata_obj, ["A", "B", "C", "D", "E"],
                                       ppi_genes={"A", "B"})
        # Should only compute for A-B pair
        for pair in weights.keys():
            assert pair[0] in {"A", "B"} and pair[1] in {"A", "B"}

    def test_extract_dense(self, adata_obj):
        mat = _extract_dense_matrix(adata_obj, ["A", "B"])
        assert mat.shape == (20, 2)
        assert mat.dtype == np.float64


# ---------------------------------------------------------------------------
# #10 - HTML report
# ---------------------------------------------------------------------------

class TestHTMLReport:
    def test_html_report_generation(self, tmp_path):
        outdir = str(tmp_path / "html_test")
        os.makedirs(outdir)
        stats = {"all_cells": {"num_nodes": 5, "num_edges": 4, "density": 0.4,
                                "connected_components": 1, "avg_degree": 1.6,
                                "top_hub_genes": {"A": 3, "B": 2}}}
        path = generate_html_report(outdir, stats)
        assert os.path.exists(path)
        with open(path) as f:
            content = f.read()
        assert "sc-integrated-network" in content
        assert "5" in content  # num_nodes


# ---------------------------------------------------------------------------
# #11 - Reproducibility manifest
# ---------------------------------------------------------------------------

class TestReproducibility:
    def test_manifest_creation(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        os.makedirs(outdir, exist_ok=True)
        manifest = write_reproducibility_manifest(
            outdir,
            {"gwas": gwas_path, "ppi": ppi_path},
            {"pval_threshold": 0.05},
        )
        assert "timestamp" in manifest
        assert "package_versions" in manifest
        assert "input_files" in manifest
        assert "gwas" in manifest["input_files"]
        assert "sha256" in manifest["input_files"]["gwas"]
        assert os.path.exists(os.path.join(outdir, "run_metadata.json"))


# ---------------------------------------------------------------------------
# #13 - Progress bars (just test that tqdm fallback works)
# ---------------------------------------------------------------------------

class TestProgressBars:
    def test_tqdm_import(self):
        from sc_integrated_network.pipeline import HAS_TQDM, tqdm
        # Should work whether tqdm is installed or not
        result = list(tqdm([1, 2, 3], disable=True))
        assert result == [1, 2, 3]


# ---------------------------------------------------------------------------
# #14 - Gene ID mapping
# ---------------------------------------------------------------------------

class TestGeneMapping:
    def test_detect_ensembl(self):
        assert detect_id_type(["ENSG00000141510", "ENSG00000012048"]) == "ensembl"

    def test_detect_symbol(self):
        assert detect_id_type(["TP53", "BRCA1", "EGFR"]) == "symbol"

    def test_detect_entrez(self):
        assert detect_id_type(["7157", "672", "1956"]) == "entrez"

    def test_build_mapper(self):
        df = pd.DataFrame({
            "symbol": ["TP53", "BRCA1"],
            "ensembl": ["ENSG00000141510", "ENSG00000012048"],
            "entrez": ["7157", "672"],
        })
        mapper = build_mapper(df)
        assert mapper["symbol_to_ensembl"]["TP53"] == "ENSG00000141510"
        assert mapper["ensembl_to_symbol"]["ENSG00000012048"] == "BRCA1"
        assert mapper["symbol_to_entrez"]["TP53"] == "7157"

    def test_harmonize_no_conversion_needed(self, gwas_df, ppi_df, adata_obj):
        g, p, a = harmonize_gene_ids(gwas_df, ppi_df, adata_obj)
        # All are symbols — should be unchanged
        assert list(g["gene"]) == list(gwas_df["gene"])


# ---------------------------------------------------------------------------
# #15 - QC report
# ---------------------------------------------------------------------------

class TestQCReport:
    def test_qc_report_basic(self, gwas_df, ppi_df, adata_obj, tmp_path):
        outdir = str(tmp_path / "qc_test")
        report = generate_qc_report(gwas_df, ppi_df, adata_obj, outdir)
        assert "gwas" in report
        assert "ppi" in report
        assert "scrna" in report
        assert "overlap" in report
        assert report["gwas"]["total_genes"] == 5
        assert report["overlap"]["all_three"] > 0
        assert os.path.exists(os.path.join(outdir, "qc_report.json"))

    def test_qc_report_no_cell_type(self, gwas_df, ppi_df):
        np.random.seed(0)
        adata = anndata.AnnData(X=np.random.rand(10, 5),
                                var=pd.DataFrame(index=["A", "B", "C", "D", "E"]))
        report = generate_qc_report(gwas_df, ppi_df, adata, None)
        assert any("cell_type" in w for w in report["warnings"])


# ---------------------------------------------------------------------------
# #16 - Community robustness
# ---------------------------------------------------------------------------

class TestCommunityRobustness:
    def test_robustness_basic(self):
        # Build a graph with clear community structure
        G = nx.Graph()
        G.add_edges_from([("A", "B"), ("A", "C"), ("B", "C"),  # cluster 1
                          ("D", "E"), ("D", "F"), ("E", "F"),  # cluster 2
                          ("C", "D")])  # bridge
        result = community_robustness(G, n_permutations=10)
        assert "real_modularity" in result
        assert "z_score" in result
        assert "p_value" in result
        assert result["n_permutations"] <= 10

    def test_robustness_small_graph(self):
        G = nx.Graph()
        G.add_edge("A", "B")
        result = community_robustness(G, n_permutations=5)
        assert result["real_modularity"] == 0.0


# ---------------------------------------------------------------------------
# #17 - Cross-validation
# ---------------------------------------------------------------------------

class TestCrossValidation:
    def test_crossval_basic(self, gwas_df, ppi_df, adata_obj):
        G = build_network(gwas_df, ppi_df, adata_obj, coexpression=False)
        detect_communities(G)
        result = cross_validate_communities(
            G, adata_obj, gwas_df, ppi_df,
            cell_types=["TypeA", "TypeB"])
        assert "TypeA" in result
        assert "TypeB" in result
        for ct, vals in result.items():
            assert "mean_jaccard" in vals
            assert "shared_genes" in vals
            assert "reassigned_pct" in vals


# ---------------------------------------------------------------------------
# Full pipeline with new features
# ---------------------------------------------------------------------------

class TestFullPipelineNewFeatures:
    def test_pipeline_with_centrality_and_rwr(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        stats = run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            plot=False, coexpression=False, html_report=False,
            centrality=True, rwr=True,
        )
        assert os.path.exists(os.path.join(outdir, "centrality_all_cells.csv"))
        assert os.path.exists(os.path.join(outdir, "rwr_scores_all_cells.csv"))

    def test_pipeline_with_qc_and_manifest(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            plot=False, coexpression=False, html_report=False,
            qc_report=True,
        )
        assert os.path.exists(os.path.join(outdir, "qc_report.json"))
        assert os.path.exists(os.path.join(outdir, "run_metadata.json"))

    def test_pipeline_with_html_report(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            plot=False, coexpression=False, html_report=True,
        )
        assert os.path.exists(os.path.join(outdir, "report.html"))

    def test_pipeline_multi_gwas(self, tmp_data, gwas_df, tmp_path):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        gwas2_path = str(tmp_path / "gwas2.csv")
        pd.DataFrame({
            "gene": ["A", "B", "F"],
            "pval": [0.02, 0.001, 0.005],
        }).to_csv(gwas2_path, index=False)

        stats = run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            plot=False, coexpression=False, html_report=False,
            multi_gwas_paths=[gwas2_path],
        )
        assert stats["all_cells"]["num_nodes"] > 0

    def test_pipeline_cross_validation(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            cell_types=["TypeA", "TypeB"],
            plot=False, coexpression=False, html_report=False,
            cross_validation=True,
        )
        assert os.path.exists(os.path.join(outdir, "cross_validation.json"))
