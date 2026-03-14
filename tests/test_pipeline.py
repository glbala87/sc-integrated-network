import os
import json
import numpy as np
import pandas as pd
import networkx as nx
import anndata
import pytest

from sc_integrated_network.pipeline import (
    _validate_gwas,
    _validate_ppi,
    _coexpression_weights,
    _build_network,
    _detect_communities,
    _compute_stats,
    _export_network,
    run_pipeline,
)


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
def ppi_df():
    return pd.DataFrame({
        "protein1": ["A", "A", "B", "C"],
        "protein2": ["B", "C", "C", "D"],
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
def tmp_data(gwas_df, ppi_df, adata_obj, tmp_path):
    gwas_path = tmp_path / "gwas.csv"
    ppi_path = tmp_path / "ppi.csv"
    adata_path = tmp_path / "data.h5ad"
    outdir = tmp_path / "output"

    gwas_df.to_csv(gwas_path, index=False)
    ppi_df.to_csv(ppi_path, index=False)
    adata_obj.write_h5ad(adata_path)

    return str(gwas_path), str(ppi_path), str(adata_path), str(outdir)


# ---------------------------------------------------------------------------
# Validation tests
# ---------------------------------------------------------------------------

class TestValidation:
    def test_validate_gwas_valid(self, gwas_df):
        result = _validate_gwas(gwas_df)
        assert len(result) == 5

    def test_validate_gwas_missing_column(self):
        df = pd.DataFrame({"gene": ["A"], "score": [0.1]})
        with pytest.raises(ValueError, match="missing required columns"):
            _validate_gwas(df)

    def test_validate_gwas_drops_na(self):
        df = pd.DataFrame({"gene": ["A", "B"], "pval": [0.01, np.nan]})
        result = _validate_gwas(df)
        assert len(result) == 1

    def test_validate_ppi_valid(self, ppi_df):
        result = _validate_ppi(ppi_df)
        assert len(result) == 4

    def test_validate_ppi_missing_column(self):
        df = pd.DataFrame({"source": ["A"], "target": ["B"]})
        with pytest.raises(ValueError, match="missing required columns"):
            _validate_ppi(df)


# ---------------------------------------------------------------------------
# Co-expression tests
# ---------------------------------------------------------------------------

class TestCoexpression:
    def test_coexpression_basic(self, adata_obj):
        weights = _coexpression_weights(adata_obj, ["A", "B", "C"])
        assert isinstance(weights, dict)
        assert len(weights) > 0
        for k, v in weights.items():
            assert 0.0 <= v <= 1.0

    def test_coexpression_single_gene(self, adata_obj):
        weights = _coexpression_weights(adata_obj, ["A"])
        assert weights == {}

    def test_coexpression_no_overlap(self, adata_obj):
        weights = _coexpression_weights(adata_obj, ["X", "Y"])
        assert weights == {}


# ---------------------------------------------------------------------------
# Network construction tests
# ---------------------------------------------------------------------------

class TestBuildNetwork:
    def test_build_basic(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, coexpression=False)
        assert G.number_of_nodes() == 5
        assert G.number_of_edges() == 4

    def test_build_with_pval_filter(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, pval_threshold=0.05,
                           coexpression=False)
        assert G.number_of_nodes() == 3

    def test_build_cell_type_specific(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, cell_type="TypeA",
                           coexpression=False)
        assert G.number_of_nodes() > 0

    def test_build_invalid_cell_type(self, gwas_df, ppi_df, adata_obj):
        with pytest.raises(ValueError, match="No cells found"):
            _build_network(gwas_df, ppi_df, adata_obj, cell_type="NonExistent",
                           coexpression=False)

    def test_build_with_coexpression(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, coexpression=True)
        for u, v, data in G.edges(data=True):
            assert "coexpression" in data


# ---------------------------------------------------------------------------
# Community detection tests
# ---------------------------------------------------------------------------

class TestCommunityDetection:
    def test_louvain(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, coexpression=False)
        comms = _detect_communities(G, method="louvain")
        assert len(comms) == G.number_of_nodes()
        for node in G.nodes():
            assert "community" in G.nodes[node]

    def test_greedy_modularity(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, coexpression=False)
        comms = _detect_communities(G, method="greedy_modularity")
        assert len(comms) == G.number_of_nodes()

    def test_empty_graph(self):
        G = nx.Graph()
        comms = _detect_communities(G)
        assert comms == {}

    def test_invalid_method(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, coexpression=False)
        with pytest.raises(ValueError, match="Unknown community method"):
            _detect_communities(G, method="invalid")


# ---------------------------------------------------------------------------
# Statistics tests
# ---------------------------------------------------------------------------

class TestStats:
    def test_compute_stats(self, gwas_df, ppi_df, adata_obj):
        G = _build_network(gwas_df, ppi_df, adata_obj, coexpression=False)
        comms = _detect_communities(G)
        stats = _compute_stats(G, comms)
        assert stats["num_nodes"] == 5
        assert stats["num_edges"] == 4
        assert "top_hub_genes" in stats
        assert "avg_degree" in stats
        assert "num_communities" in stats
        assert stats["connected_components"] >= 1

    def test_empty_graph_stats(self):
        G = nx.Graph()
        stats = _compute_stats(G)
        assert stats["num_nodes"] == 0
        assert stats["num_edges"] == 0


# ---------------------------------------------------------------------------
# Export tests
# ---------------------------------------------------------------------------

class TestExport:
    def test_export_formats(self, gwas_df, ppi_df, adata_obj, tmp_path):
        G = _build_network(gwas_df, ppi_df, adata_obj, coexpression=False)
        outdir = str(tmp_path / "export_test")
        os.makedirs(outdir)
        _export_network(G, outdir, prefix="test")

        assert os.path.exists(os.path.join(outdir, "test.edgelist"))
        assert os.path.exists(os.path.join(outdir, "test.graphml"))
        assert os.path.exists(os.path.join(outdir, "test.gexf"))
        assert os.path.exists(os.path.join(outdir, "test_adjacency.csv"))
        assert os.path.exists(os.path.join(outdir, "test.json"))

        with open(os.path.join(outdir, "test.json")) as f:
            data = json.load(f)
        assert "nodes" in data
        assert "links" in data or "edges" in data


# ---------------------------------------------------------------------------
# Full pipeline integration tests
# ---------------------------------------------------------------------------

class TestPipelineIntegration:
    def test_full_pipeline(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        stats = run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            plot=False, coexpression=False, html_report=False,
        )
        assert "all_cells" in stats
        assert os.path.exists(os.path.join(outdir, "network_all_cells.edgelist"))
        assert os.path.exists(os.path.join(outdir, "network_all_cells.graphml"))
        assert os.path.exists(os.path.join(outdir, "summary_stats.json"))

    def test_pipeline_cell_types(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        stats = run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            cell_types=["TypeA", "TypeB"],
            plot=False, coexpression=False, html_report=False,
        )
        assert "TypeA" in stats
        assert "TypeB" in stats
        assert os.path.exists(os.path.join(outdir, "network_TypeA.edgelist"))
        assert os.path.exists(os.path.join(outdir, "network_TypeB.edgelist"))

    def test_pipeline_with_pval_filter(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        stats = run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            pval_threshold=0.01,
            plot=False, coexpression=False, html_report=False,
        )
        assert stats["all_cells"]["num_nodes"] == 2

    def test_pipeline_missing_file(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            run_pipeline(
                str(tmp_path / "missing.csv"),
                str(tmp_path / "missing2.csv"),
                str(tmp_path / "missing.h5ad"),
                str(tmp_path / "out"),
            )

    def test_pipeline_with_coexpression(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        stats = run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            plot=False, coexpression=True, html_report=False,
        )
        assert stats["all_cells"]["num_nodes"] > 0

    def test_pipeline_with_config_override(self, tmp_data):
        gwas_path, ppi_path, adata_path, outdir = tmp_data
        config = {"pval_threshold": 0.01, "coexpression": False,
                  "plot": False, "html_report": False}
        stats = run_pipeline(
            gwas_path, ppi_path, adata_path, outdir,
            config=config,
        )
        assert stats["all_cells"]["num_nodes"] == 2


# ---------------------------------------------------------------------------
# CLI tests
# ---------------------------------------------------------------------------

class TestCLI:
    def test_cli_help(self):
        import subprocess
        result = subprocess.run(
            ["python", "-m", "sc_integrated_network.cli", "--help"],
            capture_output=True, text=True,
        )
        assert result.returncode == 0
        assert "--gwas" in result.stdout
        assert "--pval-threshold" in result.stdout
        assert "--cell-types" in result.stdout
        assert "--community-method" in result.stdout
        assert "--config" in result.stdout
        # New flags
        assert "--rwr" in result.stdout
        assert "--enrichment" in result.stdout
        assert "--differential" in result.stdout
        assert "--robustness" in result.stdout
        assert "--cross-validation" in result.stdout
        assert "--gene-mapping" in result.stdout
        assert "--multi-gwas" in result.stdout
        assert "--n-jobs" in result.stdout
