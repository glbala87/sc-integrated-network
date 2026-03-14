"""Network construction, centrality, and propagation (#2 RWR, #4 confidence, #5 multi-GWAS, #6 centrality)."""

import logging
import numpy as np
import pandas as pd
import networkx as nx

logger = logging.getLogger(__name__)


def build_network(gwas, ppi, adata, cell_type=None, pval_threshold=None,
                  min_edge_weight=0.0, coexpression=True, coexpr_func=None,
                  use_string_scores=False):
    """Build a weighted network for *cell_type* (or all cells if None).

    Parameters
    ----------
    gwas : DataFrame or list of DataFrames
        GWAS gene-level results. If list, integrates multiple traits (#5).
    ppi : DataFrame
    adata : AnnData
    cell_type : str or None
    pval_threshold : float or None
    min_edge_weight : float
    coexpression : bool
    coexpr_func : callable, optional
        Custom co-expression function. If None, uses default.
    use_string_scores : bool
        Whether to use STRING confidence scores as edge weights (#4).
    """
    from .coexpression import coexpression_weights

    # Handle multiple GWAS (#5)
    if isinstance(gwas, list):
        gwas_combined = _merge_multi_gwas(gwas)
    else:
        gwas_combined = gwas.copy()

    # Filter by p-value threshold
    if pval_threshold is not None:
        gwas_combined = gwas_combined[gwas_combined["pval"] <= pval_threshold]
        logger.info("After p-value filter (<= %s): %d genes",
                    pval_threshold, len(gwas_combined))

    # Subset by cell type
    if cell_type is not None:
        if "cell_type" not in adata.obs.columns:
            raise ValueError("AnnData object has no 'cell_type' column in obs")
        mask = adata.obs["cell_type"] == cell_type
        if mask.sum() == 0:
            raise ValueError(f"No cells found for cell_type='{cell_type}'")
        adata_sub = adata[mask]
        logger.info("Cell type '%s': %d cells", cell_type, adata_sub.n_obs)
    else:
        adata_sub = adata

    # Gene intersection
    genes = set(gwas_combined["gene"]) & set(adata_sub.var_names)
    if len(genes) == 0:
        logger.warning("No overlapping genes — returning empty network")
        return nx.Graph()
    logger.info("Overlapping genes: %d", len(genes))

    # Build graph nodes
    G = nx.Graph()
    for _, r in gwas_combined.iterrows():
        if r["gene"] in genes:
            node_attrs = {"weight": -np.log10(max(r["pval"], 1e-300))}
            # Store per-trait p-values if multiple GWAS (#5)
            for col in gwas_combined.columns:
                if col.startswith("pval_"):
                    node_attrs[col] = r[col]
            G.add_node(r["gene"], **node_attrs)

    # Pre-filter PPI genes for co-expression (#9)
    ppi_genes_in_network = set()
    for _, r in ppi.iterrows():
        if r["protein1"] in genes and r["protein2"] in genes:
            ppi_genes_in_network.update([r["protein1"], r["protein2"]])

    # Co-expression weights
    coexpr = {}
    if coexpression and ppi_genes_in_network:
        func = coexpr_func or coexpression_weights
        coexpr = func(adata_sub, list(ppi_genes_in_network),
                      ppi_genes=ppi_genes_in_network)
        logger.info("Computed co-expression for %d gene pairs", len(coexpr))

    # Add PPI edges with composite weight (#4)
    edges_added = 0
    has_scores = "combined_score" in ppi.columns or "score" in ppi.columns
    score_col = "combined_score" if "combined_score" in ppi.columns else "score"

    for _, r in ppi.iterrows():
        a, b = r["protein1"], r["protein2"]
        if a in genes and b in genes:
            pair = tuple(sorted([a, b]))
            coexpr_w = coexpr.get(pair, 0.0)

            edge_attrs = {"coexpression": coexpr_w}

            # STRING confidence score (#4)
            if use_string_scores and has_scores:
                string_score = float(r[score_col]) / 1000.0  # normalize 0-1
                edge_attrs["string_score"] = string_score
                # Composite weight: average of co-expression and STRING score
                edge_attrs["composite_weight"] = (coexpr_w + string_score) / 2.0
            else:
                edge_attrs["composite_weight"] = coexpr_w

            if edge_attrs["composite_weight"] >= min_edge_weight or not coexpression:
                G.add_edge(a, b, **edge_attrs)
                edges_added += 1

    logger.info("Edges added: %d", edges_added)
    return G


def _merge_multi_gwas(gwas_list):
    """Merge multiple GWAS DataFrames using Fisher's method (#5)."""
    from scipy.stats import combine_pvalues

    # Collect all genes
    all_genes = set()
    for i, df in enumerate(gwas_list):
        all_genes.update(df["gene"])

    rows = []
    for gene in all_genes:
        pvals = []
        trait_pvals = {}
        for i, df in enumerate(gwas_list):
            match = df[df["gene"] == gene]
            if len(match) > 0:
                p = match["pval"].iloc[0]
                pvals.append(p)
                trait_pvals[f"pval_trait{i}"] = p
            else:
                trait_pvals[f"pval_trait{i}"] = 1.0

        if len(pvals) > 1:
            _, combined_p = combine_pvalues(pvals, method="fisher")
        elif len(pvals) == 1:
            combined_p = pvals[0]
        else:
            combined_p = 1.0

        row = {"gene": gene, "pval": combined_p}
        row.update(trait_pvals)
        rows.append(row)

    combined = pd.DataFrame(rows)
    logger.info("Merged %d GWAS datasets: %d unique genes", len(gwas_list), len(combined))
    return combined


def compute_centrality(G):
    """Compute multiple centrality metrics for all nodes (#6).

    Returns a DataFrame with columns: gene, degree, betweenness,
    closeness, eigenvector, pagerank.
    """
    if G.number_of_nodes() == 0:
        return pd.DataFrame(columns=["gene", "degree", "betweenness",
                                     "closeness", "eigenvector", "pagerank"])

    degree = dict(G.degree())
    betweenness = nx.betweenness_centrality(G)
    closeness = nx.closeness_centrality(G)
    pagerank = nx.pagerank(G)

    try:
        eigenvector = nx.eigenvector_centrality(G, max_iter=500)
    except nx.PowerIterationFailedConvergence:
        logger.warning("Eigenvector centrality did not converge — using zeros")
        eigenvector = {n: 0.0 for n in G.nodes()}

    rows = []
    for node in G.nodes():
        rows.append({
            "gene": node,
            "degree": degree[node],
            "betweenness": round(betweenness[node], 6),
            "closeness": round(closeness[node], 6),
            "eigenvector": round(eigenvector[node], 6),
            "pagerank": round(pagerank[node], 6),
        })

    df = pd.DataFrame(rows).sort_values("degree", ascending=False).reset_index(drop=True)

    # Set as node attributes
    for metric in ["betweenness", "closeness", "eigenvector", "pagerank"]:
        vals = dict(zip(df["gene"], df[metric]))
        nx.set_node_attributes(G, vals, metric)

    logger.info("Computed 5 centrality metrics for %d nodes", len(df))
    return df


def random_walk_restart(G, seed_genes=None, restart_prob=0.15, max_iter=100, tol=1e-6):
    """Random walk with restart for gene prioritization (#2).

    Parameters
    ----------
    G : nx.Graph
    seed_genes : list of str, optional
        Seed genes (e.g., top GWAS hits). If None, uses node 'weight' attribute.
    restart_prob : float
        Probability of restarting at a seed node (default 0.15).
    max_iter : int
    tol : float

    Returns a dict mapping gene -> RWR score.
    """
    if G.number_of_nodes() == 0:
        return {}

    nodes = list(G.nodes())
    n = len(nodes)
    node_idx = {node: i for i, node in enumerate(nodes)}

    # Build transition matrix
    adj = nx.to_numpy_array(G, nodelist=nodes)
    col_sums = adj.sum(axis=0)
    col_sums[col_sums == 0] = 1.0
    W = adj / col_sums  # column-normalized adjacency

    # Seed vector
    r0 = np.zeros(n)
    if seed_genes:
        for g in seed_genes:
            if g in node_idx:
                r0[node_idx[g]] = 1.0
    else:
        # Use GWAS weights as seed
        weights = nx.get_node_attributes(G, "weight")
        for node, w in weights.items():
            r0[node_idx[node]] = w

    if r0.sum() == 0:
        r0 = np.ones(n)
    r0 /= r0.sum()

    # Iterate
    r = r0.copy()
    for iteration in range(max_iter):
        r_new = (1 - restart_prob) * W @ r + restart_prob * r0
        if np.linalg.norm(r_new - r, 1) < tol:
            logger.info("RWR converged at iteration %d", iteration + 1)
            break
        r = r_new

    scores = {nodes[i]: float(r[i]) for i in range(n)}

    # Set as node attribute
    nx.set_node_attributes(G, scores, "rwr_score")

    return scores
