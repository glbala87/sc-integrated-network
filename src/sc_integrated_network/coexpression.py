"""Co-expression computation (#2, #3 differential, #7 parallel, #8 sparse, #9 pre-filter)."""

import logging
import numpy as np
from scipy.stats import spearmanr
from scipy import sparse

logger = logging.getLogger(__name__)


def _extract_dense_matrix(adata_subset, gene_list):
    """Extract a dense matrix for the given genes, handling sparse efficiently (#8)."""
    mat = adata_subset[:, gene_list].X
    if sparse.issparse(mat):
        # For large sparse matrices, convert column-by-column to avoid full dense copy
        if mat.shape[0] * mat.shape[1] > 1e8:
            logger.info("Large matrix (%d x %d) — using chunked dense conversion",
                        mat.shape[0], mat.shape[1])
            cols = []
            for i in range(mat.shape[1]):
                cols.append(np.asarray(mat[:, i].todense()).ravel())
            mat = np.column_stack(cols)
        else:
            mat = mat.toarray()
    return np.asarray(mat, dtype=np.float64)


def coexpression_weights(adata_subset, gene_list, ppi_genes=None, n_jobs=1):
    """Compute pairwise co-expression correlations.

    Parameters
    ----------
    adata_subset : AnnData
        Subset of cells (e.g., one cell type).
    gene_list : list of str
        Candidate genes.
    ppi_genes : set, optional
        If provided, pre-filter to only PPI-connected genes before computing (#9).
    n_jobs : int
        Number of parallel chunks for large gene sets (#7).

    Returns a dict mapping (geneA, geneB) -> abs(correlation).
    """
    available = set(adata_subset.var_names)

    # Pre-filter to PPI-connected genes only (#9)
    if ppi_genes is not None:
        gene_list = sorted(set(gene_list) & available & ppi_genes)
    else:
        gene_list = sorted(set(gene_list) & available)

    if len(gene_list) < 2:
        return {}

    mat = _extract_dense_matrix(adata_subset, gene_list)
    n = mat.shape[1]

    if n_jobs > 1 and n > 100:
        return _parallel_coexpression(mat, gene_list, n_jobs)

    # Standard computation
    rho, _ = spearmanr(mat)
    if n == 2:
        rho = np.array([[1.0, rho], [rho, 1.0]])

    weights = {}
    for i in range(n):
        for j in range(i + 1, n):
            w = abs(rho[i, j])
            if not np.isnan(w):
                weights[(gene_list[i], gene_list[j])] = w
    return weights


def _parallel_coexpression(mat, gene_list, n_jobs):
    """Chunked parallel co-expression for large gene sets (#7)."""
    from concurrent.futures import ProcessPoolExecutor, as_completed

    n = len(gene_list)
    # Split into chunks of column-index pairs
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    chunk_size = max(1, len(pairs) // n_jobs)
    chunks = [pairs[k:k + chunk_size] for k in range(0, len(pairs), chunk_size)]

    # Compute full rank matrix once
    from scipy.stats import rankdata
    ranked = np.apply_along_axis(rankdata, 0, mat)

    weights = {}
    # Use threads for numpy operations (GIL released during numpy)
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=n_jobs) as executor:
        futures = {}
        for chunk in chunks:
            futures[executor.submit(_compute_chunk, ranked, chunk)] = chunk

        for future in as_completed(futures):
            chunk_weights = future.result()
            for (i, j), w in chunk_weights.items():
                if not np.isnan(w):
                    weights[(gene_list[i], gene_list[j])] = abs(w)

    logger.info("Parallel co-expression computed for %d pairs", len(weights))
    return weights


def _compute_chunk(ranked, pairs):
    """Compute Pearson correlation on pre-ranked data for a chunk of pairs."""
    results = {}
    for i, j in pairs:
        x, y = ranked[:, i], ranked[:, j]
        mx, my = x.mean(), y.mean()
        dx, dy = x - mx, y - my
        denom = np.sqrt((dx ** 2).sum() * (dy ** 2).sum())
        if denom > 0:
            results[(i, j)] = (dx * dy).sum() / denom
        else:
            results[(i, j)] = 0.0
    return results


def differential_coexpression(adata, gene_list, condition_col="condition",
                              case_label="case", control_label="control"):
    """Compute differential co-expression between case and control (#3).

    Returns a dict mapping (geneA, geneB) -> {
        'case_corr': float, 'control_corr': float,
        'diff': float (case - control), 'abs_diff': float
    }
    """
    if condition_col not in adata.obs.columns:
        raise ValueError(f"AnnData has no '{condition_col}' column in obs")

    case_mask = adata.obs[condition_col] == case_label
    control_mask = adata.obs[condition_col] == control_label

    if case_mask.sum() == 0:
        raise ValueError(f"No cells with {condition_col}='{case_label}'")
    if control_mask.sum() == 0:
        raise ValueError(f"No cells with {condition_col}='{control_label}'")

    logger.info("Differential co-expression: %d case cells, %d control cells",
                case_mask.sum(), control_mask.sum())

    case_weights = coexpression_weights(adata[case_mask], gene_list)
    control_weights = coexpression_weights(adata[control_mask], gene_list)

    all_pairs = set(case_weights.keys()) | set(control_weights.keys())
    diff_coexpr = {}
    for pair in all_pairs:
        case_val = case_weights.get(pair, 0.0)
        ctrl_val = control_weights.get(pair, 0.0)
        diff_coexpr[pair] = {
            "case_corr": case_val,
            "control_corr": ctrl_val,
            "diff": case_val - ctrl_val,
            "abs_diff": abs(case_val - ctrl_val),
        }

    logger.info("Differential co-expression computed for %d pairs", len(diff_coexpr))
    return diff_coexpr
