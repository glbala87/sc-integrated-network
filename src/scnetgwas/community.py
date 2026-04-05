"""Community detection, robustness testing, and cross-validation (#3, #16, #17)."""

import logging
import numpy as np
import networkx as nx

logger = logging.getLogger(__name__)


def detect_communities(G, method="louvain", resolution=1.0):
    """Detect communities in graph G.

    Returns a dict mapping node -> community_id.
    """
    if len(G) == 0:
        return {}

    if method == "louvain":
        communities = nx.community.louvain_communities(G, resolution=resolution, seed=42)
    elif method == "greedy_modularity":
        communities = nx.community.greedy_modularity_communities(G)
    elif method == "label_propagation":
        communities = list(nx.community.label_propagation_communities(G))
    else:
        raise ValueError(f"Unknown community method: {method}")

    node_to_comm = {}
    for idx, comm in enumerate(communities):
        for node in comm:
            node_to_comm[node] = idx

    nx.set_node_attributes(G, node_to_comm, "community")
    logger.info("Detected %d communities with method '%s'", len(communities), method)
    return node_to_comm


def community_robustness(G, method="louvain", resolution=1.0, n_permutations=100,
                         seed=42):
    """Permutation-based significance testing for community structure (#16).

    Compares the modularity of the real network's communities against
    random degree-preserving rewirings.

    Returns a dict with 'real_modularity', 'null_mean', 'null_std', 'z_score', 'p_value'.
    """
    if G.number_of_nodes() < 3 or G.number_of_edges() < 2:
        logger.warning("Network too small for robustness testing")
        return {"real_modularity": 0.0, "null_mean": 0.0, "null_std": 0.0,
                "z_score": 0.0, "p_value": 1.0}

    # Get real communities and modularity
    real_comms = detect_communities(G, method=method, resolution=resolution)
    community_sets = {}
    for node, cid in real_comms.items():
        community_sets.setdefault(cid, set()).add(node)
    real_partition = list(community_sets.values())
    real_mod = nx.community.modularity(G, real_partition)

    # Null distribution via degree-preserving edge swaps
    rng = np.random.RandomState(seed)
    null_mods = []
    for i in range(n_permutations):
        G_rand = G.copy()
        # Perform edge swaps (nswap = 2 * edges is a common heuristic)
        n_swaps = G_rand.number_of_edges() * 2
        try:
            nx.double_edge_swap(G_rand, nswap=n_swaps, max_tries=n_swaps * 10,
                                seed=int(rng.randint(0, 2**31)))
        except nx.NetworkXAlgorithmError:
            continue

        rand_comms = detect_communities(G_rand, method=method, resolution=resolution)
        rand_sets = {}
        for node, cid in rand_comms.items():
            rand_sets.setdefault(cid, set()).add(node)
        rand_partition = list(rand_sets.values())
        null_mods.append(nx.community.modularity(G_rand, rand_partition))

    if not null_mods:
        logger.warning("All permutations failed — cannot assess robustness")
        return {"real_modularity": real_mod, "null_mean": 0.0, "null_std": 0.0,
                "z_score": 0.0, "p_value": 1.0}

    null_mean = np.mean(null_mods)
    null_std = np.std(null_mods) if len(null_mods) > 1 else 1e-10

    z_score = (real_mod - null_mean) / max(null_std, 1e-10)
    p_value = np.mean([1 if nm >= real_mod else 0 for nm in null_mods])

    result = {
        "real_modularity": round(real_mod, 4),
        "null_mean": round(null_mean, 4),
        "null_std": round(null_std, 4),
        "z_score": round(z_score, 4),
        "p_value": round(p_value, 4),
        "n_permutations": len(null_mods),
    }
    logger.info("Robustness: modularity=%.4f, z=%.2f, p=%.4f",
                real_mod, z_score, p_value)
    return result


def cross_validate_communities(G, adata, gwas, ppi, cell_types,
                               method="louvain", resolution=1.0,
                               build_func=None):
    """Leave-one-cell-type-out cross-validation (#17).

    For each cell type, build a network without it and check how stable
    the community assignments are for shared genes.

    Returns a dict mapping held_out_cell_type -> {
        'jaccard_similarities': list of floats (per community pair),
        'mean_jaccard': float,
        'shared_genes': int,
        'reassigned_pct': float
    }
    """
    if build_func is None:
        from .network import build_network
        build_func = build_network

    # Build the reference network (all cell types)
    G_ref = G
    ref_comms = nx.get_node_attributes(G_ref, "community")
    if not ref_comms:
        ref_comms = detect_communities(G_ref, method=method, resolution=resolution)

    results = {}
    for held_out in cell_types:
        remaining = [ct for ct in cell_types if ct != held_out]
        logger.info("Cross-validation: holding out '%s', using %s", held_out, remaining)

        # Build network with remaining cell types combined
        # Subset adata to exclude held-out cell type
        mask = adata.obs["cell_type"].isin(remaining)
        adata_sub = adata[mask]

        G_loo = build_func(gwas, ppi, adata_sub, coexpression=False)
        if G_loo.number_of_nodes() == 0:
            results[held_out] = {"mean_jaccard": 0.0, "shared_genes": 0,
                                 "reassigned_pct": 100.0}
            continue

        loo_comms = detect_communities(G_loo, method=method, resolution=resolution)

        # Compare community assignments for shared genes
        shared = set(ref_comms.keys()) & set(loo_comms.keys())
        if not shared:
            results[held_out] = {"mean_jaccard": 0.0, "shared_genes": 0,
                                 "reassigned_pct": 100.0}
            continue

        # Group by reference communities
        ref_groups = {}
        for g in shared:
            ref_groups.setdefault(ref_comms[g], set()).add(g)

        loo_groups = {}
        for g in shared:
            loo_groups.setdefault(loo_comms[g], set()).add(g)

        # Compute best-match Jaccard between ref and loo communities
        jaccards = []
        for ref_set in ref_groups.values():
            best_j = 0.0
            for loo_set in loo_groups.values():
                inter = len(ref_set & loo_set)
                union = len(ref_set | loo_set)
                if union > 0:
                    best_j = max(best_j, inter / union)
            jaccards.append(best_j)

        # Count reassigned genes
        reassigned = sum(1 for g in shared if ref_comms[g] != loo_comms.get(g, -1))

        results[held_out] = {
            "mean_jaccard": round(np.mean(jaccards), 4) if jaccards else 0.0,
            "shared_genes": len(shared),
            "reassigned_pct": round(reassigned / max(len(shared), 1) * 100, 1),
            "jaccard_per_community": [round(j, 4) for j in jaccards],
        }
        logger.info("Held out '%s': Jaccard=%.3f, reassigned=%.1f%%",
                    held_out, results[held_out]["mean_jaccard"],
                    results[held_out]["reassigned_pct"])

    return results
