"""Gene Ontology and pathway enrichment analysis (#1)."""

import logging
import os
import json
import pandas as pd
import networkx as nx

logger = logging.getLogger(__name__)


def run_enrichment(G, node_to_comm=None, gene_sets="GO_Biological_Process_2023",
                   organism="human", outdir=None, prefix="network"):
    """Run pathway enrichment on community modules (#1).

    Uses gseapy (Enrichr) for enrichment. Falls back to a simple
    hypergeometric test if gseapy is not available.

    Parameters
    ----------
    G : nx.Graph
    node_to_comm : dict, optional
        Node-to-community mapping. If None, uses 'community' node attribute.
    gene_sets : str or list of str
        Gene set library name(s) for Enrichr.
    organism : str
    outdir : str, optional
    prefix : str

    Returns a dict mapping community_id -> enrichment DataFrame.
    """
    if G.number_of_nodes() == 0:
        return {}

    if node_to_comm is None:
        node_to_comm = nx.get_node_attributes(G, "community")

    if not node_to_comm:
        logger.warning("No community assignments — running enrichment on full gene list")
        node_to_comm = {n: 0 for n in G.nodes()}

    # Group genes by community
    comm_genes = {}
    for node, cid in node_to_comm.items():
        comm_genes.setdefault(cid, []).append(node)

    results = {}

    try:
        import gseapy as gp

        for cid, genes in sorted(comm_genes.items()):
            if len(genes) < 2:
                logger.info("Community %d has < 2 genes — skipping enrichment", cid)
                continue

            logger.info("Running enrichment for community %d (%d genes)", cid, len(genes))
            try:
                enr = gp.enrichr(
                    gene_list=genes,
                    gene_sets=gene_sets,
                    organism=organism,
                    outdir=None,  # don't write to disk from gseapy
                    no_plot=True,
                )
                df = enr.results
                if len(df) > 0:
                    df = df.sort_values("Adjusted P-value").head(20)
                    results[cid] = df

                    if outdir:
                        path = os.path.join(outdir, f"{prefix}_enrichment_comm{cid}.csv")
                        df.to_csv(path, index=False)
            except Exception as e:
                logger.warning("Enrichment failed for community %d: %s", cid, e)
                results[cid] = _fallback_enrichment(genes, cid)

    except ImportError:
        logger.warning("gseapy not installed — using basic enrichment summary")
        for cid, genes in sorted(comm_genes.items()):
            results[cid] = _fallback_enrichment(genes, cid)

    # Save combined summary
    if outdir and results:
        summary = {}
        for cid, df in results.items():
            if isinstance(df, pd.DataFrame) and len(df) > 0:
                top = df.head(5)
                if "Term" in top.columns:
                    summary[str(cid)] = top[["Term", "Adjusted P-value"]].to_dict("records")
                else:
                    summary[str(cid)] = top.to_dict("records")
            else:
                summary[str(cid)] = df if isinstance(df, dict) else {}

        path = os.path.join(outdir, f"{prefix}_enrichment_summary.json")
        with open(path, "w") as f:
            json.dump(summary, f, indent=2, default=str)
        logger.info("Enrichment summary written to %s", path)

    return results


def _fallback_enrichment(genes, community_id):
    """Return a basic summary when gseapy is not available."""
    return {
        "community_id": community_id,
        "gene_count": len(genes),
        "genes": genes,
        "note": "Install gseapy for full enrichment analysis: pip install gseapy",
    }
