"""Export, visualization, and HTML report generation (#8, #9, #10)."""

import os
import json
import logging
import hashlib
import datetime
import numpy as np
import pandas as pd
import networkx as nx

logger = logging.getLogger(__name__)


def export_network(G, outdir, prefix="network"):
    """Export network in multiple formats: edgelist, GraphML, GEXF, CSV, JSON."""
    nx.write_edgelist(G, os.path.join(outdir, f"{prefix}.edgelist"))
    nx.write_graphml(G, os.path.join(outdir, f"{prefix}.graphml"))
    nx.write_gexf(G, os.path.join(outdir, f"{prefix}.gexf"))

    if G.number_of_nodes() > 0:
        adj = nx.to_pandas_adjacency(G)
        adj.to_csv(os.path.join(outdir, f"{prefix}_adjacency.csv"))

    data = nx.node_link_data(G)
    with open(os.path.join(outdir, f"{prefix}.json"), "w") as f:
        json.dump(data, f, indent=2, default=str)

    logger.info("Exported network in 5 formats to %s", outdir)


def plot_network(G, outdir, prefix="network"):
    """Save a matplotlib visualization of the network."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        logger.warning("matplotlib not installed — skipping network plot")
        return

    if G.number_of_nodes() == 0:
        logger.warning("Empty graph — skipping plot")
        return

    fig, ax = plt.subplots(1, 1, figsize=(12, 10))
    pos = nx.spring_layout(G, seed=42, k=1.5 / np.sqrt(max(G.number_of_nodes(), 1)))

    communities = nx.get_node_attributes(G, "community")
    node_colors = [communities.get(n, 0) for n in G.nodes()] if communities else "steelblue"

    weights = nx.get_node_attributes(G, "weight")
    sizes = [max(weights.get(n, 1.0) * 30, 20) for n in G.nodes()] if weights else 100

    nx.draw_networkx(G, pos, ax=ax, node_color=node_colors, node_size=sizes,
                     with_labels=G.number_of_nodes() <= 80,
                     font_size=6, edge_color="gray", alpha=0.8,
                     cmap=plt.cm.Set3)
    ax.set_title(f"{prefix} ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges)")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"{prefix}.png"), dpi=150)
    plt.close(fig)
    logger.info("Saved network plot: %s.png", prefix)


def compute_stats(G, node_to_comm=None, centrality_df=None):
    """Return a dict of summary statistics for the network."""
    stats = {
        "num_nodes": G.number_of_nodes(),
        "num_edges": G.number_of_edges(),
        "density": nx.density(G) if G.number_of_nodes() > 1 else 0.0,
        "connected_components": nx.number_connected_components(G),
    }
    if G.number_of_nodes() > 0:
        degree = dict(G.degree())
        top_hubs = sorted(degree, key=degree.get, reverse=True)[:10]
        stats["top_hub_genes"] = {g: degree[g] for g in top_hubs}
        stats["avg_degree"] = round(np.mean(list(degree.values())), 2)
    if node_to_comm:
        stats["num_communities"] = len(set(node_to_comm.values()))
    if centrality_df is not None and len(centrality_df) > 0:
        stats["top_pagerank"] = centrality_df.nlargest(5, "pagerank")[
            ["gene", "pagerank"]].to_dict("records")
        stats["top_betweenness"] = centrality_df.nlargest(5, "betweenness")[
            ["gene", "betweenness"]].to_dict("records")
    return stats


def write_reproducibility_manifest(outdir, input_files, parameters, prefix=""):
    """Write a run metadata / reproducibility manifest (#11).

    Includes all parameters, input file hashes, package versions, and timestamps.
    """
    manifest = {
        "timestamp": datetime.datetime.now().isoformat(),
        "parameters": parameters,
        "input_files": {},
        "package_versions": {},
    }

    # Hash input files
    for name, path in input_files.items():
        if path and os.path.isfile(path):
            h = hashlib.sha256()
            with open(path, "rb") as f:
                for chunk in iter(lambda: f.read(8192), b""):
                    h.update(chunk)
            manifest["input_files"][name] = {
                "path": os.path.abspath(path),
                "sha256": h.hexdigest(),
                "size_bytes": os.path.getsize(path),
            }

    # Package versions
    for pkg in ["numpy", "pandas", "networkx", "scanpy", "anndata", "scipy",
                "matplotlib", "gseapy", "tqdm"]:
        try:
            mod = __import__(pkg)
            manifest["package_versions"][pkg] = getattr(mod, "__version__", "unknown")
        except ImportError:
            manifest["package_versions"][pkg] = "not installed"

    # Python version
    import sys
    manifest["python_version"] = sys.version

    path = os.path.join(outdir, f"{prefix}run_metadata.json" if prefix else "run_metadata.json")
    with open(path, "w") as f:
        json.dump(manifest, f, indent=2, default=str)
    logger.info("Reproducibility manifest written to %s", path)
    return manifest


def generate_html_report(outdir, all_stats, qc_report=None, enrichment_results=None,
                         centrality_data=None, robustness_results=None,
                         crossval_results=None, rwr_scores=None):
    """Generate a self-contained HTML report (#10)."""
    html_parts = [
        "<!DOCTYPE html>",
        "<html><head>",
        "<meta charset='utf-8'>",
        "<title>sc-integrated-network Report</title>",
        "<style>",
        "body { font-family: 'Segoe UI', Arial, sans-serif; margin: 40px; "
        "background: #f5f5f5; color: #333; }",
        "h1 { color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }",
        "h2 { color: #2980b9; margin-top: 30px; }",
        "h3 { color: #555; }",
        ".card { background: white; border-radius: 8px; padding: 20px; "
        "margin: 15px 0; box-shadow: 0 2px 4px rgba(0,0,0,0.1); }",
        "table { border-collapse: collapse; width: 100%; margin: 10px 0; }",
        "th, td { border: 1px solid #ddd; padding: 8px 12px; text-align: left; }",
        "th { background: #3498db; color: white; }",
        "tr:nth-child(even) { background: #f9f9f9; }",
        ".warning { color: #e74c3c; font-weight: bold; }",
        ".metric { display: inline-block; margin: 10px 20px; text-align: center; }",
        ".metric .value { font-size: 2em; font-weight: bold; color: #2980b9; }",
        ".metric .label { font-size: 0.9em; color: #777; }",
        ".section { margin-bottom: 30px; }",
        "img { max-width: 100%; border-radius: 4px; }",
        "</style>",
        "</head><body>",
        "<h1>sc-integrated-network Analysis Report</h1>",
        f"<p>Generated: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}</p>",
    ]

    # QC Report section
    if qc_report:
        html_parts.append("<div class='section'><h2>Input QC Report</h2><div class='card'>")
        qc = qc_report
        html_parts.append("<div>")
        for key in ["gwas", "ppi", "scrna"]:
            if key in qc:
                html_parts.append(f"<h3>{key.upper()}</h3><table>")
                for k, v in qc[key].items():
                    if isinstance(v, dict):
                        html_parts.append(f"<tr><td>{k}</td><td>")
                        for sk, sv in v.items():
                            html_parts.append(f"{sk}: {sv}<br>")
                        html_parts.append("</td></tr>")
                    else:
                        html_parts.append(f"<tr><td>{k}</td><td>{v}</td></tr>")
                html_parts.append("</table>")
        if "overlap" in qc:
            html_parts.append("<h3>Gene Overlap</h3><table>")
            for k, v in qc["overlap"].items():
                html_parts.append(f"<tr><td>{k}</td><td>{v}</td></tr>")
            html_parts.append("</table>")
        if qc.get("warnings"):
            html_parts.append("<h3>Warnings</h3><ul>")
            for w in qc["warnings"]:
                html_parts.append(f"<li class='warning'>{w}</li>")
            html_parts.append("</ul>")
        html_parts.append("</div></div></div>")

    # Network statistics
    html_parts.append("<div class='section'><h2>Network Statistics</h2>")
    for label, stats in all_stats.items():
        html_parts.append(f"<div class='card'><h3>{label}</h3><div>")
        for key in ["num_nodes", "num_edges", "density", "connected_components",
                     "avg_degree", "num_communities"]:
            if key in stats:
                val = stats[key]
                if isinstance(val, float):
                    val = f"{val:.4f}"
                html_parts.append(
                    f"<div class='metric'><div class='value'>{val}</div>"
                    f"<div class='label'>{key.replace('_', ' ').title()}</div></div>")

        if "top_hub_genes" in stats:
            html_parts.append("<h4>Top Hub Genes</h4><table><tr><th>Gene</th><th>Degree</th></tr>")
            for gene, deg in stats["top_hub_genes"].items():
                html_parts.append(f"<tr><td>{gene}</td><td>{deg}</td></tr>")
            html_parts.append("</table>")

        # Embed network image if it exists
        img_path = f"network_{label}.png"
        if os.path.exists(os.path.join(outdir, img_path)):
            import base64
            with open(os.path.join(outdir, img_path), "rb") as img_f:
                img_data = base64.b64encode(img_f.read()).decode()
            html_parts.append(
                f"<h4>Network Visualization</h4>"
                f"<img src='data:image/png;base64,{img_data}' alt='Network plot'>")

        html_parts.append("</div></div>")
    html_parts.append("</div>")

    # Centrality section
    if centrality_data:
        html_parts.append("<div class='section'><h2>Centrality Metrics</h2>")
        for label, df in centrality_data.items():
            if isinstance(df, pd.DataFrame) and len(df) > 0:
                html_parts.append(f"<div class='card'><h3>{label}</h3>")
                top = df.head(15)
                html_parts.append(top.to_html(index=False, classes="", float_format="%.4f"))
                html_parts.append("</div>")
        html_parts.append("</div>")

    # RWR scores section
    if rwr_scores:
        html_parts.append("<div class='section'><h2>Random Walk with Restart — Gene Prioritization</h2>")
        for label, scores in rwr_scores.items():
            if scores:
                html_parts.append(f"<div class='card'><h3>{label}</h3>")
                sorted_scores = sorted(scores.items(), key=lambda x: x[1], reverse=True)[:20]
                html_parts.append("<table><tr><th>Gene</th><th>RWR Score</th></tr>")
                for gene, score in sorted_scores:
                    html_parts.append(f"<tr><td>{gene}</td><td>{score:.6f}</td></tr>")
                html_parts.append("</table></div>")
        html_parts.append("</div>")

    # Enrichment section
    if enrichment_results:
        html_parts.append("<div class='section'><h2>Pathway Enrichment</h2>")
        for label, comms in enrichment_results.items():
            html_parts.append(f"<div class='card'><h3>{label}</h3>")
            for cid, result in comms.items():
                html_parts.append(f"<h4>Community {cid}</h4>")
                if isinstance(result, pd.DataFrame) and len(result) > 0:
                    cols = [c for c in ["Term", "Adjusted P-value", "Overlap", "Genes"]
                            if c in result.columns]
                    if cols:
                        html_parts.append(result[cols].head(10).to_html(
                            index=False, float_format="%.2e"))
                elif isinstance(result, dict):
                    if "genes" in result:
                        html_parts.append(f"<p>Genes: {', '.join(result['genes'][:20])}</p>")
                    if "note" in result:
                        html_parts.append(f"<p><em>{result['note']}</em></p>")
            html_parts.append("</div>")
        html_parts.append("</div>")

    # Robustness section
    if robustness_results:
        html_parts.append("<div class='section'><h2>Community Robustness</h2>")
        for label, rob in robustness_results.items():
            html_parts.append(f"<div class='card'><h3>{label}</h3><table>")
            for k, v in rob.items():
                html_parts.append(f"<tr><td>{k}</td><td>{v}</td></tr>")
            html_parts.append("</table></div>")
        html_parts.append("</div>")

    # Cross-validation section
    if crossval_results:
        html_parts.append("<div class='section'><h2>Leave-One-Cell-Type-Out Cross-Validation</h2>")
        for label, cv in crossval_results.items():
            html_parts.append(f"<div class='card'><h3>{label}</h3>")
            if isinstance(cv, dict):
                html_parts.append("<table><tr><th>Held Out</th><th>Mean Jaccard</th>"
                                  "<th>Shared Genes</th><th>Reassigned %</th></tr>")
                for held_out, vals in cv.items():
                    html_parts.append(
                        f"<tr><td>{held_out}</td>"
                        f"<td>{vals.get('mean_jaccard', 'N/A')}</td>"
                        f"<td>{vals.get('shared_genes', 'N/A')}</td>"
                        f"<td>{vals.get('reassigned_pct', 'N/A')}%</td></tr>")
                html_parts.append("</table>")
            html_parts.append("</div>")
        html_parts.append("</div>")

    html_parts.append("</body></html>")

    report_path = os.path.join(outdir, "report.html")
    with open(report_path, "w") as f:
        f.write("\n".join(html_parts))
    logger.info("HTML report written to %s", report_path)
    return report_path
