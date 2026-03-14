"""Snakemake workflow for batch processing sc-integrated-network (#12).

Usage:
    snakemake --configfile config.yaml -j 4

Config file format (config.yaml):
    gwas_dir: "data/gwas/"
    ppi: "data/ppi.csv"
    adata: "data/adata.h5ad"
    outdir: "results/"
    pval_threshold: 0.05
    cell_types: ["Excitatory", "Inhibitory", "Microglia"]
    community_method: "louvain"
    enrichment: true
    rwr: true
"""

import os

# Defaults
GWAS_DIR = config.get("gwas_dir", "data/gwas/")
PPI = config.get("ppi", "data/ppi.csv")
ADATA = config.get("adata", "data/adata.h5ad")
OUTDIR = config.get("outdir", "results/")
PVAL = config.get("pval_threshold", "")
CELL_TYPES = config.get("cell_types", [])
COMMUNITY = config.get("community_method", "louvain")
ENRICHMENT = config.get("enrichment", False)
RWR = config.get("rwr", False)

# Discover GWAS trait files
TRAITS = [os.path.splitext(f)[0] for f in os.listdir(GWAS_DIR)
          if f.endswith((".csv", ".tsv"))] if os.path.isdir(GWAS_DIR) else []


rule all:
    input:
        expand(os.path.join(OUTDIR, "{trait}", "summary_stats.json"), trait=TRAITS),
        expand(os.path.join(OUTDIR, "{trait}", "report.html"), trait=TRAITS),


rule run_pipeline:
    input:
        gwas=os.path.join(GWAS_DIR, "{trait}.csv"),
        ppi=PPI,
        adata=ADATA,
    output:
        stats=os.path.join(OUTDIR, "{trait}", "summary_stats.json"),
        report=os.path.join(OUTDIR, "{trait}", "report.html"),
    params:
        outdir=os.path.join(OUTDIR, "{trait}"),
        pval=f"--pval-threshold {PVAL}" if PVAL else "",
        cell_types=f"--cell-types {' '.join(CELL_TYPES)}" if CELL_TYPES else "",
        community=f"--community-method {COMMUNITY}",
        enrichment="--enrichment" if ENRICHMENT else "",
        rwr="--rwr" if RWR else "",
    shell:
        """
        sc-integrated-network \
            --gwas {input.gwas} \
            --ppi {input.ppi} \
            --adata {input.adata} \
            --outdir {params.outdir} \
            {params.pval} \
            {params.cell_types} \
            {params.community} \
            {params.enrichment} \
            {params.rwr} \
            -v
        """


rule aggregate_results:
    """Combine summary stats across all traits into one table."""
    input:
        expand(os.path.join(OUTDIR, "{trait}", "summary_stats.json"), trait=TRAITS),
    output:
        os.path.join(OUTDIR, "combined_summary.json"),
    run:
        import json
        combined = {}
        for path in input:
            trait = os.path.basename(os.path.dirname(path))
            with open(path) as f:
                combined[trait] = json.load(f)
        with open(output[0], "w") as f:
            json.dump(combined, f, indent=2)
