import argparse
import logging
import sys
from .pipeline import run_pipeline


def _load_config(path):
    """Load configuration from YAML or TOML file."""
    if path.endswith((".yaml", ".yml")):
        try:
            import yaml
        except ImportError:
            print("ERROR: PyYAML is required to use YAML config files. "
                  "Install with: pip install pyyaml", file=sys.stderr)
            sys.exit(1)
        with open(path) as f:
            return yaml.safe_load(f)
    elif path.endswith(".toml"):
        try:
            import tomllib
        except ImportError:
            try:
                import tomli as tomllib
            except ImportError:
                print("ERROR: tomli is required for TOML config on Python < 3.11. "
                      "Install with: pip install tomli", file=sys.stderr)
                sys.exit(1)
        with open(path, "rb") as f:
            return tomllib.load(f)
    else:
        print(f"ERROR: Unsupported config format: {path}. Use .yaml, .yml, or .toml",
              file=sys.stderr)
        sys.exit(1)


def main():
    p = argparse.ArgumentParser(
        prog="scnetgwas",
        description="Integrate GWAS, scRNA-seq, and PPI networks to identify "
                    "cell-type-specific disease modules.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # ── Required inputs ───────────────────────────────────────────────
    req = p.add_argument_group("required inputs")
    req.add_argument("--gwas", required=True,
                     help="Path to GWAS gene-level results (CSV/TSV with 'gene' and 'pval')")
    req.add_argument("--ppi", required=True,
                     help="Path to PPI network (CSV/TSV with 'protein1' and 'protein2')")
    req.add_argument("--adata", required=True,
                     help="Path to AnnData h5ad file with scRNA-seq data")
    req.add_argument("--outdir", required=True,
                     help="Output directory")

    # ── Filtering ─────────────────────────────────────────────────────
    filt = p.add_argument_group("filtering")
    filt.add_argument("--pval-threshold", type=float, default=None,
                      help="P-value threshold for GWAS genes (e.g. 0.05)")
    filt.add_argument("--min-edge-weight", type=float, default=0.0,
                      help="Minimum co-expression weight to keep an edge (default: 0.0)")

    # ── Cell-type specific ────────────────────────────────────────────
    ct = p.add_argument_group("cell-type analysis")
    ct.add_argument("--cell-types", nargs="+", default=None,
                    help="Cell types to build separate networks for")

    # ── Community detection ───────────────────────────────────────────
    comm = p.add_argument_group("community detection")
    comm.add_argument("--community-method",
                      choices=["louvain", "greedy_modularity", "label_propagation"],
                      default="louvain", help="Community detection algorithm (default: louvain)")
    comm.add_argument("--community-resolution", type=float, default=1.0,
                      help="Resolution parameter for Louvain (default: 1.0)")
    comm.add_argument("--robustness", action="store_true",
                      help="Run permutation-based robustness testing for communities")
    comm.add_argument("--n-permutations", type=int, default=100,
                      help="Number of permutations for robustness testing (default: 100)")
    comm.add_argument("--cross-validation", action="store_true",
                      help="Run leave-one-cell-type-out cross-validation")

    # ── Co-expression ─────────────────────────────────────────────────
    coex = p.add_argument_group("co-expression")
    coex.add_argument("--no-coexpression", action="store_true",
                      help="Skip co-expression computation")
    coex.add_argument("--differential", action="store_true",
                      help="Compute differential co-expression (case vs control)")
    coex.add_argument("--condition-col", default="condition",
                      help="Column in adata.obs for case/control (default: condition)")
    coex.add_argument("--case-label", default="case",
                      help="Label for case group (default: case)")
    coex.add_argument("--control-label", default="control",
                      help="Label for control group (default: control)")

    # ── Network analysis ──────────────────────────────────────────────
    net = p.add_argument_group("network analysis")
    net.add_argument("--no-centrality", action="store_true",
                     help="Skip centrality metric computation")
    net.add_argument("--rwr", action="store_true",
                     help="Run random walk with restart for gene prioritization")
    net.add_argument("--rwr-restart-prob", type=float, default=0.15,
                     help="RWR restart probability (default: 0.15)")
    net.add_argument("--rwr-seed-genes", nargs="+", default=None,
                     help="Seed genes for RWR (default: uses GWAS weights)")
    net.add_argument("--use-string-scores", action="store_true",
                     help="Use STRING confidence scores as edge weights")

    # ── Multi-trait GWAS ──────────────────────────────────────────────
    multi = p.add_argument_group("multi-trait analysis")
    multi.add_argument("--multi-gwas", nargs="+", default=None,
                       help="Additional GWAS files for multi-trait integration")

    # ── Enrichment ────────────────────────────────────────────────────
    enr = p.add_argument_group("pathway enrichment")
    enr.add_argument("--enrichment", action="store_true",
                     help="Run pathway enrichment on community modules")
    enr.add_argument("--gene-sets", default="GO_Biological_Process_2023",
                     help="Gene set library for enrichment (default: GO_Biological_Process_2023)")

    # ── Gene ID mapping ───────────────────────────────────────────────
    gm = p.add_argument_group("gene ID mapping")
    gm.add_argument("--gene-mapping", default=None,
                    help="Path to gene ID mapping table (CSV with ensembl/symbol/entrez)")
    gm.add_argument("--target-id-type", choices=["symbol", "ensembl", "entrez"],
                    default="symbol",
                    help="Target gene ID type for harmonization (default: symbol)")

    # ── Output options ────────────────────────────────────────────────
    out = p.add_argument_group("output options")
    out.add_argument("--no-plot", action="store_true",
                     help="Skip network visualization")
    out.add_argument("--no-html", action="store_true",
                     help="Skip HTML report generation")
    out.add_argument("--no-qc", action="store_true",
                     help="Skip input QC report")

    # ── Performance ───────────────────────────────────────────────────
    perf = p.add_argument_group("performance")
    perf.add_argument("--n-jobs", type=int, default=1,
                      help="Number of parallel workers for co-expression (default: 1)")

    # ── Validation ──────────────────────────────────────────────────
    p.add_argument("--dry-run", action="store_true",
                   help="Validate inputs and generate QC report without running analysis")

    # ── Config file ───────────────────────────────────────────────────
    p.add_argument("--config", default=None,
                   help="Path to YAML or TOML config file")

    # ── Logging ───────────────────────────────────────────────────────
    p.add_argument("--verbose", "-v", action="count", default=0,
                   help="Increase verbosity (-v for INFO, -vv for DEBUG)")
    p.add_argument("--quiet", "-q", action="store_true",
                   help="Suppress all output except errors")

    args = p.parse_args()

    # Set up logging
    if args.quiet:
        level = logging.ERROR
    elif args.verbose >= 2:
        level = logging.DEBUG
    elif args.verbose >= 1:
        level = logging.INFO
    else:
        level = logging.INFO

    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S"
    )

    # Load config if provided
    config = None
    if args.config:
        config = _load_config(args.config)

    # Dry-run mode: validate only
    if args.dry_run:
        from .pipeline import dry_run
        dry_run(
            gwas_path=args.gwas,
            ppi_path=args.ppi,
            adata_path=args.adata,
            outdir=args.outdir,
            pval_threshold=args.pval_threshold,
            cell_types=args.cell_types,
            community_resolution=args.community_resolution,
            rwr_restart_prob=args.rwr_restart_prob,
            min_edge_weight=args.min_edge_weight,
            n_permutations=args.n_permutations,
            n_jobs=args.n_jobs,
            config=config,
        )
        return

    run_pipeline(
        gwas_path=args.gwas,
        ppi_path=args.ppi,
        adata_path=args.adata,
        outdir=args.outdir,
        pval_threshold=args.pval_threshold,
        cell_types=args.cell_types,
        community_method=args.community_method,
        community_resolution=args.community_resolution,
        min_edge_weight=args.min_edge_weight,
        coexpression=not args.no_coexpression,
        plot=not args.no_plot,
        config=config,
        enrichment=args.enrichment,
        gene_sets=args.gene_sets,
        rwr=args.rwr,
        rwr_restart_prob=args.rwr_restart_prob,
        rwr_seed_genes=args.rwr_seed_genes,
        differential=args.differential,
        condition_col=args.condition_col,
        case_label=args.case_label,
        control_label=args.control_label,
        use_string_scores=args.use_string_scores,
        multi_gwas_paths=args.multi_gwas,
        centrality=not args.no_centrality,
        n_jobs=args.n_jobs,
        gene_mapping_path=args.gene_mapping,
        target_id_type=args.target_id_type,
        qc_report=not args.no_qc,
        robustness=args.robustness,
        n_permutations=args.n_permutations,
        cross_validation=args.cross_validation,
        html_report=not args.no_html,
    )


if __name__ == "__main__":
    main()
