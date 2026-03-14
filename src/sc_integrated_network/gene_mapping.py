"""Gene ID mapping between Ensembl, HGNC symbols, and Entrez IDs (#14)."""

import logging
import os
import json
import pandas as pd

logger = logging.getLogger(__name__)

# Built-in minimal mapping for common genes (extensible)
_BUILTIN_MAPPINGS = None


def _load_builtin_mappings():
    global _BUILTIN_MAPPINGS
    if _BUILTIN_MAPPINGS is None:
        _BUILTIN_MAPPINGS = {}
    return _BUILTIN_MAPPINGS


def load_mapping_table(path):
    """Load a gene mapping table from CSV/TSV.

    Expected columns: at least two of 'ensembl', 'symbol', 'entrez'.
    """
    df = pd.read_csv(path, sep=None, engine="python")
    df.columns = [c.lower().strip() for c in df.columns]

    known_cols = {"ensembl", "symbol", "entrez", "ensembl_id", "gene_symbol",
                  "entrez_id", "hgnc_symbol"}
    found = set(df.columns) & known_cols
    if len(found) < 2:
        raise ValueError(f"Mapping table needs at least 2 of {known_cols}, "
                         f"found: {list(df.columns)}")

    # Normalize column names
    rename = {
        "ensembl_id": "ensembl",
        "gene_symbol": "symbol",
        "hgnc_symbol": "symbol",
        "entrez_id": "entrez",
    }
    df = df.rename(columns={k: v for k, v in rename.items() if k in df.columns})
    logger.info("Loaded mapping table with %d entries", len(df))
    return df


def build_mapper(mapping_df):
    """Build bidirectional lookup dicts from a mapping DataFrame.

    Returns a dict of dicts: {source_type: {id: {target_type: target_id}}}.
    """
    mapper = {"symbol_to_ensembl": {}, "ensembl_to_symbol": {},
              "symbol_to_entrez": {}, "entrez_to_symbol": {},
              "ensembl_to_entrez": {}, "entrez_to_ensembl": {}}

    for _, row in mapping_df.iterrows():
        sym = str(row.get("symbol", "")).strip()
        ens = str(row.get("ensembl", "")).strip()
        ent = str(row.get("entrez", "")).strip()

        if sym and ens and sym != "nan" and ens != "nan":
            mapper["symbol_to_ensembl"][sym] = ens
            mapper["ensembl_to_symbol"][ens] = sym
        if sym and ent and sym != "nan" and ent != "nan":
            mapper["symbol_to_entrez"][sym] = ent
            mapper["entrez_to_symbol"][ent] = sym
        if ens and ent and ens != "nan" and ent != "nan":
            mapper["ensembl_to_entrez"][ens] = ent
            mapper["entrez_to_ensembl"][ent] = ens

    logger.info("Built mapper: %s",
                {k: len(v) for k, v in mapper.items()})
    return mapper


def detect_id_type(gene_ids):
    """Detect whether gene IDs are Ensembl, symbols, or Entrez.

    Returns 'ensembl', 'symbol', or 'entrez'.
    """
    sample = [str(g) for g in list(gene_ids)[:100]]

    ensembl_count = sum(1 for g in sample if g.startswith("ENSG"))
    numeric_count = sum(1 for g in sample if g.isdigit())

    if ensembl_count > len(sample) * 0.5:
        return "ensembl"
    elif numeric_count > len(sample) * 0.5:
        return "entrez"
    else:
        return "symbol"


def harmonize_gene_ids(gwas, ppi, adata, mapping_df=None, target_type="symbol"):
    """Harmonize gene IDs across GWAS, PPI, and scRNA datasets (#14).

    Auto-detects ID types and converts everything to target_type.

    Parameters
    ----------
    gwas : DataFrame
    ppi : DataFrame
    adata : AnnData
    mapping_df : DataFrame, optional
        Gene mapping table. Required if conversion is needed.
    target_type : str
        Target ID type: 'symbol', 'ensembl', or 'entrez'.

    Returns (gwas, ppi, adata) with harmonized gene IDs.
    """
    gwas_type = detect_id_type(gwas["gene"])
    ppi_type = detect_id_type(set(ppi["protein1"]) | set(ppi["protein2"]))
    sc_type = detect_id_type(adata.var_names)

    logger.info("Detected ID types — GWAS: %s, PPI: %s, scRNA: %s",
                gwas_type, ppi_type, sc_type)

    # If all are already the same type, no conversion needed
    if gwas_type == ppi_type == sc_type == target_type:
        logger.info("All datasets use %s — no conversion needed", target_type)
        return gwas, ppi, adata

    if mapping_df is None:
        logger.warning("Gene ID types differ but no mapping table provided. "
                       "Provide --gene-mapping for better overlap.")
        return gwas, ppi, adata

    mapper = build_mapper(mapping_df)

    def _convert(gene_id, from_type, to_type):
        if from_type == to_type:
            return gene_id
        key = f"{from_type}_to_{to_type}"
        return mapper.get(key, {}).get(str(gene_id), gene_id)

    # Convert GWAS
    if gwas_type != target_type:
        gwas = gwas.copy()
        gwas["gene"] = gwas["gene"].apply(lambda g: _convert(g, gwas_type, target_type))
        converted = sum(1 for g in gwas["gene"] if g in mapper.get(
            f"{gwas_type}_to_{target_type}", {}))
        logger.info("Converted %d/%d GWAS genes from %s to %s",
                    converted, len(gwas), gwas_type, target_type)

    # Convert PPI
    if ppi_type != target_type:
        ppi = ppi.copy()
        ppi["protein1"] = ppi["protein1"].apply(
            lambda g: _convert(g, ppi_type, target_type))
        ppi["protein2"] = ppi["protein2"].apply(
            lambda g: _convert(g, ppi_type, target_type))

    # Convert scRNA var_names
    if sc_type != target_type:
        import anndata
        new_names = [_convert(g, sc_type, target_type) for g in adata.var_names]
        # Check for duplicates after conversion
        if len(set(new_names)) < len(new_names):
            logger.warning("Duplicate gene names after conversion — keeping first occurrence")
            seen = set()
            keep = []
            for i, name in enumerate(new_names):
                if name not in seen:
                    seen.add(name)
                    keep.append(i)
            adata = adata[:, keep].copy()
            new_names = [new_names[i] for i in keep]
        adata.var_names = new_names

    return gwas, ppi, adata
