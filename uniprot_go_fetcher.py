"""
uniprot_go_fetcher.py

MIT License
Copyright (c) 2025

Fetch proteins annotated with a specified Gene Ontology (GO) term
from UniProt and export them to a standards-compliant CSV file.
"""

from __future__ import annotations

import json
import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any, Dict, List, Optional, Tuple

import networkx as nx
import numpy as np
import pandas as pd
import requests
from tenacity import (
    retry,
    retry_if_exception_type,
    stop_after_attempt,
    wait_exponential,
)

__all__ = [
    "UniProtAPIError",
    "BioGRIDAPIError",
    "fetch_go_proteins",
    "fetch_apoptosis_proteins",
    "fetch_reactome_data",
    "fetch_string_interactions",
    "fetch_biogrid_interactions",
    "build_interaction_network",
    "analyze_network",
    "export_network",
    "run_pipeline",
    "APOPTOSIS_GO_TERMS",
]

# --------------------------------------------------------------------------------------
# Exceptions
# --------------------------------------------------------------------------------------


class UniProtAPIError(RuntimeError):
    """Raised when the UniProt REST API returns an unrecoverable error."""


class BioGRIDAPIError(RuntimeError):
    """Raised when BioGRID returns an unrecoverable error."""


# --------------------------------------------------------------------------------------
# Internal helpers
# --------------------------------------------------------------------------------------

_BASE_URL = "https://rest.uniprot.org/uniprotkb/search"
_ALLOWED_BATCH_SIZE = 500
_DEFAULT_COLS = [
    "Entry",
    "Protein Name",
    "Gene Name",
    "Organism",
    "Protein Existence",
    "Function",
    "Sequence",
    "Length",
    "Mass (Da)",
    "Subcellular Location",
    "Pathology/Disease",
    "Cross-reference (PDB)",
    "Entry URL",
]

logger = logging.getLogger(__name__)

APOPTOSIS_GO_TERMS: Dict[str, str] = {
    "GO:0006915": "apoptotic process",
    "GO:0042981": "regulation of apoptotic process",
    "GO:0043066": "negative regulation of apoptotic process",
    "GO:0043065": "positive regulation of apoptotic process",
    "GO:0008637": "apoptotic mitochondrial changes",
    "GO:0097190": "apoptotic signaling pathway",
}

_REACTOME_PATHWAYS_URL = "https://reactome.org/ContentService/data/pathways/low/entity/{accession}?species=9606"
_REACTOME_INTERACTORS_URL = "https://reactome.org/ContentService/data/entity/{accession}/interactors"
_STRING_NETWORK_URL = "https://string-db.org/api/json/network"
_BIOGRID_URL = "https://webservice.thebiogrid.org/interactions/"
_HUB_DEGREE_PERCENTILE = 90
_STRING_MIN_SCORE = 400
_MAX_WORKERS = 8

_EXTENDED_COLS = [
    "Entry",
    "Protein Name",
    "Gene Name",
    "Organism",
    "Protein Existence",
    "Function",
    "Sequence",
    "Length",
    "Mass (Da)",
    "Subcellular Location",
    "Pathology/Disease",
    "Cross-reference (PDB)",
    "Entry URL",
    "GO_Terms",
    "Is_Drug_Target",
    "DrugBank_IDs",
    "Reactome_Pathways",
    "String_Score",
    "BioGRID_Interactions",
    "Hub_Score",
    "Betweenness_Centrality",
    "Is_Hub",
]


def _validate_params(go_id: str, batch_size: int) -> None:
    if not isinstance(go_id, str) or go_id.strip() == "" or " " in go_id or "," in go_id:
        raise ValueError("`go_id` must be a single, non-empty GO identifier string.")
    if batch_size < 1 or batch_size > _ALLOWED_BATCH_SIZE:
        raise ValueError(f"`batch_size` must be 1–{_ALLOWED_BATCH_SIZE}.")


def _rate_limited_get(get_fn, last_call: List[float], *args: Any, **kwargs: Any) -> requests.Response:
    """
    Enforce UniProt’s 10 req/s limit, then invoke `get_fn`.
    """
    min_interval = 0.1  # seconds
    now = time.monotonic()
    elapsed = now - last_call[0]
    if elapsed < min_interval:
        time.sleep(min_interval - elapsed)
    last_call[0] = time.monotonic()
    return get_fn(*args, **kwargs)


def _should_retry(resp: requests.Response) -> bool:
    return resp.status_code >= 500 or resp.status_code == 429


def _raise_for_status(resp: requests.Response) -> None:
    try:
        resp.raise_for_status()
    except requests.HTTPError as exc:
        raise UniProtAPIError(str(exc)) from exc


def _extract_text(comment_block: Dict[str, Any]) -> str:
    texts = comment_block.get("texts") or []
    if texts:
        return texts[0].get("value", "")
    return ""


def _extract_first_location(comment_block: Dict[str, Any]) -> str:
    locations = comment_block.get("subcellularLocations") or []
    if not locations:
        return ""
    loc = locations[0]
    return loc.get("location", {}).get("value", "")


def _parse_record(record: Dict[str, Any]) -> Dict[str, Any]:
    """Map a UniProt JSON record to the CSV schema."""
    # Core identifiers
    entry = record.get("primaryAccession", "")
    description = record.get("proteinDescription", {})
    rec_name = (
        description.get("recommendedName", {})
        .get("fullName", {})
        .get("value", "")
    )

    genes = record.get("genes") or []
    gene_name = ""
    if genes:
        gene = genes[0]
        gene_name = gene.get("geneName", {}).get("value", "")

    organism = record.get("organism", {}).get("scientificName", "")

    protein_existence_data = record.get("proteinExistence", {})
    if isinstance(protein_existence_data, dict):
        protein_existence = protein_existence_data.get("type", "")
    else:
        protein_existence = str(protein_existence_data) if protein_existence_data else ""

    # Comments
    comments = record.get("comments") or []
    function_text = ""
    subcellular_loc = ""
    pathology_text = ""
    for com in comments:
        ctype = com.get("commentType")
        if ctype == "FUNCTION" and not function_text:
            function_text = _extract_text(com)[:500]
        elif ctype == "SUBCELLULAR LOCATION" and not subcellular_loc:
            subcellular_loc = _extract_first_location(com)
        elif ctype == "DISEASE" and not pathology_text:
            pathology_text = _extract_text(com)

    # Sequence
    seq_block = record.get("sequence", {})
    seq = seq_block.get("value", "")
    length = seq_block.get("length") or len(seq) or 0
    mass = seq_block.get("molWeight") or 0

    # Cross-refs
    pdb_ids: List[str] = []
    for xref in record.get("uniProtKBCrossReferences") or []:
        if xref.get("database") == "PDB":
            pdb_ids.append(xref.get("id", ""))
    pdb_ids = [p for p in pdb_ids if p]

    # Entry URL
    entry_url = f"https://www.uniprot.org/uniprotkb/{entry}"

    return {
        "Entry": entry,
        "Protein Name": rec_name,
        "Gene Name": gene_name,
        "Organism": organism,
        "Protein Existence": protein_existence,
        "Function": function_text,
        "Sequence": seq,
        "Length": length,
        "Mass (Da)": mass,
        "Subcellular Location": subcellular_loc,
        "Pathology/Disease": pathology_text,
        "Cross-reference (PDB)": pdb_ids,
        "Entry URL": entry_url,
    } 


# --------------------------------------------------------------------------------------
# Robust GET with exponential back-off
# --------------------------------------------------------------------------------------

def _make_retry( 
    max_retries: int,
    backoff_factor: float,
):
    return retry(
        reraise=True,
        retry=retry_if_exception_type(requests.RequestException),
        wait=wait_exponential(multiplier=backoff_factor, min=1, exp_base=2),
        stop=stop_after_attempt(max_retries),
    )


def _build_params(go_id: str, size: int) -> Dict[str, Any]:
    return {"query": f"go:({go_id})", "format": "json", "size": size}


def _collect_go_ids(record: Dict[str, Any]) -> List[str]:
    go_ids: List[str] = []
    for xref in record.get("uniProtKBCrossReferences") or []:
        if xref.get("database") == "GO":
            go_ids.append(xref.get("id", ""))
    return go_ids


def _build_pipeline_params(go_id: str, size: int) -> Dict[str, Any]:
    """Build UniProt query params for breast cancer apoptosis pipeline."""
    # Use Swiss-Prot only (reviewed:true) and GO term
    # Note: Disease filter can be added via cc_disease field but requires specific syntax
    query = f'go:({go_id}) AND reviewed:true'
    return {"query": query, "format": "json", "size": size}


def _parse_record_extended(record: Dict[str, Any]) -> Dict[str, Any]:
    """Parse UniProt record and add GO terms and DrugBank info."""
    base = _parse_record(record)

    # Collect all GO terms
    go_ids = _collect_go_ids(record)
    base["GO_Terms"] = ";".join(go_ids)

    # Collect DrugBank cross-references
    drugbank_ids: List[str] = []
    for xref in record.get("uniProtKBCrossReferences") or []:
        if xref.get("database") == "DrugBank":
            drugbank_ids.append(xref.get("id", ""))

    base["Is_Drug_Target"] = bool(drugbank_ids)
    base["DrugBank_IDs"] = ";".join(drugbank_ids)

    return base


def _fetch_reactome_batch(
    accessions: List[str],
    timeout: int = 10,
    max_retries: int = 3,
    backoff_factor: float = 1.0,
) -> Dict[str, Tuple[List[str], List[Dict[str, Any]]]]:
    """Fetch Reactome data for multiple accessions in parallel."""
    result = {}

    with ThreadPoolExecutor(max_workers=_MAX_WORKERS) as executor:
        futures = {
            executor.submit(fetch_reactome_data, acc, timeout, max_retries, backoff_factor): acc
            for acc in accessions
        }

        for future in as_completed(futures):
            acc = futures[future]
            try:
                pathways, interactions = future.result()
                result[acc] = (pathways, interactions)
                logger.debug(f"Fetched Reactome data for {acc}: {len(pathways)} pathways, {len(interactions)} interactions")
            except Exception as e:
                logger.warning(f"Failed to fetch Reactome data for {acc}: {e}")
                result[acc] = ([], [])

    return result


def _enrich_dataframe(
    df: pd.DataFrame,
    reactome_data: Dict[str, Tuple[List[str], List[Dict[str, Any]]]],
    string_data: Dict[str, List[Dict[str, Any]]],
    biogrid_data: Dict[str, List[Dict[str, Any]]],
    metrics: Dict[str, Dict[str, Any]],
) -> pd.DataFrame:
    """Merge all external enrichment data into the protein DataFrame."""
    df = df.copy()

    # Initialize new columns
    df["Reactome_Pathways"] = ""
    df["String_Score"] = np.nan
    df["BioGRID_Interactions"] = 0
    df["Hub_Score"] = np.nan
    df["Betweenness_Centrality"] = np.nan
    df["Is_Hub"] = False

    # Fill in enrichment data
    for idx, row in df.iterrows():
        entry = row["Entry"]

        # Reactome pathways
        if entry in reactome_data:
            pathways, _ = reactome_data[entry]
            df.at[idx, "Reactome_Pathways"] = ";".join(pathways)

        # STRING score
        if entry in string_data:
            scores = [i["score"] for i in string_data[entry] if "score" in i]
            if scores:
                df.at[idx, "String_Score"] = max(scores) / 1000.0  # Normalize to 0-1

        # BioGRID interactions
        if entry in biogrid_data:
            df.at[idx, "BioGRID_Interactions"] = len(biogrid_data[entry])

        # Network metrics
        if entry in metrics["degree_centrality"]:
            df.at[idx, "Hub_Score"] = metrics["degree_centrality"][entry]
        if entry in metrics["betweenness_centrality"]:
            df.at[idx, "Betweenness_Centrality"] = metrics["betweenness_centrality"][entry]
        if entry in metrics["is_hub"]:
            df.at[idx, "Is_Hub"] = metrics["is_hub"][entry]

    # Reorder columns
    return df[_EXTENDED_COLS]


# --------------------------------------------------------------------------------------
# Public API
# --------------------------------------------------------------------------------------


def fetch_apoptosis_proteins(
    go_terms: Dict[str, str] = None,
    batch_size: int = 500,
    timeout: int = 10,
    max_retries: int = 3,
    backoff_factor: float = 1.0,
) -> pd.DataFrame:
    """
    Retrieve proteins annotated with breast cancer apoptosis GO terms from UniProt.

    Parameters
    ----------
    go_terms : Dict[str, str], optional
        Dictionary mapping GO IDs to descriptions. Default is APOPTOSIS_GO_TERMS.
    batch_size : int, default 500
        Number of entries per API request (≤500).
    timeout : int, default 10
        Per-request timeout in seconds.
    max_retries : int, default 3
        Maximum retry attempts for each request.
    backoff_factor : float, default 1.0
        Exponential back-off multiplier (initial wait = backoff_factor).

    Returns
    -------
    pandas.DataFrame
        Retrieved protein records with extended columns (GO_Terms, Is_Drug_Target, DrugBank_IDs).

    Raises
    ------
    UniProtAPIError
        If an unrecoverable API error occurs.
    """
    if go_terms is None:
        go_terms = APOPTOSIS_GO_TERMS

    # Prepare retry decorator
    robust_get = _make_retry(max_retries, backoff_factor)(requests.get)

    def _robust_get(url: str, *, params: Dict[str, Any]) -> requests.Response:
        return robust_get(url, params=params, timeout=timeout)

    # Collect all rows from all GO terms
    all_rows: List[Dict[str, Any]] = []
    last_call = [0.0]

    for go_id, go_label in go_terms.items():
        logger.info(f"Fetching proteins for {go_id} ({go_label})")
        url = _BASE_URL
        params = _build_pipeline_params(go_id, batch_size)

        go_rows: List[Dict[str, Any]] = []
        while url:
            resp = _rate_limited_get(_robust_get, last_call, url, params=params)
            _raise_for_status(resp)

            payload = resp.json()
            for rec in payload.get("results", []):
                # Validate GO ID presence
                if go_id not in _collect_go_ids(rec):
                    continue
                go_rows.append(_parse_record_extended(rec))

            url = payload.get("next")
            params = None

        logger.info(f"Fetched {len(go_rows)} records for {go_id}")
        all_rows.extend(go_rows)

    # Deduplicate by Entry, merging GO_Terms
    if not all_rows:
        raise ValueError("No proteins found for any apoptosis GO term.")

    df_temp = pd.DataFrame(all_rows)
    deduplicated_rows = {}

    for _, row in df_temp.iterrows():
        entry = row["Entry"]
        if entry not in deduplicated_rows:
            deduplicated_rows[entry] = row.to_dict()
        else:
            # Merge GO terms
            existing_go = set(deduplicated_rows[entry]["GO_Terms"].split(";")) if deduplicated_rows[entry]["GO_Terms"] else set()
            new_go = set(row["GO_Terms"].split(";")) if row["GO_Terms"] else set()
            merged_go = existing_go | new_go
            deduplicated_rows[entry]["GO_Terms"] = ";".join(sorted(merged_go))

    df = pd.DataFrame(list(deduplicated_rows.values()))

    # Ensure all expected base columns exist
    for col in _DEFAULT_COLS:
        if col not in df.columns:
            df[col] = ""

    # Ensure extended columns (from _parse_record_extended) exist
    for col in ["GO_Terms", "Is_Drug_Target", "DrugBank_IDs"]:
        if col not in df.columns:
            df[col] = "" if col != "Is_Drug_Target" else False

    logger.info(f"Final deduplicated count: {len(df)} proteins")

    # Return columns in order: base columns + extended columns added by _parse_record_extended
    cols_to_return = _DEFAULT_COLS + ["GO_Terms", "Is_Drug_Target", "DrugBank_IDs"]
    return df[[c for c in cols_to_return if c in df.columns]]


def fetch_reactome_data(
    accession: str,
    timeout: int = 10,
    max_retries: int = 3,
    backoff_factor: float = 1.0,
) -> Tuple[List[str], List[Dict[str, Any]]]:
    """
    Fetch Reactome pathway membership and interactions for a protein.

    Parameters
    ----------
    accession : str
        UniProt accession (e.g., "P04637").
    timeout : int, default 10
        Per-request timeout in seconds.
    max_retries : int, default 3
        Maximum retry attempts.
    backoff_factor : float, default 1.0
        Exponential back-off multiplier.

    Returns
    -------
    Tuple[List[str], List[Dict]]
        Pathway names and list of interactions with score.
        Returns ([], []) if protein not found in Reactome (404).
    """
    robust_get = _make_retry(max_retries, backoff_factor)(requests.get)
    last_call = [0.0]

    try:
        # Fetch pathways
        url = _REACTOME_PATHWAYS_URL.format(accession=accession)
        resp = _rate_limited_get(robust_get, last_call, url, params={}, timeout=timeout)

        if resp.status_code == 404:
            return ([], [])

        _raise_for_status(resp)
        pathway_list = resp.json()
        pathways = [p.get("displayName", "") for p in pathway_list]

        # Fetch interactors
        url = _REACTOME_INTERACTORS_URL.format(accession=accession)
        resp = _rate_limited_get(robust_get, last_call, url, params={}, timeout=timeout)

        if resp.status_code == 404:
            return (pathways, [])

        _raise_for_status(resp)
        data = resp.json()
        entities = data.get("entities", [])
        interactions = [
            {
                "partner": e.get("interactorB", {}).get("acc", ""),
                "score": e.get("score", 0),
                "source": "Reactome",
            }
            for e in entities
            if e.get("interactorB", {}).get("acc")
        ]

        return (pathways, interactions)

    except Exception as e:
        logger.warning(f"Error fetching Reactome data for {accession}: {e}")
        return ([], [])


def fetch_string_interactions(
    accessions: List[str],
    gene_to_accession: Dict[str, str] = None,
    species: int = 9606,
    min_score: int = _STRING_MIN_SCORE,
    timeout: int = 30,
    max_retries: int = 3,
    backoff_factor: float = 1.0,
) -> Dict[str, List[Dict[str, Any]]]:
    """
    Fetch protein-protein interactions from STRING database.

    Parameters
    ----------
    accessions : List[str]
        List of UniProt accessions.
    gene_to_accession : Dict[str, str], optional
        Mapping of gene symbols to UniProt accessions for reverse mapping.
    species : int, default 9606
        NCBI taxonomy ID (human).
    min_score : int, default 400
        Minimum interaction score (0-1000).
    timeout : int, default 30
        Per-request timeout in seconds.
    max_retries : int, default 3
        Maximum retry attempts.
    backoff_factor : float, default 1.0
        Exponential back-off multiplier.

    Returns
    -------
    Dict[str, List[Dict]]
        Mapping of accession to list of interactions.
    """
    if gene_to_accession is None:
        gene_to_accession = {}

    result: Dict[str, List[Dict[str, Any]]] = {acc: [] for acc in accessions}
    robust_get = _make_retry(max_retries, backoff_factor)(requests.get)
    last_call = [0.0]

    # Chunk accessions (STRING accepts ~2000 identifiers, but we'll use smaller chunks)
    chunk_size = 100
    for i in range(0, len(accessions), chunk_size):
        chunk = accessions[i : i + chunk_size]
        identifiers = ";".join(chunk)

        try:
            params = {
                "identifiers": identifiers,
                "species": species,
                "required_score": min_score,
            }

            resp = _rate_limited_get(robust_get, last_call, _STRING_NETWORK_URL, params=params, timeout=timeout)
            _raise_for_status(resp)
            data = resp.json()

            # Process edges — gene_to_accession maps gene symbol → UniProt accession.
            # STRING returns gene names (preferredName_A/B), not UniProt accessions,
            # so we look them up via gene_to_accession rather than comparing to chunk.
            for edge in data:
                name_a = edge.get("preferredName_A", "")
                name_b = edge.get("preferredName_B", "")
                score = edge.get("score", 0)

                acc_a = gene_to_accession.get(name_a)
                acc_b = gene_to_accession.get(name_b)

                if acc_a and acc_a in result:
                    result[acc_a].append({
                        "partner": name_b,
                        "partner_acc": acc_b or "",
                        "score": score / 1000.0,
                        "source": "STRING",
                    })
                if acc_b and acc_b in result:
                    result[acc_b].append({
                        "partner": name_a,
                        "partner_acc": acc_a or "",
                        "score": score / 1000.0,
                        "source": "STRING",
                    })

            logger.debug(f"Fetched STRING interactions for {len(chunk)} proteins")

        except Exception as e:
            logger.warning(f"Error fetching STRING interactions for chunk {i//chunk_size}: {e}")

    return result


def fetch_biogrid_interactions(
    gene_to_accession: Dict[str, str],
    api_key: Optional[str] = None,
    timeout: int = 30,
    max_retries: int = 3,
    backoff_factor: float = 1.0,
) -> Dict[str, List[Dict[str, Any]]]:
    """
    Fetch curated protein-protein interactions from BioGRID.

    Parameters
    ----------
    gene_to_accession : Dict[str, str]
        Mapping of gene symbols to UniProt accessions.
    api_key : str, optional
        BioGRID API key. If None, returns empty dict.
    timeout : int, default 30
        Per-request timeout in seconds.
    max_retries : int, default 3
        Maximum retry attempts.
    backoff_factor : float, default 1.0
        Exponential back-off multiplier.

    Returns
    -------
    Dict[str, List[Dict]]
        Mapping of accession to list of BioGRID interactions.
    """
    if not api_key:
        logger.info("BioGRID API key not provided, skipping BioGRID interactions")
        return {}

    result: Dict[str, List[Dict[str, Any]]] = {acc: [] for acc in gene_to_accession.values()}
    robust_get = _make_retry(max_retries, backoff_factor)(requests.get)
    last_call = [0.0]

    genes = list(gene_to_accession.keys())
    chunk_size = 50

    def _fetch_biogrid_chunk(gene_chunk: List[str]) -> Dict[str, List[Dict[str, Any]]]:
        """Fetch a chunk of genes from BioGRID."""
        chunk_result: Dict[str, List[Dict[str, Any]]] = {
            gene_to_accession[g]: [] for g in gene_chunk if g in gene_to_accession
        }

        try:
            gene_list = "|".join(gene_chunk)
            params = {
                "accesskey": api_key,
                "searchNames": "true",
                "geneList": gene_list,
                "organism": "9606",
                "format": "json",
                "selfInteractionsExcluded": "true",
                "includeEvidence": "true",
            }

            resp = _rate_limited_get(robust_get, last_call, _BIOGRID_URL, params=params, timeout=timeout)

            if resp.status_code == 401:
                raise BioGRIDAPIError("Invalid BioGRID API key")
            if resp.status_code == 429:
                raise BioGRIDAPIError("BioGRID rate limit exceeded")

            _raise_for_status(resp)
            data = resp.json()

            # BioGRID returns a dict keyed by interaction ID
            for _, interaction in data.items():
                symbol_a = interaction.get("OFFICIAL_SYMBOL_A", "")
                symbol_b = interaction.get("OFFICIAL_SYMBOL_B", "")
                experimental_system = interaction.get("EXPERIMENTAL_SYSTEM", "")

                acc_a = gene_to_accession.get(symbol_a)
                acc_b = gene_to_accession.get(symbol_b)

                if acc_a and acc_a in chunk_result:
                    chunk_result[acc_a].append({
                        "partner_gene": symbol_b,
                        "interaction_type": experimental_system,
                        "source": "BioGRID",
                    })

                if acc_b and acc_b in chunk_result:
                    chunk_result[acc_b].append({
                        "partner_gene": symbol_a,
                        "interaction_type": experimental_system,
                        "source": "BioGRID",
                    })

            return chunk_result

        except Exception as e:
            logger.warning(f"Error fetching BioGRID interactions for chunk: {e}")
            return chunk_result

    # Parallel fetch using ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=_MAX_WORKERS) as executor:
        futures = {
            executor.submit(_fetch_biogrid_chunk, genes[i : i + chunk_size]): i
            for i in range(0, len(genes), chunk_size)
        }

        for future in as_completed(futures):
            try:
                chunk_result = future.result()
                for acc, interactions in chunk_result.items():
                    result[acc].extend(interactions)
            except Exception as e:
                logger.warning(f"BioGRID fetch failed: {e}")

    return result


def build_interaction_network(
    df: pd.DataFrame,
    reactome_data: Dict[str, Tuple[List[str], List[Dict[str, Any]]]],
    string_data: Dict[str, List[Dict[str, Any]]],
    biogrid_data: Dict[str, List[Dict[str, Any]]],
) -> nx.Graph:
    """
    Build a protein interaction network from multiple sources.

    Parameters
    ----------
    df : pd.DataFrame
        Protein DataFrame with Entry column.
    reactome_data : Dict
        Reactome pathway and interaction data.
    string_data : Dict
        STRING interaction data.
    biogrid_data : Dict
        BioGRID interaction data.

    Returns
    -------
    networkx.Graph
        Undirected graph with protein nodes and interaction edges.
    """
    G = nx.Graph()

    # Add nodes from df with metadata
    for _, row in df.iterrows():
        entry = row["Entry"]
        G.add_node(
            entry,
            protein_name=row.get("Protein Name", ""),
            gene_name=row.get("Gene Name", ""),
            organism=row.get("Organism", ""),
            function=row.get("Function", "")[:100] if row.get("Function") else "",
            go_terms=(row.get("GO_Terms", "").split(";") if row.get("GO_Terms") else []),
            reactome_pathways=(row.get("Reactome_Pathways", "").split(";") if row.get("Reactome_Pathways") else []),
            is_drug_target=row.get("Is_Drug_Target", False),
            drugbank_ids=(row.get("DrugBank_IDs", "").split(";") if row.get("DrugBank_IDs") else []),
            external=False,
        )

    # Add edges from Reactome
    for acc, (_, interactions) in reactome_data.items():
        for interaction in interactions:
            partner = interaction.get("partner", "")
            score = interaction.get("score", 0)
            source = interaction.get("source", "Reactome")

            if partner and partner != acc:
                # Add external node if not in core set
                if partner not in G:
                    G.add_node(partner, external=True)

                # Add or update edge
                if G.has_edge(acc, partner):
                    edge_data = G.edges[acc, partner]
                    sources = edge_data.get("source", "").split(";")
                    if source not in sources:
                        sources.append(source)
                    edge_data["source"] = ";".join(sources)
                    edge_data["score"] = max(edge_data.get("score", 0), score)
                else:
                    G.add_edge(acc, partner, source=source, score=score)

    # Add edges from STRING (similar logic)
    for acc, interactions in string_data.items():
        for interaction in interactions:
            partner = interaction.get("partner", "")
            score = interaction.get("score", 0)
            source = interaction.get("source", "STRING")

            if partner and partner != acc:
                if partner not in G:
                    G.add_node(partner, external=True)

                if G.has_edge(acc, partner):
                    edge_data = G.edges[acc, partner]
                    sources = edge_data.get("source", "").split(";")
                    if source not in sources:
                        sources.append(source)
                    edge_data["source"] = ";".join(sources)
                    edge_data["score"] = max(edge_data.get("score", 0), score)
                else:
                    G.add_edge(acc, partner, source=source, score=score)

    # Add edges from BioGRID
    for acc, interactions in biogrid_data.items():
        for interaction in interactions:
            partner = interaction.get("partner_gene", "")
            interaction_type = interaction.get("interaction_type", "")
            source = interaction.get("source", "BioGRID")

            if partner and partner != acc:
                if partner not in G:
                    G.add_node(partner, external=True)

                if G.has_edge(acc, partner):
                    edge_data = G.edges[acc, partner]
                    sources = edge_data.get("source", "").split(";")
                    if source not in sources:
                        sources.append(source)
                    edge_data["source"] = ";".join(sources)
                else:
                    G.add_edge(acc, partner, source=source, interaction_type=interaction_type)

    logger.info(f"Built network with {len(G.nodes())} nodes and {len(G.edges())} edges")
    return G


def analyze_network(G: nx.Graph) -> Dict[str, Dict[str, Any]]:
    """
    Analyze network topology and centrality.

    Parameters
    ----------
    G : networkx.Graph
        Protein interaction network.

    Returns
    -------
    Dict
        Dictionary with degree_centrality, betweenness_centrality, and is_hub.
    """
    if len(G) == 0:
        raise ValueError("Network has no nodes")

    # Compute centrality measures
    deg_cent = nx.degree_centrality(G)
    btw_cent = nx.betweenness_centrality(G, k=min(200, len(G)), normalized=True, seed=42)

    # Hub detection: top percentile by degree centrality
    deg_values = list(deg_cent.values())
    threshold = np.percentile(deg_values, _HUB_DEGREE_PERCENTILE)
    is_hub = {node: deg_cent[node] >= threshold for node in G.nodes()}

    # Set node attributes
    nx.set_node_attributes(G, deg_cent, "degree_centrality")
    nx.set_node_attributes(G, btw_cent, "betweenness_centrality")
    nx.set_node_attributes(G, is_hub, "is_hub")

    logger.info(f"Network analysis: {sum(is_hub.values())} hub proteins identified")

    return {
        "degree_centrality": deg_cent,
        "betweenness_centrality": btw_cent,
        "is_hub": is_hub,
    }


def export_network(G: nx.Graph, json_path: str = "apoptosis_breast_cancer_network.json") -> None:
    """
    Export network to JSON in dual format (networkx + Cytoscape compatible).

    Parameters
    ----------
    G : networkx.Graph
        Protein interaction network.
    json_path : str
        Output file path.
    """
    # Node-link format for networkx
    node_link = nx.node_link_data(G)

    # Cytoscape elements format
    elements = {
        "nodes": [{"data": {"id": n, **G.nodes[n]}} for n in G.nodes()],
        "edges": [
            {
                "data": {
                    "id": f"{u}__{v}",
                    "source": u,
                    "target": v,
                    **G.edges[u, v],
                }
            }
            for u, v in G.edges()
        ],
    }

    output = {
        "node_link_graph": node_link,
        "cytoscape_elements": elements,
    }

    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, default=str)

    logger.info(f"Network exported to {json_path}")


def run_pipeline(
    go_terms: Dict[str, str] = None,
    biogrid_api_key: Optional[str] = None,
    batch_size: int = 500,
    timeout: int = 10,
    max_retries: int = 3,
    backoff_factor: float = 1.0,
    string_min_score: int = _STRING_MIN_SCORE,
    output_csv: str = "breast_cancer_apoptosis_proteins.csv",
    output_json: str = "breast_cancer_apoptosis_network.json",
) -> Tuple[pd.DataFrame, nx.Graph]:
    """
    Run the complete breast cancer apoptosis biomarker discovery pipeline.

    Parameters
    ----------
    go_terms : Dict[str, str], optional
        GO terms to query. Default is APOPTOSIS_GO_TERMS.
    biogrid_api_key : str, optional
        BioGRID API key. If None, BioGRID data is skipped.
    batch_size : int, default 500
        Batch size for UniProt queries.
    timeout : int, default 10
        Request timeout in seconds.
    max_retries : int, default 3
        Maximum retry attempts.
    backoff_factor : float, default 1.0
        Exponential back-off multiplier.
    string_min_score : int, default 400
        Minimum STRING interaction score.
    output_csv : str
        Output CSV file path.
    output_json : str
        Output JSON network file path.

    Returns
    -------
    Tuple[pd.DataFrame, nx.Graph]
        Enriched protein DataFrame and interaction network.
    """
    if go_terms is None:
        go_terms = APOPTOSIS_GO_TERMS

    logger.info("Starting breast cancer apoptosis biomarker pipeline")

    # Step 1: Fetch proteins from UniProt
    logger.info("Step 1: Fetching apoptosis proteins from UniProt")
    df = fetch_apoptosis_proteins(go_terms, batch_size, timeout, max_retries, backoff_factor)
    logger.info(f"Fetched {len(df)} proteins")

    accessions = df["Entry"].tolist()
    gene_to_acc = dict(zip(df["Gene Name"], df["Entry"]))

    # Step 2: Fetch Reactome data
    logger.info("Step 2: Fetching Reactome pathway data")
    reactome_data = _fetch_reactome_batch(accessions, timeout, max_retries, backoff_factor)
    logger.info(f"Fetched Reactome data for {len(reactome_data)} proteins")

    # Step 3: Fetch STRING interactions
    logger.info("Step 3: Fetching STRING interactions")
    string_data = fetch_string_interactions(accessions, gene_to_acc, min_score=string_min_score, timeout=timeout, max_retries=max_retries, backoff_factor=backoff_factor)
    logger.info(f"Fetched STRING data for {sum(1 for v in string_data.values() if v)} proteins")

    # Step 4: Fetch BioGRID interactions
    logger.info("Step 4: Fetching BioGRID interactions")
    biogrid_data = fetch_biogrid_interactions(gene_to_acc, biogrid_api_key, timeout, max_retries, backoff_factor)
    logger.info(f"Fetched BioGRID data for {sum(1 for v in biogrid_data.values() if v)} proteins")

    # Step 5: Build network
    logger.info("Step 5: Building interaction network")
    G = build_interaction_network(df, reactome_data, string_data, biogrid_data)

    # Step 6: Analyze network
    logger.info("Step 6: Analyzing network topology")
    metrics = analyze_network(G)

    # Step 7: Enrich DataFrame
    logger.info("Step 7: Enriching DataFrame with network metrics")
    enriched_df = _enrich_dataframe(df, reactome_data, string_data, biogrid_data, metrics)

    # Step 8: Export results
    logger.info("Step 8: Exporting results")
    enriched_df.to_csv(output_csv, index=False, encoding="utf-8", lineterminator="\n")
    export_network(G, output_json)

    logger.info(f"Pipeline complete. Results saved to {output_csv} and {output_json}")
    return (enriched_df, G)


def fetch_go_proteins(
    go_id: str = "GO:0006915",
    batch_size: int = 500,
    timeout: int = 10,
    max_retries: int = 3,
    backoff_factor: float = 1.0,
    output_csv: Optional[str] = "go_0097190_proteins.csv",
) -> pd.DataFrame:
    """
    Retrieve proteins annotated with `go_id` from UniProt and return a DataFrame.

    Parameters
    ----------
    go_id : str, default "GO:0006915"
        Gene Ontology identifier (single term).
    batch_size : int, default 500
        Number of entries per API request (≤500).
    timeout : int, default 10
        Per-request timeout in seconds.
    max_retries : int, default 3
        Maximum retry attempts for each request.
    backoff_factor : float, default 1.0
        Exponential back-off multiplier (initial wait = backoff_factor).
    output_csv : str | None, default "go_0097190_proteins.csv"
        Path to CSV file to write; if None, no file is written.

    Returns
    -------
    pandas.DataFrame
        Retrieved protein records.

    Raises
    ------
    UniProtAPIError
        If an unrecoverable API error occurs.
    ValueError
        If post-validation fails or parameters are invalid.
    """
    _validate_params(go_id, batch_size)

    # Prepare retry decorator with runtime parameters ----------------------------------
    robust_get = _make_retry(max_retries, backoff_factor)(requests.get)

    def _robust_get(url: str, *, params: Dict[str, Any]) -> requests.Response:  # noqa: D401
        return robust_get(url, params=params, timeout=timeout)

    # Time tracking for rate-limit compliance -----------------------------------------
    last_call = [0.0]  # mutable container for closure

    url = _BASE_URL
    params = _build_params(go_id, batch_size)

    rows: List[Dict[str, Any]] = []
    while url:
        resp = _rate_limited_get(robust_get, last_call, url, params=params)
        _raise_for_status(resp)

        payload = resp.json()
        for rec in payload.get("results", []):
            # --- Validation (GO ID presence at record level) -------------------------
            if go_id not in _collect_go_ids(rec):
                # Skip silently; final validation will catch if any record missing.
                continue
            rows.append(_parse_record(rec))

        # Pagination ------------------------------------------------------------------
        url = payload.get("next")
        params = None  # subsequent requests already encoded in 'next' URL

    # Convert to DataFrame ------------------------------------------------------------
    df = pd.DataFrame(rows, columns=_DEFAULT_COLS)

    # Post-retrieval validation -------------------------------------------------------
    if df.empty:
        raise ValueError(f"No proteins found for GO term {go_id}.")

    missing = df[
        ~df["Entry"].isin({r["Entry"] for r in rows})
    ]
    if not missing.empty:
        raise ValueError("Validation failed: missing GO annotation in some records.")

    # Optional CSV export -------------------------------------------------------------
    if output_csv is not None:
        df.to_csv(output_csv, index=False, encoding="utf-8", lineterminator="\n")

    return df
