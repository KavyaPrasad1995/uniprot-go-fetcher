# UniProt GO Fetcher

Automated protein biomarker discovery pipeline — queries UniProt by Gene Ontology term, then cross-references candidates across Reactome, STRING, and BioGRID to rank proteins by network importance.

Built to compress days of manual database cross-referencing into a single pipeline run, with direct application to drug target prioritization in cancer and genetic disease research.

---

## The Problem It Solves

Identifying candidate biomarkers for a biological process (e.g., apoptosis dysregulation in cancer) requires cross-referencing multiple databases:

- Which proteins are annotated to this process?
- Which pathways do they participate in?
- Which interact with each other, and how strongly?
- Which are the most connected — and therefore the most promising targets?

Doing this manually for even a single GO term can take days. This pipeline does it in minutes.

---

## How It Works

```
GO term (e.g. apoptotic signaling pathway)
        │
        ▼
 ┌─────────────────┐
 │  UniProt REST   │  Paginated fetch, up to 500 proteins/batch
 │  API query      │  Rate-limited to 10 req/s with exponential backoff
 └────────┬────────┘
          │  ~hundreds of proteins with gene names, sequences, function annotations
          ▼
 ┌──────────────────────────────────────────┐
 │         Parallel enrichment (8 workers)  │
 │                                          │
 │  Reactome  →  signaling/metabolic paths  │
 │  STRING    →  protein-protein interactions│
 │  BioGRID   →  genetic/physical interactions│
 └────────┬─────────────────────────────────┘
          │  enriched protein records
          ▼
 ┌─────────────────┐
 │  NetworkX graph │  Nodes = proteins, edges = interactions (weighted by score)
 │  analysis       │  Metrics: degree centrality, betweenness centrality, hub detection
 └────────┬────────┘
          │
          ▼
  CSV  +  JSON graph
  (ranked candidate target list)
```

---

## Why This Matters for Biomarker Discovery

**Gene Ontology terms** are the standard vocabulary for describing what proteins do. A GO term like `GO:0097190` (apoptotic signaling pathway) captures all proteins your cell uses to execute programmed cell death — exactly the process that goes wrong in cancer when cells refuse to die.

**Hub proteins** (high betweenness centrality in the interaction network) are statistically more likely to be essential nodes in a pathway. When a hub is also a known disease gene, it becomes a strong drug target candidate.

This pipeline gives you a ranked shortlist: instead of reviewing hundreds of proteins manually, you get a scored, network-informed list of candidates to investigate further.

---

## Quick Start

**Step 1: Set up virtual environment and install dependencies**
```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

**Step 2: Run the pipeline** (apoptotic signaling pathway, default)
```bash
python3 -c "
import logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
from uniprot_go_fetcher import run_pipeline
run_pipeline()
"
```

Output files appear in `data/output/`:
- `go_0097190_proteins.csv` — enriched protein table with network metrics
- `protein_network.json` — interaction graph (import into Cytoscape or NetworkX)

**Step 3 (Optional): Add BioGRID API key for richer interaction data**
```bash
cp .env.example .env
# edit .env and add your BIOGRID_API_KEY (free at webservice.thebiogrid.org)
```

---

## Using a Different GO Term

```python
from uniprot_go_fetcher import run_pipeline

# DNA damage response — relevant to BRCA1/2 research
run_pipeline(go_id="GO:0006974", output_csv="data/output/dna_damage.csv")
```

**Apoptosis-related GO terms included:**

| GO ID | Process |
|-------|---------|
| `GO:0006915` | apoptotic process |
| `GO:0042981` | regulation of apoptotic process |
| `GO:0043066` | negative regulation of apoptotic process |
| `GO:0043065` | positive regulation of apoptotic process |
| `GO:0008637` | apoptotic mitochondrial changes |
| `GO:0097190` | apoptotic signaling pathway *(default)* |

---

## Output Columns

**Identity & function**

| Column | Description |
|--------|-------------|
| `Entry` | UniProt accession ID (e.g. P04637 = TP53) |
| `Protein Name` | Full protein name |
| `Gene Name` | HGNC gene symbol |
| `Organism` | Species |
| `Function` | Curated functional description |
| `Pathology/Disease` | Associated diseases (from UniProt) |

**Network metrics (the prioritization layer)**

| Column | Description |
|--------|-------------|
| `Hub_Score` | Normalized degree centrality — how many proteins this one connects to |
| `Betweenness_Centrality` | How often this protein lies on the shortest path between others — proxy for essentiality |
| `Is_Hub` | Boolean flag — top 10% by hub score |
| `String_Score` | Highest STRING confidence score across all interactions |
| `BioGRID_Interactions` | Number of BioGRID-confirmed interactions |
| `Reactome_Pathways` | Comma-separated list of Reactome pathway names |

---

## Technical Notes

- **Concurrency** — 8 parallel workers for enrichment API calls; thread-safe with locks around shared state
- **Rate limiting** — UniProt: 10 req/s hard cap enforced; STRING and BioGRID: exponential backoff with up to 3 retries
- **Batch size** — UniProt pagination at 500 proteins/page, cursor-based to avoid offset drift
- **Runtime** — 2–10 minutes depending on protein count and network size
- **Python 3.9+** required

---

## Notebooks

`notebooks/exploration.ipynb` — interactive walkthrough of the pipeline: step-by-step API calls, intermediate data inspection, and network visualization.

---

## License

MIT — see [LICENSE](LICENSE)
# Updated
