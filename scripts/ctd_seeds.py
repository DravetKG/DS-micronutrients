"""The seed gene sets of the micronutrient colocalization.

Each micronutrient set is the union of its CTD genes and the genes of its
primary pathways, cut to the HGNC protein-coding genes. The CTD genes are read
from the workbook of the analysis, which already drops
the co-treatment records and applies one reference threshold per set. The pathway genes come
from ``pathway_genes``.

``KETO_SEEDS`` selects the analysis folder and its workbook:
- "pathways": ``results/interventions_keto_wp``. The workbook holds the ten
  micronutrients only, so the keto diet set is only its primary pathway genes.
- "ctd": ``results/interventions_keto_ctd``. The workbook that
  ``interventions_keto_ctd_1_ctd.ipynb`` writes holds the ten micronutrients and the keto diet.
"""

from functools import lru_cache
from pathlib import Path

import pandas as pd

import pathway_genes

ROOT = Path(__file__).resolve().parent.parent
ANALYSIS = ROOT / "results" / {"pathways": "interventions_keto_wp",
                               "ctd": "interventions_keto_ctd"}[pathway_genes.KETO_SEEDS]
WORKBOOK = ANALYSIS / "ctd" / {"pathways": "ctd_micronutrient_sets.xlsx",
                               "ctd": "ctd_intervention_sets.xlsx"}[pathway_genes.KETO_SEEDS]
SHEET = "Genes_filtered"

KEYS = {
    "vita": "Vitamin A",
    "vitd": "Vitamin D",
    "vitc": "Vitamin C",
    "vite": "Vitamin E",
    "vitb6": "Vitamin B6",
    "vitb12": "Vitamin B12",
    "iron": "Iron",
    "folate": "Folic Acid",
    "zinc": "Zinc",
    "selenium": "Selenium",
    "keto": "Keto diet",
}

LABELS = {
    "vita": "vitamin A",
    "vitd": "vitamin D",
    "vitc": "vitamin C",
    "vite": "vitamin E",
    "vitb6": "vitamin B6",
    "vitb12": "vitamin B12",
    "iron": "iron",
    "folate": "folic acid",
    "zinc": "zinc",
    "selenium": "selenium",
    "keto": "keto diet",
}


@lru_cache(maxsize=None)
def _filtered_genes(workbook=None):
    """The sheet of genes that the notebook kept, one row per set and gene."""
    path = Path(workbook) if workbook else WORKBOOK
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found; run interventions_keto_wp_1_ctd.ipynb or interventions_keto_ctd_1_ctd.ipynb first"
        )
    return pd.read_excel(path, sheet_name=SHEET)


def ctd_genes(key, workbook=None):
    """``(CTD symbols, n_references_used)`` of one micronutrient."""
    table = _filtered_genes(workbook)
    table = table[table["Micronutrient"] == KEYS[key]]
    threshold = int(table["RefThreshold"].iloc[0]) if len(table) else None
    return set(table["GeneSymbol"].astype(str)), threshold


def primary_pathway_genes(key):
    """The protein-coding genes of the primary pathways of one micronutrient."""
    table = pathway_genes.primary_pathway_genes()
    return set(table.loc[table["Micronutrient"].str.lower() == KEYS[key].lower(),
                         "GeneSymbol"])


def genes_for(key, workbook=None):
    """``(symbols, n_references_used)`` of one gene set.

    A micronutrient set is the union of its CTD and primary pathway genes, cut
    to the HGNC protein-coding genes.
    """
    ctd, threshold = ctd_genes(key, workbook)
    symbols = ((ctd | primary_pathway_genes(key))
               & set(pathway_genes.hgnc_protein_coding()["symbol"]))
    return sorted(symbols), threshold


def provenance_table(workbook=None, keys=None):
    """One row per micronutrient and gene, with the source of the gene."""
    pathways = pathway_genes.primary_pathway_genes()
    rows = []
    for key in keys or KEYS:
        ctd, _ = ctd_genes(key, workbook)
        mine = pathways[pathways["Micronutrient"].str.lower() == KEYS[key].lower()]
        accessions = mine.groupby("GeneSymbol")["Accession"].agg(
            lambda v: "|".join(sorted(v)))
        for gene in sorted(ctd | set(accessions.index)):
            rows.append({"key": key, "micronutrient": LABELS[key],
                         "GeneSymbol": gene, "in_ctd": gene in ctd,
                         "pathways": accessions.get(gene, "")})
    return pd.DataFrame(rows)


def seed_table(workbook=None, keys=None):
    """One row per gene set: gene count by source and the CTD threshold it used."""
    rows = []
    for key in keys or LABELS:
        symbols, threshold = genes_for(key, workbook)
        row = {"key": key, "micronutrient": LABELS[key],
               "min_references_used": threshold}
        ctd, _ = ctd_genes(key, workbook)
        pathway = primary_pathway_genes(key)
        row.update(n_ctd=len(ctd), n_pathway=len(pathway),
                   n_ctd_and_pathway=len(ctd & pathway))
        row["n_genes"] = len(symbols)
        rows.append(row)
    table = pd.DataFrame(rows)
    counts = [c for c in table if c.startswith("n_") or c == "min_references_used"]
    return table.astype({c: "Int64" for c in counts})
