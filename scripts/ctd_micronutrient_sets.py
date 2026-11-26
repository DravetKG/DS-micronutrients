"""Get the CTD chemical-gene interactions of a set of chemicals.

The notebooks give the chemicals by their MeSH identifiers. A query is a
hierarchical MeSH search, and only the Homo sapiens records are kept.
"""

import io
import time

import pandas as pd
import requests

BATCH_URL = "https://ctdbase.org/tools/batchQuery.go"
ORGANISM = "Homo sapiens"

INTERACTION_COLUMNS = [
    "Micronutrient",
    "ChemicalName",
    "ChemicalID",
    "CasRN",
    "GeneSymbol",
    "GeneID",
    "Organism",
    "OrganismID",
    "Interaction",
    "InteractionActions",
    "PubMedIDs",
]


def fetch_interactions(mesh_id, search_type="hierarchicalAssociations",
                       timeout=60):
    """Get the curated chemical-gene interactions of one chemical as a table."""
    response = requests.get(
        BATCH_URL,
        params={
            "inputType": "chem",
            "inputTerms": mesh_id,
            "report": "cgixns",
            "format": "tsv",
            "actionTypes": "ANY",
            "inputTermSearchType": search_type,
        },
        timeout=timeout,
    )
    response.raise_for_status()
    text = response.text.lstrip()
    if text.startswith("#"):
        text = text[1:]
    table = pd.read_csv(io.StringIO(text), sep="\t", dtype=str).fillna("")
    table.columns = [column.strip() for column in table.columns]
    return table


def fetch_all(micronutrients, pause=2.0):
    """Get the human interaction records of every chemical as one table."""
    tables = []
    for index, (name, mesh_id) in enumerate(micronutrients.items()):
        raw = fetch_interactions(mesh_id)
        human = raw[raw["Organism"] == ORGANISM].copy()
        human["Micronutrient"] = name
        tables.append(human[INTERACTION_COLUMNS])
        print(f"{name} ({mesh_id}): {len(raw):>6d} records, "
              f"{len(human):>6d} human, "
              f"{human['GeneSymbol'].nunique():>5d} genes")
        if index < len(micronutrients) - 1:
            time.sleep(pause)
    return pd.concat(tables, ignore_index=True)


def is_cotreatment(interactions):
    """Mark the records that report the micronutrient with another chemical."""
    return interactions["Interaction"].str.contains("co-treated", case=False,
                                                    na=False)


def split_references(values):
    """Get the set of distinct PubMed identifiers of a series of records."""
    return {
        item.strip()
        for value in values
        for item in str(value).split("|")
        if item.strip()
    }


def write_workbook(path, tables):
    """Write one Excel workbook, one sheet per entry of ``tables``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for sheet, table in tables.items():
            table.to_excel(writer, sheet_name=sheet[:31], index=False)
    print(f"Written to {path}")

