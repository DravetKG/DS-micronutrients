"""Comparison of the two keto diet seed sets and of their colocalization results.

Set ``wp``: Reactome R-HSA-74182 and WikiPathways WP5639 (ketogenic diet in
epileptogenesis), the results in ``results/interventions_keto_wp``.
Set ``ctd``: Reactome R-HSA-74182 and the CTD ketone body genes, the results in
``results/interventions_keto_ctd``.
The gene descriptions are the HGNC approved name and the HGNC gene group.
"""

import hashlib
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib_venn import venn2

import pathway_genes

ROOT = Path(__file__).resolve().parent.parent
RESULTS = {"wp": ROOT / "results" / "interventions_keto_wp" / "coloc",
           "ctd": ROOT / "results" / "interventions_keto_ctd" / "coloc"}
NAMES = {"wp": "Reactome + WikiPathways\n(keto in epileptogenesis)",
         "ctd": "Reactome + CTD\n(ketone bodies)"}
SHORT = {"wp": "Reactome + WikiPathways (keto in epileptogenesis)",
         "ctd": "Reactome + CTD (ketone bodies)"}
COLORS = {"wp": "#eb6834", "ctd": "#2a78d6"}
OUT = ROOT / "results" / "keto_comparison"
CTD_KETO = ROOT / "results" / "interventions_keto_ctd" / "ctd" / "ctd_intervention_sets.xlsx"
NPS_DIR = ROOT / "work" / "nps_sets"
NETWORK_OF = {"dravet": "pcnet22_brain", "cakut": "pcnet22_kidney"}
LABEL_OF = {"dravet": "Dravet", "cakut": "CAKUT"}
TISSUE_OF = {"dravet": "brain", "cakut": "kidney"}
NPS_THRESHOLD = 1.5

INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#d9d8d4", "#fcfcfb"
SOURCE_COLORS = {"Reactome": INK, "WikiPathways": COLORS["wp"], "CTD": COLORS["ctd"]}


def _read(path):
    return pd.read_csv(path, sep="\t")


def seed_sets():
    """The keto seed symbols of both runs, as the provenance tables give them."""
    return {key: set(_read(RESULTS[key] / "tables" / "seed_provenance.tsv")
                     .query("key == 'keto'")["GeneSymbol"]) for key in RESULTS}


def seed_table():
    """One row per keto seed gene: its sources, its set and its HGNC description."""
    reactome = set(pathway_genes.pathway_genes("Reactome", "R-HSA-74182")[0])
    wikipathways = set(pathway_genes.pathway_genes("WikiPathways", "WP5639")[0])
    ctd = (pd.read_excel(CTD_KETO, sheet_name="Genes_filtered")
           .query("Micronutrient == 'Keto diet'").set_index("GeneSymbol"))
    sets = seed_sets()
    hgnc = pd.read_csv(pathway_genes.HGNC, sep="\t", dtype=str,
                       usecols=["symbol", "name", "gene_group"]).set_index("symbol")

    rows = []
    for gene in sorted(sets["wp"] | sets["ctd"]):
        in_wp, in_ctd = gene in sets["wp"], gene in sets["ctd"]
        rows.append({
            "gene": gene,
            "set": "both" if in_wp and in_ctd else "wp only" if in_wp else "ctd only",
            "Reactome": gene in reactome,
            "WikiPathways": gene in wikipathways,
            "CTD": gene in ctd.index,
            "ctd_chemicals": ctd["ChemicalNames"].get(gene, ""),
            "ctd_references": ctd["NumReferences"].get(gene, np.nan),
            "hgnc_name": hgnc["name"].get(gene, ""),
            "hgnc_gene_group": hgnc["gene_group"].fillna("").get(gene, ""),
        })
    table = pd.DataFrame(rows)
    table["set"] = pd.Categorical(table["set"], ["both", "wp only", "ctd only"])
    return table.sort_values(["set", "gene"]).reset_index(drop=True)


HOST_GENE_GROUPS = {"MicroRNA protein coding host genes",
                    "Small nucleolar RNA protein coding host genes"}


def _gene_groups(value, n=2):
    """The first ``n`` HGNC gene groups, without the RNA host gene groups."""
    groups = [g for g in value.split("|") if g and g not in HOST_GENE_GROUPS]
    return "; ".join(groups[:n])


def seed_figure(table, out_png=None):
    """Dot matrix of the source of every keto seed gene, with its HGNC description.

    The description shows at most two HGNC gene groups; the table holds all of them.
    """
    sources = ["Reactome", "WikiPathways", "CTD"]
    headers = {"both": "In both sets", "wp only": f"Only {SHORT['wp']}",
               "ctd only": f"Only {SHORT['ctd']}"}
    xs = [0, 1.2, 2.4]
    text_x = 3.3

    # One row per gene, with one header row above each group.
    y, rows_y, header_y = 0, [], {}
    for name, rows in table.groupby("set", observed=True):
        header_y[name] = y
        y += 1
        rows_y += list(y + np.arange(len(rows)))
        y += len(rows) + 0.6
    rows_y = np.array(rows_y)

    fig, ax = plt.subplots(figsize=(13, 0.25 * y + 1.6), facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    for name, hy in header_y.items():
        ax.text(-1.6, hy, headers[name], fontsize=9, weight="bold", color=INK, va="center")

    for x, source in zip(xs, sources):
        hit = table[source].to_numpy()
        ax.scatter([x] * hit.sum(), rows_y[hit], s=46, color=SOURCE_COLORS[source], zorder=3)
        ax.scatter([x] * (~hit).sum(), rows_y[~hit], s=46, color=GRID, zorder=2)

    for gy, (_, row) in zip(rows_y, table.iterrows()):
        ax.text(-0.45, gy, row["gene"], fontsize=8, color=INK, va="center", ha="right")
        label = row["hgnc_name"]
        groups = _gene_groups(row["hgnc_gene_group"])
        if groups:
            label += f"  [{groups}]"
        ax.text(text_x, gy, label, fontsize=7.5, color=MUTED, va="center")

    for x, label in zip(xs, ["Reactome\nR-HSA-74182", "WikiPathways\nWP5639", "CTD\nketone bodies"]):
        ax.text(x, -1.6, label, fontsize=8.5, color=INK, ha="center", va="bottom")
    ax.text(text_x, -1.6, "HGNC approved name  [HGNC gene group]", fontsize=8.5,
            weight="bold", color=INK, va="bottom")

    ax.set_xlim(-1.7, 14)
    ax.set_ylim(y, -3.2)
    ax.axis("off")
    ax.set_title("Keto diet seed genes of the two sets", loc="left", fontsize=11, color=INK)
    fig.tight_layout()
    _save(fig, out_png)
    return fig


def _seed_hash(symbols, network):
    """The NPS cache name of a symbol set on one network, as ``geneset_coloc`` keys it."""
    import geneset_coloc
    geneset_coloc.set_network(network)
    _, _, symbol_of, _ = geneset_coloc.network()
    entrez_of = {s: g for g, s in symbol_of.items()}
    seeds = [entrez_of[s] for s in symbols if s in entrez_of]
    return hashlib.sha1(",".join(map(str, sorted(seeds))).encode()).hexdigest()[:8]


def nps_profiles(network):
    """The keto NPS vector of both sets on one network, indexed by symbol."""
    import geneset_coloc
    sets = seed_sets()
    profiles = {}
    for key, symbols in sets.items():
        digest = _seed_hash(sorted(symbols), network)
        nps = pd.read_csv(NPS_DIR / network / f"keto_{digest}.tsv", sep="\t",
                          index_col=0).iloc[:, 0]
        _, _, symbol_of, _ = geneset_coloc.network()
        nps.index = [symbol_of.get(int(g), str(g)) for g in nps.index]
        profiles[key] = nps
    return profiles


def coloc_genes(disease):
    """The colocalized genes of disease x keto in both runs."""
    return {key: set(_read(RESULTS[key] / "tables" / f"genes_{disease}_keto.tsv")
                     ["symbol"].dropna()) for key in RESULTS}


def _venn(ax, sets, title):
    a, b = sets["wp"], sets["ctd"]
    diagram = venn2([a, b], set_labels=("", ""), ax=ax,
                    set_colors=(COLORS["wp"], COLORS["ctd"]), alpha=0.55)
    for label in diagram.subset_labels:
        if label:
            label.set_fontsize(10)
    # The same limits on every panel, so all axes and titles align.
    ax.set_xlim(-0.8, 0.8)
    ax.set_ylim(-0.65, 0.65)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9.5, color=INK)


def seeds_profiles_figure(out_png=None):
    """Overlap of the keto seeds, the keto NPS > 1.5 genes and the disease x keto
    colocalized genes, one row per tissue network.

    The seeds are the keto seed genes on the tissue network.
    """
    seeds = seed_sets()
    fig, axes = plt.subplots(len(NETWORK_OF), 3, figsize=(12, 4.2 * len(NETWORK_OF)),
                             facecolor=SURFACE)
    for row, (letter, (disease, network)) in zip(axes, zip("AB", NETWORK_OF.items())):
        profiles = nps_profiles(network)
        on_net = set(profiles["wp"].index)
        high = {k: set(v.index[v > NPS_THRESHOLD]) for k, v in profiles.items()}
        _venn(row[0], {k: v & on_net for k, v in seeds.items()}, "Seed genes on the network")
        _venn(row[1], high, f"Propagated profile, NPS > {NPS_THRESHOLD}")
        _venn(row[2], coloc_genes(disease), f"Colocalized genes, {LABEL_OF[disease]} x keto")
        row[0].text(-0.08, 1.12, f"{letter}  {network} ({TISSUE_OF[disease]})",
                    transform=row[0].transAxes, fontsize=11, weight="bold", color=INK)
    handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[k], alpha=0.55) for k in RESULTS]
    fig.legend(handles, [SHORT[k] for k in RESULTS], loc="lower center", ncol=1,
               frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.06, 1, 1), h_pad=3)
    _save(fig, out_png)
    return fig


def _top_terms(terms, source, n):
    names = terms[terms["source"] == source].sort_values("p_value")["name"].head(n)
    return "; ".join(names) if len(names) else "none"


def comparison_table(disease, n_terms=5):
    """One column per keto set: the statistics of the disease x keto pair."""
    columns = {}
    for key in RESULTS:
        stats = _read(RESULTS[key] / "tables" / "pair_stats.tsv")
        stats = stats[stats["disease_key"] == disease].sort_values("z_mean_z", ascending=False)
        rank = list(stats["micronutrient_key"]).index("keto") + 1
        row = stats[stats["micronutrient_key"] == "keto"].iloc[0]
        q = row["q_mean_z"]
        edges = _read(RESULTS[key] / "tables" / "coloc_edges.tsv")
        keto_edges = edges[(edges["disease"] == LABEL_OF[disease])
                           & (edges["micronutrient"] == "keto diet")]
        terms = _read(RESULTS[key] / "tables" / f"coloc_annotation_{disease}.tsv")
        terms = terms[terms["micronutrient"] == "keto diet"]
        columns[SHORT[key]] = {
            "z (mean z), q": f"{row['z_mean_z']:.1f}, " + ("< 0.001" if q < 0.001 else f"{q:.3f}"),
            "Rank among all sets": f"{rank} of {len(stats)}",
            "Keto seeds on network": int(row["n_micronutrient_seeds"]),
            f"{LABEL_OF[disease]} seeds in module": int(keto_edges["role"]
                                                       .isin(["disease seed", "both seeds"]).sum()),
            "Enriched terms (GO:BP, GO:CC, REAC)": len(terms),
            f"Top {n_terms} enriched GO:BP terms": _top_terms(terms, "GO:BP", n_terms),
            f"Top {n_terms} enriched Reactome pathways": _top_terms(terms, "REAC", n_terms),
        }
    return pd.DataFrame(columns)


def _save(fig, out_png):
    if out_png:
        out_png = Path(out_png)
        out_png.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_png, dpi=200, bbox_inches="tight", facecolor=SURFACE)
        fig.savefig(out_png.with_suffix(".pdf"), bbox_inches="tight", facecolor=SURFACE)
