# DS-micronutrients

## Dravet syndrome knowledge graph and micronutrients repository

This repository is a hub for code, tutorials, updates and other resources of
the ERDERA knowledge graph project on Dravet syndrome and micronutrients.

![Project overview](docs/project_overview.png)

### About this project

The European Research Alliance on Rare Diseases [ERDERA](https://erdera.org/)
connects more than 170 partners in 37 countries. Its Data Service Hub is a
platform to share rare disease data, information and knowledge. The knowledge
graph group (WP 16, Task 16.4) combines existing databases into knowledge graphs
for rare disease understanding, treatment and diagnosis.

## Notebooks

The keto diet set is made in two ways, so there are two separate analyses.

Analysis 1, keto diet set from Reactome R-HSA-74182 and WikiPathways WP5639
(ketogenic diet in epileptogenesis), results in `results/interventions_keto_wp/`:

1. `interventions_keto_wp_1_ctd.ipynb` queries the CTD batch query service for
   ten micronutrients and writes `ctd/ctd_micronutrient_sets.xlsx`.
2. `interventions_keto_wp_2_netcoloc.ipynb` builds the seed sets, runs
   network colocalization of Dravet and CAKUT against each set on PCNet 2.2
   cut to the expressed genes of each disease tissue (brain for Dravet,
   kidney for CAKUT; HPA nTPM > 1), and writes `coloc/`.

Analysis 2, keto diet set from Reactome R-HSA-74182 and the CTD ketone body
genes, results in `results/interventions_keto_ctd/`:

1. `interventions_keto_ctd_1_ctd.ipynb` makes the CTD ketone body set, adds
   the ten micronutrient sets of analysis 1, and writes
   `ctd/ctd_intervention_sets.xlsx` and the CTD figures.
2. `interventions_keto_ctd_2_netcoloc.ipynb` runs the colocalization of
   analysis 1 with this keto diet set and writes `coloc/`.

`keto_comparison.ipynb` compares the two keto diet sets and their results, and
writes `results/keto_comparison/`. Run it after both analyses.

## Environment

Make the environment with [uv](https://docs.astral.sh/uv/):

```bash
uv venv --python 3.12
source .venv/bin/activate
uv pip install -r requirements.txt
python -m ipykernel install --user --name ds-micronutrients
```

orsum is not on PyPI. Install it from bioconda and put `orsum.py` on the
`PATH`:

```bash
conda install -c bioconda orsum=1.8.0
```

## Input data

`input/` holds the curated gene set and pathway selections. 
The public data sets are too large for the repository. Download them into `work/` before the
notebooks run:

```bash
python scripts/download_inputs.py
```


### 👉 How to get involved

To give feedback, request a new knowledge graph, give a new input database, or
help in a different way, contact us.

### 💬 Contact

Maastricht University maintains this project.

### License

The code is released under the [MIT License](LICENSE). The input data (CTD,
HPA, PCNet 2.2, HGNC, WikiPathways, KEGG, g:Profiler) keep the terms of their
own sources.
