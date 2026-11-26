"""Download the public input data into ``work/``.

    python scripts/download_inputs.py [--force]

A file that is already present is skipped. Use ``--force`` to download it again.
"""

import argparse
import io
import zipfile
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "work"

PCNET22_NDEX = ("https://www.ndexbio.org/v2/network/"
                "8b4b54fa-e87d-11ee-9621-005056ae23aa/aspect/{}?size=-1")
HGNC_RELEASE = "2026-10-06"
HGNC_URL = ("https://storage.googleapis.com/public-download-files/hgnc/archive/"
            f"archive/monthly/tsv/hgnc_complete_set_{HGNC_RELEASE}.txt")
HPA_VERSION = 25
HPA_URL = f"https://v{HPA_VERSION}.proteinatlas.org/download/tsv/{{}}.zip"
WIKIPATHWAYS_RELEASE = "20261010"
WIKIPATHWAYS_URL = (f"https://data.wikipathways.org/{WIKIPATHWAYS_RELEASE}/gmt/"
                    f"wikipathways-{WIKIPATHWAYS_RELEASE}-gmt-Homo_sapiens.gmt")
GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/static/gprofiler_hsapiens.name.zip"
GPROFILER_FILES = ["hsapiens.GO:BP.name.gmt", "hsapiens.GO:CC.name.gmt",
                   "hsapiens.REAC.name.gmt"]


def fetch(url, path):
    """Stream ``url`` to ``path`` through a temporary file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    with requests.get(url, stream=True, timeout=600) as response:
        response.raise_for_status()
        with open(tmp, "wb") as out:
            for chunk in response.iter_content(chunk_size=1 << 20):
                out.write(chunk)
    tmp.replace(path)
    print(f"{path.relative_to(ROOT)}  {path.stat().st_size / 1e6:.1f} MB")


def fetch_from_zip(url, members, out_dir):
    """Extract ``members`` of the zip archive at ``url`` into ``out_dir``."""
    response = requests.get(url, timeout=600)
    response.raise_for_status()
    out_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(response.content)) as archive:
        for member in members:
            path = out_dir / member
            path.write_bytes(archive.read(member))
            print(f"{path.relative_to(ROOT)}  {path.stat().st_size / 1e6:.1f} MB")


def downloads():
    """``(target paths, download function)`` of every input data set."""
    pcnet = WORK / "pcnet2.2"
    hpa = WORK / "hpa"
    gmt = WORK / "gprofiler_gmt"
    items = [([pcnet / f"pcnet22_{aspect}.json"],
              lambda a=aspect: fetch(PCNET22_NDEX.format(a), pcnet / f"pcnet22_{a}.json"))
             for aspect in ("nodes", "edges")]
    items.append(([WORK / "hgnc" / "hgnc_complete_set.txt"],
                  lambda: fetch(HGNC_URL, WORK / "hgnc" / "hgnc_complete_set.txt")))
    items += [([hpa / f"{name}.tsv"],
               lambda n=name: fetch_from_zip(HPA_URL.format(f"{n}.tsv"), [f"{n}.tsv"], hpa))
              for name in ("rna_brain_region_hpa", "rna_tissue_consensus")]
    wp = WORK / "wikipathways" / "wikipathways_Homo_sapiens.gmt"
    items.append(([wp], lambda: fetch(WIKIPATHWAYS_URL, wp)))
    items.append(([gmt / f for f in GPROFILER_FILES],
                  lambda: fetch_from_zip(GPROFILER_URL, GPROFILER_FILES, gmt)))
    return items


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--force", action="store_true",
                        help="download the files that are already present")
    force = parser.parse_args().force
    for targets, download in downloads():
        if not force and all(p.exists() for p in targets):
            print(f"present: {', '.join(str(p.relative_to(ROOT)) for p in targets)}")
            continue
        download()


if __name__ == "__main__":
    main()
