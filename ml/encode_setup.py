#!/usr/bin/env python3
"""Find and download an ENCODE chromatin accessibility track.

CHANGE-seq and GUIDE-seq were run in human primary T cells, so the
accessibility track has to come from a matching cell type -- accessibility
differs enough between cell types that the wrong track is worse than none.
Rather than hard-coding an accession that may be the wrong assembly or output
type, this queries the ENCODE API and prints the candidates with the metadata
that decides the choice.

    python3 ml/encode_setup.py --search            # list candidate tracks
    python3 ml/encode_setup.py --download ENCFFxxx # fetch one

The downloaded file and its metadata land in ml/encode/.
"""
from __future__ import annotations

import argparse
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ENCODE = "https://www.encodeproject.org"
OUT_DIR = Path(__file__).resolve().parent / "encode"

# Primary T cells, to match the CHANGE-seq / GUIDE-seq experiments.  Those
# studies used activated cells, so the activated term names are listed too:
# ENCODE sometimes records activation as its own biosample type and sometimes
# as a treatment on the resting one.
BIOSAMPLES = [
    "activated naive CD4-positive, alpha-beta T cell",
    "activated CD4-positive, alpha-beta T cell",
    "activated CD8-positive, alpha-beta T cell",
    "activated T-cell",
    "naive thymus-derived CD4-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta T cell",
    "CD8-positive, alpha-beta T cell",
    "T-cell",
]
ASSAYS = ["DNase-seq", "ATAC-seq"]


def api(path: str, params: dict) -> dict:
    query = "&".join(
        f"{key}={urllib.parse.quote(str(value))}"
        for key, values in params.items()
        for value in (values if isinstance(values, list) else [values])
    )
    url = f"{ENCODE}{path}?{query}"
    request = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.load(response)


def experiment_files(accession: str) -> list[dict]:
    """The GRCh38 signal bigWigs belonging to one experiment."""
    try:
        result = api("/search/", {
            "type": "File",
            "dataset": f"/experiments/{accession}/",
            "file_format": "bigWig",
            "output_type": "fold change over control",
            "assembly": "GRCh38",
            "status": "released",
            "limit": 5,
            "frame": "object",
        })
    except Exception:  # noqa: BLE001 - an experiment without a matching file
        return []
    return [{"accession": item.get("accession"),
             "size_mb": round((item.get("file_size") or 0) / 1e6, 1)}
            for item in result.get("@graph", [])]


def search() -> None:
    """List T-cell accessibility experiments with their activation state.

    CHANGE-seq and GUIDE-seq used activated primary T cells.  Activation
    rewrites the chromatin landscape, so a naive-cell track is only an
    approximation.  ENCODE's biosample_summary spells the state out in words,
    which is what the column below shows.
    """
    print("ENCODE sorgulaniyor (T hucresi, kromatin erisilebilirligi, GRCh38)")
    print("biosample ozeti aktivasyon durumunu gosterir\n")

    experiments: dict[str, dict] = {}
    for assay in ASSAYS:
        for biosample in BIOSAMPLES:
            try:
                result = api("/search/", {
                    "type": "Experiment",
                    "assay_title": assay,
                    "biosample_ontology.term_name": biosample,
                    "status": "released",
                    "limit": 25,
                    "frame": "object",
                })
            except Exception:  # noqa: BLE001 - empty result sets return 404
                continue
            for item in result.get("@graph", []):
                accession = item.get("accession")
                if accession and accession not in experiments:
                    experiments[accession] = {
                        "assay": assay,
                        "summary": item.get("biosample_summary") or "",
                    }

    if not experiments:
        print("Aday bulunamadi. Tarayicidan elle secebilirsin:")
        print(f"  {ENCODE}/search/?type=Experiment&assay_title=ATAC-seq"
              "&searchTerm=activated+T+cell&assembly=GRCh38")
        return

    activated, naive = [], []
    for accession, meta in sorted(experiments.items()):
        summary = meta["summary"].lower()
        bucket = activated if ("activat" in summary or "stimulat" in summary
                               or "anti-cd3" in summary or "phytohem" in summary) else naive
        bucket.append((accession, meta))

    for title, rows in (("AKTIVE / UYARILMIS", activated), ("DIGER (naive vb.)", naive)):
        if not rows:
            continue
        print(f"--- {title} ---")
        for accession, meta in rows:
            files = experiment_files(accession)
            if not files:
                continue
            best = max(files, key=lambda f: f["size_mb"])
            print(f"  {best['accession']}  {meta['assay']:<9} {best['size_mb']:>7} MB"
                  f"  {meta['summary'][:58]}")
        print()

    print("Indir:  python3 ml/encode_setup.py --download <ENCFF...>")


def download(accession: str) -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    meta = api(f"/files/{accession}/", {"frame": "object"})

    summary = {
        "accession": accession,
        "assembly": meta.get("assembly"),
        "output_type": meta.get("output_type"),
        "file_format": meta.get("file_format"),
        "assay": meta.get("assay_term_name"),
        "biosample": meta.get("biosample_ontology"),
        "dataset": meta.get("dataset"),
        "size_mb": round((meta.get("file_size") or 0) / 1e6, 1),
        "url": ENCODE + meta["href"],
    }
    print(json.dumps({k: v for k, v in summary.items() if k != "biosample"}, indent=2))

    if summary["assembly"] != "GRCh38":
        print(f"\nDURDURULDU: assembly {summary['assembly']}, GRCh38 degil.")
        print("Veri setindeki koordinatlar GRCh38; baska bir dosya sec.")
        return 1
    if summary["file_format"] != "bigWig":
        print(f"\nDURDURULDU: format {summary['file_format']}, bigWig degil.")
        return 1

    target = OUT_DIR / f"{accession}.bigWig"
    if target.exists():
        print(f"\nzaten var: {target}")
    else:
        print(f"\nindiriliyor ({summary['size_mb']} MB) -> {target}")
        urllib.request.urlretrieve(summary["url"], target)
        print("tamam")

    (OUT_DIR / f"{accession}.json").write_text(json.dumps(summary, indent=2, default=str))
    print(f"metadata: {OUT_DIR / f'{accession}.json'}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--search", action="store_true")
    parser.add_argument("--download", metavar="ACCESSION")
    args = parser.parse_args()

    if args.download:
        return download(args.download)
    if args.search:
        search()
        return 0
    parser.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
