#!/usr/bin/env python3
"""Turn a gene symbol into ranked candidate SpCas9 guides.

The off-target engine answers "where else could this guide cut?".  It does not
answer the question a user actually starts with, which is "I want to edit HBB
-- which guides should I consider?".  This module fills that gap: it resolves
a gene to its coordinates, pulls the sequence, finds every NGG site, and ranks
the 20-nt spacers by published sequence rules.

Coordinates and orientation follow the same convention as the C++ engine, so a
candidate produced here can be handed straight to /api/v1/grna/search:

* 0-based, half-open spacer coordinates on the forward strand
* `spacer` and `pam` always written 5'->3' in guide orientation
* '+' strand: PAM is the three bases immediately 3' of the spacer
* '-' strand: the forward reference shows CCN immediately 5' of the window

Sequence comes from the Ensembl REST API, so no local genome is needed.

    python3 api/app/guide_design.py HBB
    python3 api/app/guide_design.py CFTR --limit 10 --whole-locus
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path

ENSEMBL = "https://rest.ensembl.org"
SPACER_LENGTH = 20
PAM_LENGTH = 3
# Ensembl refuses very large sequence requests; genes above this are fetched
# exon by exon instead of as one span.
MAX_SPAN = 1_000_000

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


@dataclass
class Candidate:
    spacer: str
    pam: str
    chrom: str
    start: int           # 0-based, forward strand, start of the 20-nt spacer
    end: int             # exclusive
    strand: str          # '+' or '-'
    cut_site: int        # 0-based forward-strand position of the blunt cut
    gc_content: float
    warnings: list[str]
    rule_score: float    # heuristic, 0-1; see score_spacer
    # How far along the gene the cut falls, measured in the direction of
    # transcription: 0.0 at the start codon end, 1.0 at the far end.  For a
    # minus-strand gene this is the reverse of genomic order, which is why it
    # is computed from the gene's strand rather than from the coordinate.
    gene_fraction: float = 0.0


CACHE_DIR = Path(os.environ.get("ENSEMBL_CACHE_DIR", "/tmp/ensembl-cache"))


def _short_reason(error) -> str:
    """A readable one-liner from an Ensembl error body.

    When their service is down they answer with a full HTML error page, and
    dumping that markup into the interface buries the actual problem.
    """
    try:
        body = error.read().decode(errors="replace")
    except Exception:  # noqa: BLE001 - the body is best-effort context
        return ""
    stripped = body.strip()
    if stripped[:1] == "{":
        try:
            return str(json.loads(stripped).get("error", ""))[:160]
        except ValueError:
            pass
    if "<html" in stripped[:200].lower() or stripped.startswith("<!doctype"):
        heading = re.search(r"<h1[^>]*>(.*?)</h1>", stripped, re.I | re.S)
        return (heading.group(1).strip() if heading
                else "service temporarily unavailable")
    return " ".join(stripped.split())[:160]


def _cache_key(path: str, body: dict | None) -> Path:
    raw = path + ("\n" + json.dumps(body, sort_keys=True) if body else "")
    return CACHE_DIR / (hashlib.sha256(raw.encode()).hexdigest()[:32] + ".json")


def _request(path: str, body: dict | None = None, attempts: int = 3):
    """One Ensembl call, retried on the transient failures their API throws.

    503s and read timeouts are common enough during busy periods that a single
    attempt makes the tool look broken when it is not.  A 400 means the symbol
    is wrong, so it is not retried.
    """
    # Reference sequence does not change between releases, so a successful
    # answer is cached indefinitely.  This also means a demo keeps working
    # through an Ensembl outage, as long as the gene was fetched once before.
    cached = _cache_key(path, body)
    if cached.is_file():
        try:
            return json.loads(cached.read_text())
        except (OSError, ValueError):
            pass  # unreadable cache entry: fall through and refetch

    data = json.dumps(body).encode() if body is not None else None
    headers = {"Accept": "application/json"}
    if data is not None:
        headers["Content-Type"] = "application/json"

    last = ""
    for attempt in range(attempts):
        request = urllib.request.Request(f"{ENSEMBL}{path}", data=data, headers=headers)
        try:
            with urllib.request.urlopen(request, timeout=60) as response:
                payload = json.loads(response.read().decode())
            try:
                CACHE_DIR.mkdir(parents=True, exist_ok=True)
                cached.write_text(json.dumps(payload))
            except OSError:
                pass  # a read-only cache directory is not worth failing over
            return payload
        except urllib.error.HTTPError as error:
            detail = _short_reason(error)
            if error.code < 500:
                raise RuntimeError(f"Ensembl {error.code}: {detail}") from error
            last = f"{error.code} {detail}"
        except (urllib.error.URLError, TimeoutError) as error:
            last = str(getattr(error, "reason", error))
        if attempt < attempts - 1:
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Ensembl did not respond after {attempts} attempts ({last})")


def lookup_gene(symbol: str, species: str = "homo_sapiens") -> dict:
    """Resolve a gene symbol to its GRCh38 locus and canonical exons."""
    gene = _request(f"/lookup/symbol/{species}/{symbol}?expand=1")
    for field in ("seq_region_name", "start", "end", "strand"):
        if field not in gene:
            raise RuntimeError(f"Ensembl response is missing the field {field!r}")
    return gene


def canonical_transcript(gene: dict) -> dict | None:
    transcripts = gene.get("Transcript") or []
    if not transcripts:
        return None
    chosen = next((t for t in transcripts if t.get("is_canonical")), None)
    if chosen is None:
        chosen = max(transcripts, key=lambda t: (t.get("end", 0) - t.get("start", 0)))
    return chosen


def merge_windows(windows: list[tuple[int, int]], gap: int = 200
                  ) -> list[tuple[int, int]]:
    """Collapse overlapping or near-adjacent spans into single requests.

    A gene like CFTR has 27 exons; fetching each separately is 27 round trips
    against an API that is often slow.  Exons closer together than `gap` are
    merged, which costs a little extra sequence and saves most of the calls.
    """
    merged: list[tuple[int, int]] = []
    for start, end in sorted(windows):
        if merged and start - merged[-1][1] <= gap:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def fetch_sequences(chrom: str, windows: list[tuple[int, int]]) -> dict[tuple[int, int], str]:
    """Forward-strand sequence for several 1-based inclusive spans.

    Ensembl accepts up to 50 regions per POST, so a multi-exon gene costs one
    or two calls instead of one per exon.
    """
    for start, end in windows:
        if end - start + 1 > MAX_SPAN:
            raise RuntimeError(f"requested region is too large: {end - start + 1:,} bp")

    out: dict[tuple[int, int], str] = {}
    for batch_start in range(0, len(windows), 50):
        batch = windows[batch_start:batch_start + 50]
        regions = [f"{chrom}:{start}..{end}:1" for start, end in batch]
        payload = _request("/sequence/region/human", body={"regions": regions})
        if len(payload) != len(batch):
            raise RuntimeError(
                f"Ensembl returned {len(payload)} sequences for {len(batch)} regions")
        # The API preserves request order, which is how each sequence is
        # matched back to its window.
        for (start, end), record in zip(batch, payload):
            sequence = record.get("seq")
            if not sequence:
                raise RuntimeError(f"Ensembl returned no sequence for {chrom}:{start}..{end}")
            out[(start, end)] = sequence.upper()
    return out


def score_spacer(spacer: str) -> tuple[float, list[str], float]:
    """A transparent rule-based filter, not a trained efficiency model.

    Each rule comes from published SpCas9 design guidance, and each is
    reported separately so the interface can show *why* a guide is flagged.
    A trained model (CRISPRon, DeepSpCas9) would replace this; the scores here
    should not be compared against published efficiency predictions.
    """
    warnings: list[str] = []
    score = 1.0

    gc = (spacer.count("G") + spacer.count("C")) / len(spacer)

    # A run of four or more T's is a Pol III terminator: the guide may never
    # be transcribed.  This is the one rule that disqualifies rather than
    # penalises.
    if "TTTT" in spacer:
        warnings.append("poly-T (Pol III terminator)")
        score *= 0.2

    if gc < 0.30 or gc > 0.75:
        warnings.append(f"extreme GC ({gc:.0%})")
        score *= 0.6
    elif not 0.40 <= gc <= 0.65:
        warnings.append(f"GC outside optimum ({gc:.0%})")
        score *= 0.85

    # PAM-proximal base: G is favourable, C unfavourable (Doench et al. 2016).
    if spacer[-1] == "G":
        score *= 1.1
    elif spacer[-1] == "C":
        warnings.append("C at the 3' end")
        score *= 0.8

    for base in "ACGT":
        if base * 5 in spacer:
            warnings.append(f"homopolymer ({base * 5})")
            score *= 0.7
            break

    return min(score, 1.0), warnings, gc


def scan_window(sequence: str, chrom: str, window_start: int) -> list[Candidate]:
    """Find every NGG-adjacent 20-mer in one forward-strand window.

    `window_start` is the 1-based genomic coordinate of sequence[0].
    """
    offset = window_start - 1  # to 0-based
    found: list[Candidate] = []

    for position in range(len(sequence) - PAM_LENGTH + 1):
        # Plus strand: spacer sits immediately 5' of an NGG.
        if (position >= SPACER_LENGTH
                and sequence[position + 1] == "G"
                and sequence[position + 2] == "G"):
            spacer = sequence[position - SPACER_LENGTH:position]
            if set(spacer) <= set("ACGT"):
                start = offset + position - SPACER_LENGTH
                score, warnings, gc = score_spacer(spacer)
                found.append(Candidate(
                    spacer=spacer,
                    pam=sequence[position:position + PAM_LENGTH],
                    chrom=chrom, start=start, end=start + SPACER_LENGTH,
                    strand="+", cut_site=start + 17,
                    gc_content=round(gc, 3), warnings=warnings,
                    rule_score=round(score, 3)))

        # Minus strand: the forward reference shows CCN, and the protospacer
        # follows it.
        if (sequence[position] == "C" and sequence[position + 1] == "C"
                and position + PAM_LENGTH + SPACER_LENGTH <= len(sequence)):
            forward = sequence[position + PAM_LENGTH:
                               position + PAM_LENGTH + SPACER_LENGTH]
            if set(forward) <= set("ACGT"):
                spacer = revcomp(forward)
                start = offset + position + PAM_LENGTH
                score, warnings, gc = score_spacer(spacer)
                found.append(Candidate(
                    spacer=spacer,
                    pam=revcomp(sequence[position:position + PAM_LENGTH]),
                    chrom=chrom, start=start, end=start + SPACER_LENGTH,
                    strand="-", cut_site=start + 3,
                    gc_content=round(gc, 3), warnings=warnings,
                    rule_score=round(score, 3)))

    return found


def design(symbol: str, limit: int = 20, whole_locus: bool = False,
           padding: int = 30) -> dict:
    """Rank candidate guides for one gene."""
    gene = lookup_gene(symbol)
    chrom = str(gene["seq_region_name"])
    gene_start, gene_end = int(gene["start"]), int(gene["end"])

    transcript = None if whole_locus else canonical_transcript(gene)
    exons = [(e["start"], e["end"]) for e in (transcript or {}).get("Exon", [])]

    if exons:
        # A knockout wants coding sequence, so exons are scanned by default.
        # Padding lets a PAM just outside an exon boundary still be found.
        windows = merge_windows(
            [(max(1, s - padding), e + padding) for s, e in exons])
        batches = (len(windows) + 49) // 50
        region_note = (f"{len(exons)} exons, {len(windows)} windows, "
                       f"{batches} Ensembl request(s) (+/-{padding} bp)")
        # Position is measured along the transcript, not the gene record: the
        # two differ when other isoforms extend the gene's span, which would
        # otherwise squeeze every exon into part of the 0-1 range.
        span_start, span_end = transcript["start"], transcript["end"]
    else:
        windows = [(gene_start, gene_end)]
        region_note = "whole locus"
        span_start, span_end = gene_start, gene_end

    sequences = fetch_sequences(chrom, windows)

    candidates: list[Candidate] = []
    seen: set[tuple[str, int, str]] = set()
    for (start, end), sequence in sequences.items():
        for candidate in scan_window(sequence, chrom, start):
            key = (candidate.chrom, candidate.start, candidate.strand)
            if key not in seen:
                seen.add(key)
                candidates.append(candidate)

    # A knockout wants the protein broken early: a cut near the 3' end often
    # leaves a truncated but working product.  "Early" follows the gene's own
    # direction, so for a minus-strand gene it means a high coordinate.
    gene_on_plus = int(gene.get("strand", 1)) > 0
    span = max(span_end - span_start, 1)
    for candidate in candidates:
        offset = candidate.cut_site - (span_start - 1)
        fraction = offset / span if gene_on_plus else 1.0 - offset / span
        candidate.gene_fraction = round(min(max(fraction, 0.0), 1.0), 3)
        if candidate.gene_fraction > 0.75:
            candidate.warnings.append("late exon (near the 3' end)")
            candidate.rule_score = round(candidate.rule_score * 0.7, 3)

    candidates.sort(key=lambda c: (-c.rule_score, c.gene_fraction))
    return {
        "gene": gene.get("display_name", symbol),
        "ensembl_id": gene.get("id"),
        "assembly": gene.get("assembly_name", "GRCh38"),
        "chrom": chrom,
        "gene_start": gene_start,
        "gene_end": gene_end,
        "gene_strand": "+" if int(gene.get("strand", 1)) > 0 else "-",
        "scanned": region_note,
        "coordinate_system": "0-based, half-open",
        "scoring": {
            "model": "rule-based filter (not a trained efficiency model)",
            "rules": ["poly-T", "GC content", "PAM-proximal base", "homopolymer"],
        },
        "n_candidates": len(candidates),
        "candidates": [asdict(c) for c in candidates[:limit]],
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("symbol", help="gene symbol, e.g. HBB")
    parser.add_argument("--limit", type=int, default=20)
    parser.add_argument("--whole-locus", action="store_true",
                        help="scan introns too, not just canonical exons")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    try:
        result = design(args.symbol, args.limit, args.whole_locus)
    except RuntimeError as error:
        print(error, file=sys.stderr)
        return 1

    if args.json:
        print(json.dumps(result, indent=2))
        return 0

    print(f"{result['gene']}  {result['ensembl_id']}  "
          f"{result['chrom']}:{result['gene_start']}-{result['gene_end']} "
          f"({result['gene_strand']})  {result['assembly']}")
    print(f"scanned: {result['scanned']}   candidates: {result['n_candidates']:,}\n")
    print(f"{'spacer':<22} {'PAM':<5} {'strand':<7} {'cut':>12} {'GC':>5} "
          f"{'gene%':>5} {'score':>5}  flags")
    print("-" * 102)
    for candidate in result["candidates"]:
        print(f"{candidate['spacer']:<22} {candidate['pam']:<5} "
              f"{candidate['strand']:^7} {candidate['cut_site']:>12,} "
              f"{candidate['gc_content']:>5.2f} "
              f"{candidate['gene_fraction'] * 100:>4.0f}% "
              f"{candidate['rule_score']:>5.2f}  "
              f"{', '.join(candidate['warnings'])}")
    print("\nscores are a rule-based filter, not a trained efficiency model")
    return 0


if __name__ == "__main__":
    sys.exit(main())
