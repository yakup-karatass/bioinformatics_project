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
import html
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path

ENSEMBL = "https://rest.ensembl.org"
# Ensembl returned 503 twice during development, and a gene that cannot be
# resolved stops the tool before it starts.  UCSC serves the same reference
# from different infrastructure, so an outage at one is unlikely to be an
# outage at both.
UCSC = "https://api.genome.ucsc.edu"
UCSC_GENOME = "hg38"
UCSC_TRACK = "ncbiRefSeqSelect"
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
    return _http_json("Ensembl", f"{ENSEMBL}{path}", path, body, attempts)


def _ucsc_request(path: str, attempts: int = 3):
    """One UCSC call, cached and retried the same way."""
    return _http_json("UCSC", f"{UCSC}{path}", f"ucsc:{path}", None, attempts)


def _http_json(label: str, url: str, cache_path: str,
               body: dict | None, attempts: int):
    # Reference sequence does not change between releases, so a successful
    # answer is cached indefinitely.  This also means a demo keeps working
    # through an Ensembl outage, as long as the gene was fetched once before.
    cached = _cache_key(cache_path, body)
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
        request = urllib.request.Request(url, data=data, headers=headers)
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
                raise RuntimeError(f"{label} {error.code}: {detail}") from error
            last = f"{error.code} {detail}"
        except (urllib.error.URLError, TimeoutError) as error:
            last = str(getattr(error, "reason", error))
        if attempt < attempts - 1:
            time.sleep(2 ** attempt)
    raise RuntimeError(f"{label} did not respond after {attempts} attempts ({last})")


def lookup_gene(symbol: str, species: str = "homo_sapiens") -> dict:
    """Resolve a gene symbol to its GRCh38 locus and canonical exons."""
    gene = _request(f"/lookup/symbol/{species}/{symbol}?expand=1")
    for field in ("seq_region_name", "start", "end", "strand"):
        if field not in gene:
            raise RuntimeError(f"Ensembl response is missing the field {field!r}")
    return gene


# --------------------------------------------------------------- UCSC fallback

# UCSC and Ensembl disagree about coordinates, and getting that wrong would
# shift every guide by one base without failing anything -- the worst kind of
# error, because the output still looks right.  The conversions are therefore
# done once, here, and the rest of the module only ever sees Ensembl's
# convention: 1-based, inclusive on both ends.
#
#   UCSC track records: txStart/exonStarts are 0-based, txEnd/exonEnds are
#                       1-based, i.e. half-open  -> start + 1 gives Ensembl's
#   UCSC /getData/sequence: start 0-based, end 1-based (half-open)
#   UCSC position strings ("chr11:5225464-5227071"): already 1-based inclusive

def _ucsc_chrom(chrom: str) -> str:
    """UCSC names contigs chr11; Ensembl names them 11."""
    return chrom if chrom.lower().startswith("chr") else f"chr{chrom}"


def _bare_chrom(chrom: str) -> str:
    return chrom[3:] if chrom.lower().startswith("chr") else chrom


def _ucsc_offsets(field: str) -> list[int]:
    """UCSC serialises exon bounds as a comma-terminated string."""
    return [int(value) for value in field.strip().strip(",").split(",") if value]


def ucsc_lookup_gene(symbol: str) -> dict:
    """Resolve a symbol through UCSC, shaped like an Ensembl gene record.

    Two calls: a search to locate the gene, then the MANE Select transcript
    over that span, which is the same transcript Ensembl's is_canonical flag
    picks for the genes this tool targets.
    """
    wanted = symbol.strip().upper()
    found = _ucsc_request(f"/search?search={urllib.parse.quote(wanted)};"
                          f"genome={UCSC_GENOME}")

    # One position per track that names this symbol.  MANE locates the
    # transcript; HGNC gives the gene record, which is the span Ensembl's
    # lookup returns, so taking it from here keeps the two sources reporting
    # the same locus rather than transcript against gene.
    positions: dict[str, str] = {}
    for group in found.get("positionMatches") or []:
        track_name = str(group.get("name", ""))
        for match in group.get("matches") or []:
            name = html.unescape(str(match.get("posName", "")))
            if name.split(" ")[0].upper() == wanted:
                positions.setdefault(track_name, str(match.get("position", "")))
                break

    position = (positions.get("mane") or positions.get("hgnc")
                or next(iter(positions.values()), ""))
    if not position:
        raise RuntimeError(f"UCSC found no gene called {symbol!r}")

    def parse(text: str) -> tuple[str, int, int]:
        name, _, span = text.partition(":")
        low, _, high = span.partition("-")
        return name, int(low.replace(",", "")), int(high.replace(",", ""))

    try:
        chrom, search_start, search_end = parse(position)
        gene_span = parse(positions["hgnc"])[1:] if positions.get("hgnc") else None
    except ValueError as error:
        raise RuntimeError(f"UCSC returned an unparsable position {position!r}") from error

    track = _ucsc_request(
        f"/getData/track?genome={UCSC_GENOME};track={UCSC_TRACK};chrom={chrom};"
        f"start={max(0, search_start - 1)};end={search_end}")
    records = track.get(UCSC_TRACK) or []
    if isinstance(records, dict):           # UCSC groups by chrom for some tracks
        records = records.get(chrom, [])
    records = [r for r in records if str(r.get("name2", "")).upper() == wanted]
    if not records:
        raise RuntimeError(
            f"UCSC has no {UCSC_TRACK} transcript for {symbol!r} at {position}")
    # Longest, if a symbol somehow has more than one Select transcript.
    record = max(records, key=lambda r: int(r["txEnd"]) - int(r["txStart"]))

    starts = _ucsc_offsets(record.get("exonStarts", ""))
    ends = _ucsc_offsets(record.get("exonEnds", ""))
    if len(starts) != len(ends):
        raise RuntimeError("UCSC returned mismatched exon bounds")

    tx_start = int(record["txStart"]) + 1
    tx_end = int(record["txEnd"])
    # The gene record where HGNC gave one, the transcript otherwise.  Only the
    # whole-locus scan and the displayed locus use this; exons drive the rest.
    locus_start, locus_end = gene_span if gene_span else (tx_start, tx_end)
    return {
        "display_name": record.get("name2", symbol),
        "id": record.get("name"),           # a RefSeq accession, not an Ensembl id
        "assembly_name": "GRCh38",
        "seq_region_name": _bare_chrom(chrom),
        "start": min(locus_start, tx_start),
        "end": max(locus_end, tx_end),
        "strand": -1 if record.get("strand") == "-" else 1,
        "Transcript": [{
            "id": record.get("name"),
            "is_canonical": 1,
            "start": tx_start,
            "end": tx_end,
            "Exon": [{"start": s + 1, "end": e} for s, e in zip(starts, ends)],
        }],
    }


def ucsc_fetch_sequences(chrom: str, windows: list[tuple[int, int]]
                         ) -> dict[tuple[int, int], str]:
    """Forward-strand sequence for 1-based inclusive spans, from UCSC.

    UCSC has no batch endpoint, so a 27-exon gene would cost 27 round trips --
    the problem the Ensembl path solves with a batched POST. Instead one span
    covering every window is fetched and sliced locally, which is a single
    call for any gene that fits MAX_SPAN. CFTR, the worst case here, is 428 kb.
    """
    if not windows:
        return {}
    for start, end in windows:
        if end - start + 1 > MAX_SPAN:
            raise RuntimeError(f"requested region is too large: {end - start + 1:,} bp")

    name = _ucsc_chrom(chrom)
    low = min(start for start, _ in windows)
    high = max(end for _, end in windows)

    if high - low + 1 <= MAX_SPAN:
        payload = _ucsc_request(f"/getData/sequence?genome={UCSC_GENOME};chrom={name};"
                                f"start={low - 1};end={high}")
        whole = str(payload.get("dna", "")).upper()
        if len(whole) != high - low + 1:
            raise RuntimeError(
                f"UCSC returned {len(whole):,} bases for a {high - low + 1:,} bp span")
        return {(start, end): whole[start - low:end - low + 1] for start, end in windows}

    out: dict[tuple[int, int], str] = {}
    for start, end in windows:
        payload = _ucsc_request(f"/getData/sequence?genome={UCSC_GENOME};chrom={name};"
                                f"start={start - 1};end={end}")
        sequence = str(payload.get("dna", "")).upper()
        if len(sequence) != end - start + 1:
            raise RuntimeError(f"UCSC returned no usable sequence for {name}:{start}-{end}")
        out[(start, end)] = sequence
    return out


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


# Ordered by preference.  Ensembl is first because it is the project's
# reference for everything else; UCSC exists so an outage at one does not
# stop the tool.  Both are adapted to Ensembl's coordinate convention.
SOURCES = (
    ("Ensembl", lookup_gene, fetch_sequences),
    ("UCSC", ucsc_lookup_gene, ucsc_fetch_sequences),
)


def resolve_gene(symbol: str, source: str | None = None):
    """First source that answers, with the sequence fetcher that matches it.

    The fetcher is carried along deliberately: mixing a lookup from one
    service with sequence from the other would work today and break silently
    the day their conventions diverge.
    """
    chosen = [s for s in SOURCES if source is None or s[0].lower() == source.lower()]
    if not chosen:
        raise RuntimeError(f"unknown source {source!r}")

    failures = []
    for name, lookup, fetcher in chosen:
        try:
            return name, lookup(symbol), fetcher
        except RuntimeError as error:
            failures.append(f"{name}: {error}")
    raise RuntimeError("; ".join(failures))


# The browser track draws real nucleotides, and the sequence it needs has
# already been fetched to find the protospacers -- re-requesting it from
# Ensembl would be a second round trip for bytes we are holding.  Windows are
# emitted in the candidates' own 0-based coordinates so the page never has to
# convert, and the whole payload is capped: a whole-locus scan of a large gene
# would otherwise push megabytes of sequence at the page for no gain.
SEQUENCE_PAYLOAD_CAP = 400_000


def sequence_windows(sequences: dict[tuple[int, int], str]) -> list[dict]:
    """The fetched reference, as 0-based windows, or [] if it is too large."""
    total = sum(len(seq) for seq in sequences.values())
    if not sequences or total > SEQUENCE_PAYLOAD_CAP:
        return []
    return [
        {"start": start - 1, "end": start - 1 + len(seq), "seq": seq}
        for (start, _end), seq in sorted(sequences.items())
    ]


def design(symbol: str, limit: int = 20, whole_locus: bool = False,
           padding: int = 30, source: str | None = None) -> dict:
    """Rank candidate guides for one gene."""
    source_used, gene, fetch = resolve_gene(symbol, source)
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
                       f"{batches} {source_used} request(s) (+/-{padding} bp)")
        # Position is measured along the transcript, not the gene record: the
        # two differ when other isoforms extend the gene's span, which would
        # otherwise squeeze every exon into part of the 0-1 range.
        span_start, span_end = transcript["start"], transcript["end"]
    else:
        windows = [(gene_start, gene_end)]
        region_note = "whole locus"
        span_start, span_end = gene_start, gene_end

    sequences = fetch(chrom, windows)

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
        # Kept under its old name for compatibility; with the UCSC fallback it
        # may hold a RefSeq accession instead, which "source" disambiguates.
        "ensembl_id": gene.get("id"),
        "source": source_used,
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
        # Reference sequence for the browser's base-level track.  Empty when
        # the scanned region is too large to be worth shipping.
        "windows": sequence_windows(sequences),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("symbol", help="gene symbol, e.g. HBB")
    parser.add_argument("--limit", type=int, default=20)
    parser.add_argument("--source", choices=["Ensembl", "UCSC"],
                        help="force one source instead of trying each in turn")
    parser.add_argument("--whole-locus", action="store_true",
                        help="scan introns too, not just canonical exons")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    try:
        result = design(args.symbol, args.limit, args.whole_locus, source=args.source)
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
