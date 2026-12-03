"use strict";

/* ---------------------------------------------------------------------------
   Genome browser.

   This replaces IGV.js.  IGV needs a remote hg38 reference -- a 2bit file,
   cytobands and RefSeq tracks from three different hosts -- and when any of
   them is slow its createBrowser() neither resolves nor rejects, so the panel
   sits empty forever with nothing in the console.  That is a bad thing to
   discover in front of an audience, and on the toy index its coordinates mean
   nothing anyway.

   So the browser draws only what this project actually knows: the gene span
   and the exon windows it scanned, every candidate guide at its real
   coordinate, the off-target sites of the scanned guide, and -- once you are
   zoomed in far enough -- the reference sequence itself, with the query
   aligned underneath it base by base.  No network, no reference download, and
   it works the same on the toy index as on chr22.

   The layout follows the conventions a reviewer already knows from IGV and
   UCSC: a coordinate ruler on top, stacked feature tracks below it, strand
   shown by shape, drag to pan, wheel to zoom.
   --------------------------------------------------------------------------- */

const gb = {
  chrom: null,
  start: 0,          // 0-based, inclusive -- the left edge of the view
  end: 1,            // 0-based, exclusive -- the right edge
  min: 0,            // the furthest out the view may zoom
  max: 1,
  windows: [],       // reference sequence, 0-based {start, end, seq}
  candidates: [],
  hits: [],
  selected: null,    // the candidate whose scan is on screen
  gene: null,
  width: 1000,
  dragging: null,
};

// Below this many bases per pixel the sequence track can draw letters.
const SEQUENCE_BP_PER_PX = 0.34;
// Never zoom in past a view this narrow, or out past the whole padded locus.
const MIN_SPAN = 40;
// Width reserved on the left for track names.
const GUTTER = 118;

const gbEl = (id) => document.getElementById(id);
const gbEsc = (s) => String(s).replace(/[&<>"]/g, (c) =>
  ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const clamp = (v, lo, hi) => Math.min(Math.max(v, lo), hi);
const plotWidth = () => Math.max(gb.width - GUTTER, 120);
/* A feature wider than the view must stop at the gutter, not run underneath
   the track names. */
const clampX = (v) => Math.min(Math.max(v, GUTTER), gb.width);
const bpPerPx = () => (gb.end - gb.start) / plotWidth();

/* ------------------------------------------------------------------ set-up */

/* Called when a gene resolves: the browser takes the whole scanned locus as
   its outer limit and opens on it. */
function browserOpenGene(data) {
  gb.geneData = data;
  gb.chrom = data.chrom;
  gb.gene = data;
  gb.windows = (data.windows || []).slice().sort((a, b) => a.start - b.start);
  gb.candidates = data.candidates || [];
  gb.hits = [];
  gb.selected = null;

  // 0-based half-open, to match every coordinate the candidates carry.
  const geneStart = data.gene_start - 1;
  const geneEnd = data.gene_end;
  const pad = Math.max(200, Math.round((geneEnd - geneStart) * 0.04));
  gb.min = Math.max(0, geneStart - pad);
  gb.max = geneEnd + pad;
  gb.start = gb.min;
  gb.end = gb.max;

  gbEl("browserBox").classList.remove("hidden");
  browserDraw();
}

/* Called when a scan finishes: its off-target sites join the view.

   A spacer scanned directly never resolved a gene, so there is no locus to
   hang the view on.  The scan's own exact match is the next best anchor, and
   without one the first site reported will do: either way the browser has
   something to show, which is the whole point of scanning a spacer against an
   index whose contigs no gene lookup will ever name. */
function browserShowScan(candidate, hits) {
  gb.selected = candidate;
  const all = hits || [];
  if (!gb.gene) {
    const anchor = all.find((hit) => hit.mismatches === 0) || all[0];
    if (!anchor) return;
    gb.chrom = String(anchor.chrom);
    gb.candidates = [];
    gb.windows = [];
    const here = all.filter((hit) => String(hit.chrom) === gb.chrom);
    gb.min = Math.max(0, Math.min(...here.map((hit) => hit.start)) - 400);
    gb.max = Math.max(...here.map((hit) => hit.end)) + 400;
    gb.start = Math.max(gb.min, anchor.start - 60);
    gb.end = Math.min(gb.max, anchor.end + 60);
    gbEl("browserBox").classList.remove("hidden");
  }
  gb.hits = all.filter((hit) => String(hit.chrom) === String(gb.chrom));
  browserDraw();
}

function browserSelect(candidate) {
  gb.selected = candidate;
  browserDraw();
}

/* ------------------------------------------------------------- navigation */

function browserGoTo(start, end) {
  const span = Math.max(MIN_SPAN, end - start);
  const centre = (start + end) / 2;
  gb.start = Math.round(centre - span / 2);
  gb.end = Math.round(centre + span / 2);
  browserClampView();
  browserDraw();
}

function browserClampView() {
  let span = clamp(gb.end - gb.start, MIN_SPAN, gb.max - gb.min);
  if (gb.start < gb.min) { gb.start = gb.min; gb.end = gb.min + span; }
  if (gb.end > gb.max) { gb.end = gb.max; gb.start = gb.max - span; }
  gb.start = Math.max(gb.min, Math.round(gb.start));
  gb.end = Math.min(gb.max, Math.round(gb.end));
}

/* Zoom about a fixed point, so the base under the cursor stays under it. */
function browserZoom(factor, anchorFraction = 0.5) {
  const span = gb.end - gb.start;
  const anchor = gb.start + span * anchorFraction;
  const next = clamp(span * factor, MIN_SPAN, gb.max - gb.min);
  gb.start = anchor - next * anchorFraction;
  gb.end = gb.start + next;
  browserClampView();
  browserDraw();
}

/* "Whole gene" is also the way home from an off-target site, which may be on
   another contig or megabases away on this one, so it rebuilds the gene view
   from the design result rather than just widening what is on screen. */
function browserFit() {
  if (gb.geneData) {
    const hits = gb.hits, selected = gb.selected;
    browserOpenGene(gb.geneData);
    gb.selected = selected;
    gb.hits = (hits || []).filter((h) => String(h.chrom) === String(gb.chrom));
  }
  gb.start = gb.min;
  gb.end = gb.max;
  browserDraw();
}

/* Travel to one matching site, switching contig when the site is not on the
   gene's own.  Off the gene there are no candidates and no fetched sequence,
   only what the scan reported, which baseAt() falls back to. */
function browserGoToHit(hit, allHits, { scroll = true } = {}) {
  const chrom = String(hit.chrom);
  if (chrom !== String(gb.chrom)) {
    gb.chrom = chrom;
    gb.gene = null;
    gb.windows = [];
    gb.candidates = [];
  }
  /* The travelable range has to contain the destination, or the clamp would
     quietly land somewhere else: a site on this contig can still be far
     outside the gene's own window. */
  const low = Math.max(0, hit.start - 5000), high = hit.end + 5000;
  gb.min = gb.gene ? Math.min(gb.min, low) : low;
  gb.max = gb.gene ? Math.max(gb.max, high) : high;
  gb.hits = (allHits || gb.hits).filter((h) => String(h.chrom) === chrom);
  browserGoTo(hit.start - 26, hit.end + 26);
  /* Only scroll when the request came from somewhere the browser is out of
     sight; a click inside the results panel should not throw the page. */
  if (scroll) gbEl("browserBox").scrollIntoView({ behavior: "smooth", block: "start" });
}

/* Frame the selected guide with enough room to read its neighbourhood. */
function browserFocusGuide() {
  /* A spacer scanned directly carries no coordinates of its own, so the guide
     to frame is wherever the index found it exactly. */
  const target = [gb.selected, gb.candidates[0],
                  gb.hits.find((hit) => hit.mismatches === 0), gb.hits[0]]
    .find((x) => x && Number.isFinite(x.start));
  if (!target) return;
  browserGoTo(target.start - 40, target.end + 40);
}

/* ---------------------------------------------------------------- sequence */

const REV = { A: "T", C: "G", G: "C", T: "A", N: "N" };
const revComp = (seq) => [...seq].reverse().map((b) => REV[b] || "N").join("");

/* The reference base at a 0-based coordinate.

   Two sources, in order.  The design step fetched real sequence for the gene
   it scanned, which covers the on-target neighbourhood.  Away from the gene --
   at an off-target site on another contig -- no sequence was ever fetched,
   but the scan itself reported each site's own 20 bases, so those stand in.
   Hit targets are written 5'->3' on the guide's strand, so a minus-strand hit
   has to be flipped before it can be read against the forward reference. */
function baseAt(position) {
  for (const w of gb.windows) {
    if (position >= w.start && position < w.end) return w.seq[position - w.start];
  }
  for (const hit of gb.hits) {
    const span = hitSpan(hit);
    if (span && position >= span.from && position < span.from + span.seq.length) {
      return span.seq[position - span.from] || null;
    }
  }
  return null;
}

/* A hit's own bases on the forward strand, protospacer and PAM together: the
   PAM is the half of the site that decides whether Cas9 can cut there at all,
   so the reference row shows it rather than stopping at base 20.  On the minus
   strand the site reads leftwards, so the whole thing flips and starts three
   bases before the protospacer. */
function hitSpan(hit) {
  if (!hit || !hit.target) return null;
  const pam = /^[ACGT]+$/.test(String(hit.pam || "")) ? hit.pam : "";
  return hit.strand === "-"
    ? { from: hit.start - pam.length, seq: revComp(hit.target + pam) }
    : { from: hit.start, seq: hit.target + pam };
}

/* --------------------------------------------------------------- drawing */

const TRACK = { ruler: 38, gene: 30, guides: 58, hits: 38, seq: 0 };

function browserDraw() {
  const host = gbEl("gbCanvas");
  if (!host || !gb.chrom) return;
  gb.width = Math.max(320, host.clientWidth || 1000);

  const perPx = bpPerPx();
  /* Bases can come from the fetched reference or, away from it, from a site
     the scan reported; either is enough to draw the sequence track. */
  const hasBases = gb.windows.length > 0
    || gb.hits.some((hit) => hitSpan(hit) && hit.end > gb.start && hit.start < gb.end);
  const showSequence = perPx <= SEQUENCE_BP_PER_PX && hasBases;
  TRACK.seq = showSequence ? (gb.selected ? 80 : 44) : 0;
  /* A track with nothing in it is a row of empty space with a name on it, so
     the gene and candidate rows appear only when there is something to show --
     a spacer scanned directly has neither. */
  TRACK.gene = gb.gene ? 30 : 0;
  TRACK.guides = gb.candidates.length ? 58 : 0;

  const x = (pos) => GUTTER + ((pos - gb.start) / (gb.end - gb.start)) * plotWidth();
  const height = TRACK.ruler + TRACK.gene + TRACK.guides + TRACK.hits + TRACK.seq + 18;

  let y = 0;
  const parts = [];

  parts.push(drawRuler(x, y));
  y += TRACK.ruler;
  if (TRACK.gene) parts.push(drawGeneTrack(x, y));
  y += TRACK.gene;
  if (TRACK.guides) parts.push(drawGuideTrack(x, y));
  y += TRACK.guides;
  parts.push(drawHitTrack(x, y));
  y += TRACK.hits;
  if (showSequence) parts.push(drawSequenceTrack(x, y));

  host.innerHTML = `
    <svg id="gbSvg" viewBox="0 0 ${gb.width} ${height}" width="100%" height="${height}"
         role="img" aria-label="Genome browser showing ${gb.chrom} from ${gb.start} to ${gb.end}">
      ${parts.join("")}
    </svg>`;

  updateChrome(showSequence, hasBases);
  wireCanvas();
}

/* Round tick spacing to something a person would choose. */
function tickStep(span, target = 8) {
  const raw = span / target;
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  return [1, 2, 5, 10].map((m) => m * mag).find((s) => s >= raw) || mag * 10;
}

function drawRuler(x, y) {
  const step = tickStep(gb.end - gb.start);
  const first = Math.ceil(gb.start / step) * step;
  const total = TRACK.ruler + TRACK.gene + TRACK.guides + TRACK.hits + TRACK.seq;
  const ticks = [];
  for (let pos = first; pos < gb.end; pos += step) {
    const px = x(pos);
    ticks.push(`
      <line x1="${px.toFixed(1)}" y1="${y + 24}" x2="${px.toFixed(1)}" y2="${total}"
            class="gb-grid"/>
      <text x="${px.toFixed(1)}" y="${y + 17}" class="gb-tick">${formatBp(pos)}</text>`);
  }
  return `<g>${ticks.join("")}
    <line x1="${GUTTER}" y1="${y + 30}" x2="${gb.width}" y2="${y + 30}"
          stroke="var(--axis)" stroke-width="1"/></g>`;
}

function formatBp(pos) {
  // Full coordinates, always.  Every tick in a locus-wide view shares its
  // leading digits, so an abbreviation collapses them all to the same label.
  return Math.round(pos).toLocaleString("en-US");
}

function drawGeneTrack(x, y) {
  const g = gb.gene;
  if (!g) return "";
  const left = clampX(x(g.gene_start - 1)), right = clampX(x(g.gene_end));
  // The windows the design step actually scanned -- exons, usually.  A guide
  // can only have been found inside one of them, and showing that is the
  // difference between "no guides here" and "never looked here".
  const scanned = gb.windows.map((w) => {
    const wx = clampX(x(w.start)), ww = Math.max(1.5, clampX(x(w.end)) - wx);
    return `<rect x="${wx.toFixed(1)}" y="${y + 5}" width="${ww.toFixed(1)}" height="12"
              rx="2" class="gb-exon"><title>scanned ${w.start}–${w.end}</title></rect>`;
  }).join("");
  return `<g>
    <line x1="${left.toFixed(1)}" y1="${y + 11}" x2="${right.toFixed(1)}" y2="${y + 11}"
          class="gb-gene-line"/>
    ${scanned}
    <text x="6" y="${y + 11}" class="gb-track-label">${gbEsc(g.gene)} (${g.gene_strand === "-" ? "\u2212" : "+"})</text>
  </g>`;
}

/* A guide is an arrow: the point is the PAM end, which is also the end the
   cut sits near, so strand is readable without a legend. */
function guideShape(xStart, xEnd, top, h, strand) {
  const w = Math.max(3, xEnd - xStart);
  const tip = Math.min(6, w * 0.35);
  return strand === "-"
    ? `M${xStart + tip} ${top} L${xEnd} ${top} L${xEnd} ${top + h} L${xStart + tip} ${top + h} L${xStart} ${top + h / 2} Z`
    : `M${xStart} ${top} L${xEnd - tip} ${top} L${xEnd} ${top + h / 2} L${xEnd - tip} ${top + h} L${xStart} ${top + h} Z`;
}

function drawGuideTrack(x, y) {
  // Two rows so dense candidates do not overlap into a solid bar.
  const rows = [[], []];
  const placed = [];
  const shapes = gb.candidates.map((candidate) => {
    const xs = clampX(x(candidate.start)), xe = clampX(x(candidate.end));
    if (x(candidate.end) < GUTTER || x(candidate.start) > gb.width) return "";
    let row = 0;
    while (row < 2 && placed.some((p) => p.row === row && xs < p.xe + 3 && xe > p.xs - 3)) row++;
    if (row > 1) row = 1;
    placed.push({ row, xs, xe });
    const top = y + 10 + row * 21;
    const chosen = gb.selected && gb.selected.spacer === candidate.spacer;
    return `<path d="${guideShape(xs, xe, top, 16, candidate.strand)}"
      class="gb-guide${chosen ? " on" : ""}" tabindex="0" role="button"
      data-guide="${gbEsc(candidate.spacer)}"
      aria-label="Guide ${gbEsc(candidate.spacer)} at ${candidate.start}, ${candidate.strand} strand"
      ><title>${gbEsc(candidate.spacer)} ${gbEsc(candidate.pam)} · ${candidate.strand} · cut ${candidate.cut_site}</title></path>`;
  }).join("");

  // The cut site of the selected guide, marked across the whole view.
  let cut = "";
  if (gb.selected && gb.selected.cut_site !== null && gb.selected.cut_site !== undefined) {
    const cx = x(gb.selected.cut_site);
    if (cx > GUTTER - 5 && cx < gb.width + 5) {
      cut = `<line x1="${cx.toFixed(1)}" y1="${y}" x2="${cx.toFixed(1)}" y2="${y + TRACK.guides}"
               class="gb-cut"><title>cut site</title></line>`;
    }
  }
  return `<g>${cut}${shapes}
    <text x="6" y="${y + 20}" class="gb-track-label">candidate guides</text></g>`;
}

function drawHitTrack(x, y) {
  if (!gb.hits.length) {
    return gb.selected
      ? `<text x="6" y="${y + 18}" class="gb-track-label">matches · none on ${gbEsc(String(gb.chrom))}</text>`
      : "";
  }
  const marks = gb.hits.map((hit) => {
    const xs = clampX(x(hit.start)), xe = clampX(x(hit.end));
    if (x(hit.end) < GUTTER || x(hit.start) > gb.width) return "";
    const onTarget = hit.mismatches === 0;
    const severity = window.severityOf
      ? window.severityOf(hit.cfd_score) : { key: "warning", word: "" };
    const w = Math.max(3, xe - xs);
    return `<rect x="${xs.toFixed(1)}" y="${y + 10}" width="${w.toFixed(1)}" height="16" rx="3"
      fill="${onTarget ? "var(--series-1)" : `var(--${severity.key})`}"
      stroke="var(--surface)" stroke-width="1" class="gb-hit" tabindex="0" role="button"
      data-hit="${hit.start}"
      aria-label="${onTarget ? "On-target site" : `Off-target, ${hit.mismatches} substitutions, ${severity.word} predicted activity`} at ${hit.start}"
      ><title>${gbEsc(String(hit.chrom))}:${hit.start} · ${
        onTarget ? "on-target" : `${hit.mismatches} mismatches · CFD ${(hit.cfd_score ?? 0).toFixed(3)} · ${severity.word}`
      }</title></rect>`;
  }).join("");
  return `<g>${marks}<text x="6" y="${y + 18}" class="gb-track-label">matches for this guide</text></g>`;
}

/* The base-level track.  Reference on top; underneath it, the selected
   guide's own sequence aligned to where it binds, so "which nucleotides match
   the query" is answered by looking rather than by reading a table. */
function drawSequenceTrack(x, y) {
  const perBase = plotWidth() / (gb.end - gb.start);
  const cells = [];

  for (let pos = Math.floor(gb.start); pos < gb.end; pos++) {
    const base = baseAt(pos);
    if (!base) continue;
    const px = x(pos);
    if (px < GUTTER - perBase) continue;
    cells.push(`<rect x="${px.toFixed(2)}" y="${y + 4}" width="${(perBase - 0.6).toFixed(2)}"
      height="17" rx="2" class="gb-base gb-base-${base}"/>`);
    if (perBase >= 7) {
      cells.push(`<text x="${(px + perBase / 2).toFixed(2)}" y="${y + 17}"
        class="gb-base-letter">${base}</text>`);
    }
  }

  let query = "";
  const guide = gb.selected;
  if (guide && guide.spacer) {
    /* Align the query against whatever site is on screen.  At the on-target
       it matches by construction and says little; the view that earns its
       place is an off-target, where the differing bases light up.  So a hit
       overlapping the view wins, and the guide's own locus is the fallback. */
    const overlapping = gb.hits.find((h) => h.end > gb.start && h.start < gb.end);
    const anchor = overlapping
      ? { start: overlapping.start, strand: overlapping.strand, pam: overlapping.pam,
          label: overlapping.mismatches === 0 ? "on-target site" :
                 `off-target · ${overlapping.mismatches} substitutions` }
      : (guide.start !== undefined && guide.end > gb.start && guide.start < gb.end)
        ? { start: guide.start, strand: guide.strand, pam: guide.pam, label: "on-target site" }
        : null;

    if (anchor) {
      const forward = anchor.strand === "-" ? revComp(guide.spacer) : guide.spacer;
      const pamForward = anchor.strand === "-"
        ? revComp(anchor.pam || "") : (anchor.pam || "");
      const pamStart = anchor.strand === "-"
        ? anchor.start - pamForward.length : anchor.start + guide.spacer.length;

      const row = (seq, from, kind) => [...seq].map((qBase, i) => {
        const pos = from + i;
        if (pos < gb.start - 1 || pos > gb.end) return "";
        const px = x(pos);
        if (px < GUTTER - perBase) return "";
        const ref = baseAt(pos);
        const differs = ref !== null && ref !== qBase;
        return `<rect x="${px.toFixed(2)}" y="${y + 30}" width="${(perBase - 0.6).toFixed(2)}"
            height="17" rx="2" class="gb-q ${kind}${differs ? " gb-q-miss" : ""}"/>
          ${perBase >= 7 ? `<text x="${(px + perBase / 2).toFixed(2)}" y="${y + 43}"
            class="gb-base-letter${differs ? " miss" : ""}">${qBase}</text>` : ""}`;
      }).join("");

      const orientation = anchor.strand === "-"
        ? "reverse-complemented onto the forward strand" : "forward strand";
      const label = `<text x="6" y="${y + 38}" class="gb-track-label">query · ${
        gbEsc(anchor.label)}</text>
        <text x="6" y="${y + 50}" class="gb-track-label">${gbEsc(orientation)}</text>`;

      query = row(forward, anchor.start, "gb-q-spacer")
            + row(pamForward, pamStart, "gb-q-pam") + label;
    }
  }

  return `<g>${cells.join("")}${query}
    <text x="6" y="${y + 12}" class="gb-track-label">reference</text></g>`;
}

/* ------------------------------------------------------------- the chrome */

function updateChrome(showSequence, hasBases) {
  const span = gb.end - gb.start;
  gbEl("gbLocus").textContent =
    `${gb.chrom}:${gb.start.toLocaleString("en-US")}–${gb.end.toLocaleString("en-US")}`;
  gbEl("gbSpan").textContent = span >= 1000
    ? `${(span / 1000).toFixed(1)} kb in view`
    : `${span} bp in view`;

  const hint = gbEl("gbHint");
  if (showSequence) {
    const fromHit = !gb.windows.length;
    hint.textContent = (gb.selected
      ? "Genomic sequence with the query aligned beneath it; highlighted bases differ."
      : "Genomic sequence. Select a guide to align it against these bases.")
      + (fromHit ? " These bases come from the scan's own report of this site." : "");
  } else {
    const needed = Math.round(plotWidth() * SEQUENCE_BP_PER_PX);
    hint.textContent = hasBases
      ? `Zoom in to about ${needed.toLocaleString("en-US")} bp to read nucleotides.`
      : "No sequence is available for this stretch, so only the features above are drawn.";
  }
  gbEl("gbZoomIn").disabled = span <= MIN_SPAN;
  gbEl("gbZoomOut").disabled = span >= gb.max - gb.min;
}

/* --------------------------------------------------------------- controls */

function wireCanvas() {
  const svg = gbEl("gbSvg");
  if (!svg || svg.dataset.wired) return;
  svg.dataset.wired = "1";

  svg.addEventListener("wheel", (event) => {
    event.preventDefault();
    const box = svg.getBoundingClientRect();
    const scale = box.width / gb.width;
    const fraction = clamp(
      (event.clientX - box.left - GUTTER * scale) / (plotWidth() * scale), 0, 1);
    browserZoom(event.deltaY > 0 ? 1.25 : 0.8, fraction);
  }, { passive: false });

  svg.addEventListener("pointerdown", (event) => {
    if (event.target.dataset.guide || event.target.dataset.hit) return;
    svg.setPointerCapture(event.pointerId);
    gb.dragging = { x: event.clientX, start: gb.start, end: gb.end };
    svg.classList.add("dragging");
  });

  svg.addEventListener("pointermove", (event) => {
    if (!gb.dragging) return;
    const box = svg.getBoundingClientRect();
    const scale = box.width / gb.width;
    const moved = (event.clientX - gb.dragging.x) / (plotWidth() * scale)
      * (gb.dragging.end - gb.dragging.start);
    gb.start = gb.dragging.start - moved;
    gb.end = gb.dragging.end - moved;
    browserClampView();
    browserDraw();
  });

  const stop = () => { gb.dragging = null; svg.classList.remove("dragging"); };
  svg.addEventListener("pointerup", stop);
  svg.addEventListener("pointercancel", stop);

  // Clicking a guide in the browser selects it everywhere else.
  svg.querySelectorAll("[data-hit]").forEach((node) => {
    const jump = () => {
      const at = Number(node.dataset.hit);
      const hit = gb.hits.find((h) => h.start === at);
      if (hit) browserGoTo(hit.start - 26, hit.end + 26);
    };
    node.addEventListener("click", jump);
    node.addEventListener("keydown", (e) => {
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); jump(); }
    });
  });

  svg.querySelectorAll("[data-guide]").forEach((node) => {
    const pick = () => {
      const spacer = node.dataset.guide;
      if (window.selectBySpacer) window.selectBySpacer(spacer);
    };
    node.addEventListener("click", pick);
    node.addEventListener("keydown", (e) => {
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick(); }
    });
  });
}

function wireBrowserControls() {
  gbEl("gbZoomIn").addEventListener("click", () => browserZoom(0.5));
  gbEl("gbZoomOut").addEventListener("click", () => browserZoom(2));
  gbEl("gbFit").addEventListener("click", browserFit);
  gbEl("gbGuide").addEventListener("click", browserFocusGuide);
  window.addEventListener("resize", () => { if (gb.chrom) browserDraw(); });
}
