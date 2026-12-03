"use strict";

/* ---------------------------------------------------------------------------
   Interactive sequence views.

   One idea holds this file together: a guide is twenty positions, and every
   panel on the page is a different view of the same twenty.  A position
   focused in one view is focused in all of them -- the duplex, the helix, the
   codon track, the per-site alignment, the attention chart and the off-target
   table.  That cross-link is the point: it is what turns "this guide has four
   mismatches" into "this guide is mismatched where it matters least".

   Base tints are deliberately pale washes with the letter always printed on
   top.  The letter carries the identity; the tint is redundant, which is why
   four of them are allowed here when four categorical mark colours would not
   be -- nothing is encoded by hue alone.
   --------------------------------------------------------------------------- */

// SpCas9 geometry.  The protospacer is written 5' -> 3' with the PAM at the
// 3' end, so position 20 is PAM-proximal and position 1 is PAM-distal.
const GUIDE_LENGTH = 20;
// Blunt cut three bases from the PAM, between positions 17 and 18.
const CUT_AFTER = 17;
// The PAM-proximal seed. Mismatches inside it are far less tolerated, which is
// the single most useful thing to know about where a mismatch fell.
const SEED_START = 11;

const COMPLEMENT = { A: "T", C: "G", G: "C", T: "A", N: "N" };
const complementOf = (base) => COMPLEMENT[base] || "N";

/* NCBI translation table 1, indexed by base order T,C,A,G. */
const CODON_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const CODON_ORDER = "TCAG";
const ACID_NAMES = {
  F: "phenylalanine", L: "leucine", S: "serine", Y: "tyrosine", C: "cysteine",
  W: "tryptophan", P: "proline", H: "histidine", Q: "glutamine", R: "arginine",
  I: "isoleucine", M: "methionine", T: "threonine", N: "asparagine",
  K: "lysine", V: "valine", A: "alanine", D: "aspartate", E: "glutamate",
  G: "glycine", "*": "stop codon",
};

function translateCodon(codon) {
  const index = [...codon].reduce((acc, base) => {
    const at = CODON_ORDER.indexOf(base);
    return at < 0 ? -1 : (acc < 0 ? -1 : acc * 4 + at);
  }, 0);
  return index < 0 || codon.length < 3 ? null : CODON_ACIDS[index];
}

/* --------------------------------------------------------------- the focus */

/* The shared cursor. `position` is 0-based within the protospacer; `site` is
   the off-target hit currently opened in the alignment view. */
const viz = {
  position: null,
  site: null,
  view: "ladder",
  frame: 0,
  guide: null,     // the selected candidate
  hits: [],        // off-target hits for that candidate
};

const vizListeners = [];
const onFocusChange = (fn) => vizListeners.push(fn);

function focusPosition(position, { toggle = false } = {}) {
  viz.position = (toggle && viz.position === position) ? null : position;
  paintFocus();
  renderInspector();
  vizListeners.forEach((fn) => fn(viz.position));
}

/* Highlighting is a class toggle rather than a re-render, so dragging across
   the helix stays smooth and nothing loses scroll position. */
function paintFocus() {
  document.querySelectorAll("[data-pos]").forEach((node) => {
    const match = Number(node.dataset.pos) === viz.position;
    node.classList.toggle("is-focus", match);
    if (node.tagName === "BUTTON" || node.hasAttribute("tabindex")) {
      node.setAttribute("aria-pressed", match ? "true" : "false");
    }
  });
  document.querySelectorAll("[data-codon]").forEach((node) => {
    const [from, to] = node.dataset.codon.split("-").map(Number);
    node.classList.toggle("is-focus",
      viz.position !== null && viz.position >= from && viz.position <= to);
  });
}

/* ------------------------------------------------------- position analysis */

/* What the scan actually says about one position, summarised across every
   off-target site. */
function positionFacts(position) {
  const mismatched = viz.hits.filter((hit) => (hit.alignment || "")[position] === "X");
  const attention = viz.hits.filter((hit) => Array.isArray(hit.attention));
  const meanAttention = attention.length
    ? attention.reduce((sum, hit) => sum + hit.attention[position], 0) / attention.length
    : null;
  return {
    mismatched,
    worstCfd: mismatched.length
      ? Math.max(...mismatched.map((hit) => hit.cfd_score ?? 0)) : null,
    meanAttention,
    substitutions: [...new Set(mismatched.map((hit) => hit.target[position]))].sort(),
  };
}

const distanceFromPam = (position) => GUIDE_LENGTH - position;
const inSeed = (position) => position + 1 >= SEED_START;

/* --------------------------------------------------------- the base tile */

function baseTile(base, position, { role = "spacer", mismatch = false } = {}) {
  const classes = ["base", `base-${base}`];
  if (mismatch) classes.push("is-mismatch");
  if (role !== "spacer") classes.push(`base-${role}`);
  if (inSeed(position) && role === "spacer") classes.push("in-seed");
  const label = position === null ? base
    : `Position ${position + 1}, ${base}, ${distanceFromPam(position)} from the PAM`;
  return `<button type="button" class="${classes.join(" ")}"
    ${position === null ? "" : `data-pos="${position}"`}
    aria-label="${label}" aria-pressed="false"
    >${base}</button>`;
}

/* ------------------------------------------------------ the duplex ladder */

function renderLadder(spacer, pam) {
  const positions = [...spacer];

  /* The cut falls between two bases, not on one, so it is drawn as a gap in
     every rail at the same index rather than as a mark on a tile. */
  const CUT_GAP = `<span class="cut-gap" title="Cas9 blunt cut, 3 bp from the PAM"></span>`;
  const withCut = (cells) => cells
    .flatMap((cell, i) => i === CUT_AFTER - 1 ? [cell, CUT_GAP] : [cell]).join("");

  const top = withCut(positions.map((base, i) => baseTile(base, i)))
    + `<span class="base-gap"></span>`
    + [...pam].map((base) => baseTile(base, null, { role: "pam" })).join("");

  // The rungs: a base pair is a bond, and showing it is what makes this a
  // duplex rather than two rows of letters.
  const rungs = withCut(positions.map((_, i) => `<span class="rung" data-pos="${i}"></span>`))
    + `<span class="base-gap"></span>`
    + [...pam].map(() => `<span class="rung rung-pam"></span>`).join("");

  const bottom = withCut(positions.map((base, i) =>
    baseTile(complementOf(base), i, { role: "comp" })))
    + `<span class="base-gap"></span>`
    + [...pam].map((base) => baseTile(complementOf(base), null, { role: "pam" })).join("");

  const ruler = withCut(positions.map((_, i) => {
    const show = i === 0 || (i + 1) % 5 === 0;
    return `<span class="tick" data-pos="${i}">${show ? i + 1 : ""}</span>`;
  })) + `<span class="base-gap"></span><span class="tick pam-tick">PAM</span>`;

  /* The seed drawn as one continuous bracket under the positions it actually
     covers, so "PAM-proximal" is a thing you can see rather than a phrase to
     remember.  The cut falls inside the seed, so its gap is bridged.  The PAM
     is not part of the seed and gets no bracket. */
  const seed = positions.map((_, i) => {
    const on = inSeed(i);
    const cap = on && !inSeed(i - 1);
    const cell = `<span class="seed-cell${on ? " on" : ""}${cap ? " cap" : ""}"></span>`;
    return i === CUT_AFTER - 1
      ? cell + `<span class="seed-gap${on ? " on" : ""}"></span>`
      : cell;
  }).join("");

  return `
    <div class="ladder" role="group" aria-label="Protospacer duplex">
      <div class="ladder-rail"><span class="rail-end">5′</span>${top}<span class="rail-end">3′</span></div>
      <div class="ladder-rail rungs"><span class="rail-end"></span>${rungs}<span class="rail-end"></span></div>
      <div class="ladder-rail"><span class="rail-end">3′</span>${bottom}<span class="rail-end">5′</span></div>
      <div class="ladder-rail ruler"><span class="rail-end"></span>${ruler}<span class="rail-end"></span></div>
      <div class="ladder-rail seed-rail"><span class="rail-end"></span>${seed}<span class="rail-end"></span></div>
      <div class="ladder-marks">
        <span class="mark-seed">seed region · positions ${SEED_START}–${GUIDE_LENGTH}, PAM-proximal</span>
        <span class="mark-cut">blunt cut, 3 bp from the PAM</span>
      </div>
    </div>`;
}

/* ----------------------------------------------------------- the helix */

/* The same twenty positions wound into a duplex. Each rung is a hit target,
   so the helix is a control, not an illustration. */
function renderHelix(spacer) {
  const width = 760, height = 168, pad = 26;
  const mid = height / 2, amplitude = 44;
  const step = (width - pad * 2) / (GUIDE_LENGTH - 1);
  // B-DNA turns once every ~10.5 base pairs.  Using the real figure, with a
  // quarter-turn offset, also keeps the first and last pairs off a crossing,
  // where the two strands coincide and the pair would collapse to a blob.
  const phase = (i) => (i * 2 * Math.PI) / 10.5 + 0.7;
  const yTop = (i) => mid - Math.sin(phase(i)) * amplitude;
  const yBottom = (i) => mid + Math.sin(phase(i)) * amplitude;
  const x = (i) => pad + i * step;

  const path = (fn) => {
    const points = [];
    for (let t = 0; t <= (GUIDE_LENGTH - 1) * 8; t++) {
      const i = t / 8;
      points.push(`${x(i).toFixed(1)} ${fn(i).toFixed(1)}`);
    }
    return "M" + points.join(" L");
  };

  const rungs = [...spacer].map((base, i) => {
    // |sin| near 1 means the strands are far apart and the pair faces the
    // viewer; near 0 they cross and the rung is edge-on.
    const openness = Math.abs(Math.sin(phase(i)));
    return `
      <g class="helix-rung" data-pos="${i}" tabindex="0" role="button"
         aria-label="Position ${i + 1}, ${base} paired with ${complementOf(base)}, ${distanceFromPam(i)} from the PAM"
         aria-pressed="false">
        <line x1="${x(i).toFixed(1)}" y1="${yTop(i).toFixed(1)}"
              x2="${x(i).toFixed(1)}" y2="${yBottom(i).toFixed(1)}"
              class="helix-bond" style="opacity:${(0.18 + 0.5 * openness).toFixed(2)}"/>
        <circle cx="${x(i).toFixed(1)}" cy="${yTop(i).toFixed(1)}"
                r="${(5.5 + 4.5 * openness).toFixed(1)}" class="helix-node node-${base}"
                opacity="${(0.4 + 0.6 * openness).toFixed(2)}"/>
        <circle cx="${x(i).toFixed(1)}" cy="${yBottom(i).toFixed(1)}"
                r="${(5.5 + 4.5 * openness).toFixed(1)}" class="helix-node node-${complementOf(base)}"
                opacity="${(0.4 + 0.6 * openness).toFixed(2)}"/>
        ${openness < 0.3 ? "" : `
        <text x="${x(i).toFixed(1)}" y="${(yTop(i) + 3.4).toFixed(1)}"
              class="helix-letter" opacity="${openness.toFixed(2)}">${base}</text>
        <text x="${x(i).toFixed(1)}" y="${(yBottom(i) + 3.4).toFixed(1)}"
              class="helix-letter" opacity="${openness.toFixed(2)}">${complementOf(base)}</text>`}
        <rect x="${(x(i) - step / 2).toFixed(1)}" y="0" width="${step.toFixed(1)}"
              height="${height}" fill="transparent" class="helix-hit"/>
      </g>`;
  }).join("");

  const cutX = x(CUT_AFTER - 0.5);
  return `
    <svg class="helix" viewBox="0 0 ${width} ${height}" role="group"
         aria-label="The protospacer drawn as a double helix; each rung is one base pair">
      <path d="${path(yTop)}" class="helix-strand strand-a"/>
      <path d="${path(yBottom)}" class="helix-strand strand-b"/>
      ${rungs}
      <line x1="${cutX.toFixed(1)}" y1="4" x2="${cutX.toFixed(1)}" y2="${height - 20}"
            class="helix-cut"/>
      <text x="${cutX.toFixed(1)}" y="${height - 6}" class="helix-cut-label">cut</text>
    </svg>`;
}

/* ------------------------------------------------------- the codon track */

/* Reading frames over the protospacer as written. This is genomic sequence,
   not a transcript, so the frame is offered rather than asserted -- see the
   note the panel prints beneath it. */
function renderCodons(spacer, frame) {
  const cells = [];
  for (let start = frame; start + 2 < spacer.length; start += 3) {
    const codon = spacer.slice(start, start + 3);
    const acid = translateCodon(codon);
    const stop = acid === "*";
    cells.push(`
      <button type="button" class="codon${stop ? " is-stop" : ""}"
              data-codon="${start}-${start + 2}"
              aria-label="Codon ${codon} at positions ${start + 1} to ${start + 3}, ${
                acid ? ACID_NAMES[acid] : "not translatable"}">
        <span class="codon-bases">${[...codon].map((base, k) =>
          `<i class="codon-base base-${base}" data-pos="${start + k}">${base}</i>`).join("")}</span>
        <span class="codon-acid">${acid || "?"}</span>
        <span class="codon-name">${acid ? ACID_NAMES[acid] : "—"}</span>
      </button>`);
  }
  const leading = frame;
  const trailing = (spacer.length - frame) % 3;
  return `
    <div class="codon-track">
      ${leading ? `<span class="codon-partial">${spacer.slice(0, leading)}</span>` : ""}
      ${cells.join("")}
      ${trailing ? `<span class="codon-partial">${spacer.slice(spacer.length - trailing)}</span>` : ""}
    </div>`;
}

/* ------------------------------------------------- the guide explorer card */

function renderGuideExplorer(candidate, hits) {
  viz.guide = candidate;
  viz.hits = hits || [];
  viz.site = null;

  const box = document.getElementById("explorerBox");
  if (!candidate) { box.classList.add("hidden"); return; }
  box.classList.remove("hidden");

  document.getElementById("explorerBody").innerHTML =
    viz.view === "helix" ? renderHelix(candidate.spacer)
                         : renderLadder(candidate.spacer, candidate.pam);

  document.getElementById("codonBody").innerHTML =
    renderCodons(candidate.spacer, viz.frame);

  document.querySelectorAll("#viewToggle [data-view]").forEach((button) => {
    button.classList.toggle("on", button.dataset.view === viz.view);
    button.setAttribute("aria-pressed", button.dataset.view === viz.view);
  });
  document.querySelectorAll("#frameToggle [data-frame]").forEach((button) => {
    button.classList.toggle("on", Number(button.dataset.frame) === viz.frame);
    button.setAttribute("aria-pressed", Number(button.dataset.frame) === viz.frame);
  });

  renderSiteList();
  renderAlignment();
  renderInspector();
  wirePositions();
  paintFocus();
}

/* Every element that carries a position becomes a control for the focus. */
function wirePositions() {
  document.querySelectorAll("[data-pos]").forEach((node) => {
    if (node.dataset.wired) return;
    node.dataset.wired = "1";
    const position = Number(node.dataset.pos);
    node.addEventListener("click", () => focusPosition(position, { toggle: true }));
    node.addEventListener("mouseenter", () => {
      if (viz.position === null) previewPosition(position);
    });
    if (node.tagName !== "BUTTON") {
      node.addEventListener("keydown", (event) => {
        if (event.key === "Enter" || event.key === " ") {
          event.preventDefault();
          focusPosition(position, { toggle: true });
        }
      });
    }
  });
  document.querySelectorAll("[data-codon]").forEach((node) => {
    if (node.dataset.wired) return;
    node.dataset.wired = "1";
    const [from] = node.dataset.codon.split("-").map(Number);
    node.addEventListener("click", () => focusPosition(from, { toggle: true }));
  });
}

let previewTimer = null;
function previewPosition(position) {
  clearTimeout(previewTimer);
  previewTimer = setTimeout(() => renderInspector(position), 40);
}

/* ------------------------------------------------------- the site chooser */

/* The off-target sites, as a strip of chips ranked by predicted severity.
   Choosing one opens it in the alignment view below. */
function renderSiteList() {
  const list = document.getElementById("siteList");
  if (!viz.hits.length) {
    list.innerHTML = `<p class="note-sm" style="margin:0">
      No off-target site was found for this guide, so there is nothing to align
      against. The duplex above is the on-target site only.</p>`;
    return;
  }
  const ranked = viz.hits.slice()
    .sort((a, b) => (b.cfd_score ?? 0) - (a.cfd_score ?? 0));
  if (!viz.site) viz.site = ranked[0];

  list.innerHTML = ranked.map((hit, index) => {
    const severity = window.severityOf ? window.severityOf(hit.cfd_score) : { key: "", word: "" };
    const on = hit === viz.site;
    return `<button type="button" class="site-chip${on ? " on" : ""}" data-site="${index}"
      aria-pressed="${on}"
      title="${hit.chrom}:${hit.start} · CFD ${(hit.cfd_score ?? 0).toFixed(3)} · ${severity.word}">
      <i class="site-dot" style="background:var(--${severity.key})"></i>
      <span class="mono">${hit.chrom}:${Number(hit.start).toLocaleString("en-US")}</span>
      <span class="site-mm">${hit.mismatches} mm</span>
    </button>`;
  }).join("");

  list.querySelectorAll("[data-site]").forEach((button) => {
    button.addEventListener("click", () => {
      viz.site = ranked[Number(button.dataset.site)];
      renderSiteList();
      renderAlignment();
      renderInspector();
      wirePositions();
      paintFocus();
      /* Picking a site here is also a statement about where to look, so the
         browser travels to it and the two views stay on the same locus. */
      if (window.browserGoToHit) browserGoToHit(viz.site, viz.hits, { scroll: false });
    });
  });
}

/* ---------------------------------------------------- the alignment view */

/* Guide over site, column by column, with the substitution spelled out where
   they differ. This is the "which positions match each other" view. */
function renderAlignment() {
  const box = document.getElementById("alignBody");
  const hit = viz.site;
  if (!hit || !viz.guide) {
    box.innerHTML = "";
    document.getElementById("alignMeta").innerHTML = "";
    return;
  }
  const guide = viz.guide.spacer;
  const target = hit.target || "";
  const alignment = hit.alignment || "";

  const columns = [...guide].map((base, i) => {
    const other = target[i] || "?";
    const mismatch = alignment[i] === "X";
    return `
      <div class="align-col${mismatch ? " is-mismatch" : ""}${inSeed(i) ? " in-seed" : ""}"
           data-pos="${i}" tabindex="0" role="button" aria-pressed="false"
           aria-label="Position ${i + 1}: guide ${base}, site ${other}, ${
             mismatch ? "mismatch" : "match"}${inSeed(i) ? ", in the seed region" : ""}">
        <span class="align-base base-${base}">${base}</span>
        <span class="align-link">${mismatch
          ? `<svg viewBox="0 0 12 22" aria-hidden="true"><path d="M3 3 9 19M9 3 3 19"/></svg>`
          : `<svg viewBox="0 0 12 22" aria-hidden="true"><path d="M6 2v18"/></svg>`}</span>
        <span class="align-base base-${other}">${other}</span>
        <span class="align-num">${i + 1}</span>
      </div>`;
  }).join("");

  box.innerHTML = `
    <div class="align-labels">
      <span>guide</span><span></span><span>site</span><span></span>
    </div>
    <div class="align-grid">${columns}</div>
    <div class="align-pam">
      <span class="note-sm">PAM</span>
      <span class="seq pam">${hit.pam || ""}</span>
    </div>`;

  const severity = window.severityOf ? window.severityOf(hit.cfd_score) : null;
  const seedMismatches = [...alignment]
    .filter((mark, i) => mark === "X" && inSeed(i)).length;
  document.getElementById("alignMeta").innerHTML = `
    <div class="align-stats">
      <span><b>${hit.mismatches}</b> substitution${hit.mismatches === 1 ? "" : "s"}</span>
      <span><b>${seedMismatches}</b> in the seed</span>
      <span>CFD <b>${(hit.cfd_score ?? 0).toFixed(4)}</b></span>
      <span>MIT <b>${(hit.mit_score ?? 0).toFixed(3)}</b></span>
      ${hit.model_score !== undefined ? `<span>model <b>${hit.model_score.toFixed(4)}</b></span>` : ""}
      <span class="mono note-sm">${hit.chrom}:${Number(hit.start).toLocaleString("en-US")} ${hit.strand}</span>
    </div>
    ${seedMismatches === 0 && hit.mismatches > 0 ? `
      <p class="note-sm" style="margin:8px 0 0">Every substitution here falls outside
      the seed, which is where Cas9 tolerates them most — one reason this site can
      still score highly.</p>` : ""}`;
}

/* --------------------------------------------------------- the inspector */

function renderInspector(preview = null) {
  const position = preview !== null ? preview : viz.position;
  const box = document.getElementById("inspector");
  if (position === null || !viz.guide) {
    box.innerHTML = `<p class="note-sm" style="margin:0">
      Select any base, rung or codon above to see what the scan found at that
      position across every off-target site.</p>`;
    return;
  }
  const base = viz.guide.spacer[position];
  const facts = positionFacts(position);
  const total = viz.hits.length;
  const severity = facts.worstCfd !== null && window.severityOf
    ? window.severityOf(facts.worstCfd) : null;

  box.innerHTML = `
    <div class="inspect-grid">
      <div>
        <div class="tile-label">Position</div>
        <div class="tile-value">${position + 1}<span class="note-sm" style="font-size:13px">
          / ${GUIDE_LENGTH}</span></div>
        <div class="tile-foot">${distanceFromPam(position)} bp from the PAM${
          inSeed(position) ? " · in the seed" : " · outside the seed"}</div>
      </div>
      <div>
        <div class="tile-label">Base pair</div>
        <div class="tile-value mono">${base}·${complementOf(base)}</div>
        <div class="tile-foot">guide base and its template partner</div>
      </div>
      <div>
        <div class="tile-label">Mismatched here</div>
        <div class="tile-value">${facts.mismatched.length}<span class="note-sm"
          style="font-size:13px"> / ${total}</span></div>
        <div class="tile-foot">${facts.substitutions.length
          ? "seen as " + facts.substitutions.map((b) => `${base}→${b}`).join(", ")
          : "no off-target site differs here"}</div>
      </div>
      <div>
        <div class="tile-label">Worst CFD among those</div>
        <div class="tile-value">${facts.worstCfd === null ? "—" : facts.worstCfd.toFixed(3)}</div>
        <div class="tile-foot">${severity ? severity.word + " predicted activity" : "—"}</div>
      </div>
      <div>
        <div class="tile-label">Mean attention</div>
        <div class="tile-value">${facts.meanAttention === null ? "—"
          : facts.meanAttention.toFixed(4)}</div>
        <div class="tile-foot">${facts.meanAttention === null
          ? "model output unavailable" : "model weight at this position"}</div>
      </div>
    </div>`;
}

/* ------------------------------------------------------------- controls */

function wireVizControls() {
  document.querySelectorAll("#viewToggle [data-view]").forEach((button) => {
    button.addEventListener("click", () => {
      viz.view = button.dataset.view;
      renderGuideExplorer(viz.guide, viz.hits);
    });
  });
  document.querySelectorAll("#frameToggle [data-frame]").forEach((button) => {
    button.addEventListener("click", () => {
      viz.frame = Number(button.dataset.frame);
      renderGuideExplorer(viz.guide, viz.hits);
    });
  });
  // Arrow keys walk the guide once something is focused: the fastest way to
  // sweep a mismatch along the seed boundary and watch the numbers move.
  document.addEventListener("keydown", (event) => {
    if (viz.position === null) return;
    const tag = (event.target.tagName || "").toLowerCase();
    if (tag === "input" || tag === "select" || tag === "textarea") return;
    if (event.key === "ArrowRight" || event.key === "ArrowLeft") {
      event.preventDefault();
      const next = viz.position + (event.key === "ArrowRight" ? 1 : -1);
      if (next >= 0 && next < GUIDE_LENGTH) focusPosition(next);
    } else if (event.key === "Escape") {
      focusPosition(null);
    }
  });
}
