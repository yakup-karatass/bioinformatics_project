"use strict";

/* ---------------------------------------------------------------------------
   CRISPR guide design - interface logic.

   The search, scoring and ranking behaviour here is unchanged from the first
   version of this page: the same endpoints, the same job lifecycle, the same
   sort semantics, and the same refusal to show an unknown value as a zero.
   What changed is the presentation layer and the charts.

   Charts follow the project's visualization rules: a form chosen for the
   data's job, then colour assigned by job -- categorical slot 1 for identity
   (this guide), a validated single-hue ordinal ramp for ordered magnitude
   (mismatch tiers), the four status steps for state (site severity) -- thin
   marks on hairline grids, a legend whenever two marks share a plot, a hover
   and keyboard tooltip layer, and a table view beside every chart so no value
   is reachable only by pointing at it.
   --------------------------------------------------------------------------- */

// Same origin as the API, so no CORS and no configuration to get wrong.
const API = "/api/v1/grna";

// Every scan this page submits uses the engine's full substitution budget.
const MAX_MISMATCH = 4;

let candidates = [];
let geneInfo = null;
let selected = null;
let pollTimer = null;
let lastResult = null;      // kept so the CSV button can re-serialise it
let lastCandidate = null;
let scans = new Map();      // spacer -> scan summary, once a batch has run
let batchSummary = null;    // {wanted, failures} while a batch result is shown
let batchRunning = false;
let sortKey = null;         // null = the order the API returned
let sortDir = -1;           // -1 descending, 1 ascending

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s).replace(/[&<>"]/g, (c) =>
  ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const num = (v) => Number(v).toLocaleString("en-US");

// A 500 from FastAPI is plain text, not JSON.  Parsing it blindly hides the
// real message behind a "not valid JSON" error, so read the body once and
// decide afterwards.
async function readJson(response) {
  const text = await response.text();
  let payload = null;
  try {
    payload = JSON.parse(text);
  } catch (error) {
    if (!response.ok) {
      throw new Error(`${response.status} ${response.statusText}: ` +
                      text.slice(0, 200));
    }
    throw new Error("Server returned a non-JSON response: " + text.slice(0, 200));
  }
  if (!response.ok) {
    throw new Error(payload.detail || `${response.status} ${response.statusText}`);
  }
  return payload;
}

// The chromosome-wide risk map is drawn on GRCh38 lanes, so a synthetic
// contig has no place on it.  The genome browser has no such limit: it draws
// whatever coordinates the index reports.
const plottable = (chrom) => /^(chr)?([0-9]{1,2}|X|Y|M|MT)$/i.test(chrom);

// ------------------------------------------------------------------ severity

/* CFD is a prediction of how efficiently a site is cut, so it is a *state*,
   not an identity or a plain magnitude: it gets the four reserved status
   steps.  Every place these are drawn also prints the word, because a status
   colour is never allowed to carry the meaning on its own. */
const SEVERITY = [
  { from: 0.50, key: "critical", word: "high" },
  { from: 0.20, key: "serious", word: "elevated" },
  { from: 0.05, key: "warning", word: "low" },
  { from: -1, key: "good", word: "minimal" },
];

const severityOf = (cfd) => SEVERITY.find((band) => (cfd ?? 0) >= band.from);
// viz.js shares this page's severity bands rather than inventing its own.
window.severityOf = severityOf;
const statusVar = (key) => `var(--${key})`;

/* MIT guide specificity is the page's headline verdict on a guide, so it is
   read the same way: a state with a word attached. */
function specificityState(value) {
  if (value === null || value === undefined) return { key: null, word: "not scanned" };
  if (value >= 80) return { key: "good", word: "high specificity" };
  if (value >= 50) return { key: "warning", word: "moderate specificity" };
  if (value >= 20) return { key: "serious", word: "low specificity" };
  return { key: "critical", word: "very low specificity" };
}

const STATUS_GLYPH = {
  good: "M20 6 9 17l-5-5",
  warning: "M12 8v5M12 16.5v.01M10.3 3.9 2.6 17a1.8 1.8 0 0 0 1.6 2.7h15.6a1.8 1.8 0 0 0 1.6-2.7L13.7 3.9a1.8 1.8 0 0 0-3.4 0z",
  serious: "M12 8v5M12 16.5v.01M10.3 3.9 2.6 17a1.8 1.8 0 0 0 1.6 2.7h15.6a1.8 1.8 0 0 0 1.6-2.7L13.7 3.9a1.8 1.8 0 0 0-3.4 0z",
  critical: "M12 7v6M12 16.5v.01M21 12a9 9 0 1 1-18 0 9 9 0 0 1 18 0z",
};

const glyph = (key, size = 13) => !key ? "" : `
  <svg class="glyph" width="${size}" height="${size}" viewBox="0 0 24 24" fill="none"
       stroke="${statusVar(key)}" stroke-width="2" stroke-linecap="round"
       stroke-linejoin="round" aria-hidden="true"><path d="${STATUS_GLYPH[key]}"/></svg>`;

// ------------------------------------------------------------------- theme

const THEME_KEY = "crispr-theme";

function applyTheme(theme) {
  document.documentElement.dataset.theme = theme;
  $("themeIcon").innerHTML = theme === "dark"
    ? `<circle cx="12" cy="12" r="4.2"/><path d="M12 2.5v2M12 19.5v2M2.5 12h2M19.5 12h2M5.3 5.3l1.4 1.4M17.3 17.3l1.4 1.4M18.7 5.3l-1.4 1.4M6.7 17.3l-1.4 1.4"/>`
    : `<path d="M20.5 14.5A8.5 8.5 0 0 1 9.5 3.5a8.5 8.5 0 1 0 11 11z"/>`;
  // Charts read their colours from CSS custom properties, which do not
  // re-resolve inside an already-serialised SVG string.
  redrawCharts();
}

function initTheme() {
  let stored = null;
  try { stored = localStorage.getItem(THEME_KEY); } catch (error) { /* private mode */ }
  const prefersLight = window.matchMedia("(prefers-color-scheme: light)").matches;
  applyTheme(stored || (prefersLight ? "light" : "dark"));
}

function toggleTheme() {
  const next = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
  try { localStorage.setItem(THEME_KEY, next); } catch (error) { /* private mode */ }
  applyTheme(next);
}

// ------------------------------------------------------------------ health

/* /readyz is API-to-Redis readiness only: it does not prove a worker is up or
   an index is mounted, and the pill says exactly that much and no more. */
async function pollHealth() {
  const pill = $("healthPill");
  const text = $("healthText");
  try {
    const response = await fetch("/readyz", { cache: "no-store" });
    if (response.ok) {
      pill.dataset.state = "up";
      text.textContent = "API and Redis ready";
      pill.title = "The API can reach Redis. This does not prove a worker or an index is ready.";
    } else {
      pill.dataset.state = "warn";
      text.textContent = "Redis unavailable";
      pill.title = "The API is answering but cannot reach Redis, so no scan can be queued.";
    }
  } catch (error) {
    pill.dataset.state = "down";
    text.textContent = "API unreachable";
    pill.title = "The page loaded but the API is not answering.";
  }
}

// ----------------------------------------------------------------- tooltips

/* One shared tooltip, driven by data attributes on the marks.  Hover and
   keyboard focus show the same thing, and every value it carries is also in
   the table view beside the chart. */
const tip = () => $("tip");

function showTip(element) {
  const label = element.dataset.tip;
  if (!label) return;
  const node = tip();
  node.innerHTML = label;
  node.classList.add("on");
  node.setAttribute("aria-hidden", "false");
  const box = element.getBoundingClientRect();
  const own = node.getBoundingClientRect();
  const x = Math.min(Math.max(box.left + box.width / 2, own.width / 2 + 8),
                     window.innerWidth - own.width / 2 - 8);
  node.style.left = `${x + window.scrollX}px`;
  node.style.top = `${box.top + window.scrollY - 8}px`;
}

function hideTip() {
  tip().classList.remove("on");
  tip().setAttribute("aria-hidden", "true");
}

function wireTips(container) {
  container.querySelectorAll("[data-tip]").forEach((mark) => {
    mark.addEventListener("mouseenter", () => showTip(mark));
    mark.addEventListener("focus", () => showTip(mark));
    mark.addEventListener("mouseleave", hideTip);
    mark.addEventListener("blur", hideTip);
  });
}

// ------------------------------------------------------------- chart pieces

/* A column with a 4px rounded data-end and a square foot on the baseline. */
function columnPath(x, y, width, height, radius = 4) {
  const r = Math.max(0, Math.min(radius, width / 2, height));
  if (height <= 0) return "";
  return `M${x} ${y + height} L${x} ${y + r} Q${x} ${y} ${x + r} ${y} ` +
         `L${x + width - r} ${y} Q${x + width} ${y} ${x + width} ${y + r} ` +
         `L${x + width} ${y + height} Z`;
}

/* Axis ticks at clean numbers, printed in full because every count on this
   page is small enough to read that way.  `minStep` is 1 on a count axis: a
   tick at 0.25 sites would be arithmetic nonsense on a scale of whole sites. */
function niceTicks(max, { count = 4, minStep = 0 } = {}) {
  if (max <= 0) return [0, Math.max(1, minStep)];
  const raw = max / count;
  const magnitude = Math.pow(10, Math.floor(Math.log10(raw)));
  let step = [1, 2, 2.5, 5, 10].map((m) => m * magnitude)
    .find((candidate) => candidate >= raw) || magnitude * 10;
  if (minStep) step = Math.max(minStep, Math.ceil(step / minStep) * minStep);
  // The domain has to reach the largest value.  Stopping at the last tick below
  // it draws the tallest bar straight through the top of the plot.
  const top = Math.ceil(max / step) * step;
  const ticks = [];
  for (let i = 0; i * step <= top + step / 2; i++) ticks.push(i * step);
  return ticks;
}

// ------------------------------------------------------------------ design

async function findGuides(event) {
  if (event) event.preventDefault();
  const gene = $("gene").value.trim();
  if (!gene) return;

  $("designBtn").disabled = true;
  $("designMsg").innerHTML =
    `<span class="spin"></span> Resolving ${esc(gene)} and collecting protospacers…`;
  $("designMsg").className = "status-line";
  // Scans belong to the gene they were run for.
  scans.clear();
  sortKey = null;
  batchSummary = null;
  $("batchProgress").textContent = "";

  try {
    const response = await fetch(`${API}/design`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        gene,
        limit: 50,
        whole_locus: $("wholeLocus").checked,
      }),
    });
    const payload = await readJson(response);

    geneInfo = payload;
    candidates = payload.candidates;
    selected = null;
    lastResult = null;
    lastCandidate = null;
    $("emptyState").classList.add("hidden");
    $("offBox").classList.add("hidden");
    $("designMsg").innerHTML =
      `${num(payload.n_candidates)} protospacer${payload.n_candidates === 1 ? "" : "s"} ` +
      `found in ${esc(payload.gene)}; the ${num(payload.candidates.length)} best by ` +
      `sequence rules are listed below.`;
    renderGeneInfo(payload);
    renderCandidates(candidates);
    showBrowser(payload);
  } catch (error) {
    $("designMsg").innerHTML =
      `${glyph("critical", 14)} <span class="err">${esc(error.message || error)}</span>`;
  } finally {
    $("designBtn").disabled = false;
  }
}

function renderGeneInfo(data) {
  $("geneInfo").classList.remove("hidden");

  const span = data.gene_end - data.gene_start;
  const tiles = [
    ["Gene", `${esc(data.gene)}`, esc(data.ensembl_id || data.source || "")],
    ["Locus", `${esc(data.chrom)}:${num(data.gene_start)}`,
      `${num(span)} bp · ${esc(data.gene_strand)} strand`],
    ["Reference", esc(data.assembly), esc(data.source || "")],
    ["Scanned", esc(data.scanned), "region the protospacers came from"],
    ["Protospacers", num(data.n_candidates),
      `${num(data.candidates.length)} shortlisted`],
  ];

  $("geneTiles").innerHTML = tiles.map(([label, value, foot]) => `
    <div class="tile">
      <div class="tile-label">${label}</div>
      <div class="tile-value small">${value}</div>
      ${foot ? `<div class="tile-foot">${foot}</div>` : ""}
    </div>`).join("");

  $("geneNotes").innerHTML = data.source && data.source !== "Ensembl" ? `
    <div class="callout" style="margin-bottom:20px">
      ${glyph("warning", 15)}
      <p>Ensembl did not respond, so <strong>${esc(data.gene)}</strong> was resolved from
         ${esc(data.source)} instead. Same reference assembly, a different annotation
         release, so exon boundaries may differ slightly from an Ensembl run.</p>
    </div>` : "";
}

// The three scorers disagree, and which guide looks safest depends on which
// one is trusted: a site CFD calls tolerable the model may call efficiently
// cut.  Ranking by one number hides that, so every column can be sorted.

const SORT_VALUES = {
  spacer: (c) => c.spacer,
  pam: (c) => c.pam,
  strand: (c) => c.strand,
  cut_site: (c) => c.cut_site,
  gc: (c) => c.gc_content,
  gene: (c) => c.gene_fraction,
  score: (c) => c.rule_score,
  specificity: (c) => scans.get(c.spacer)?.specificity ?? 0,
  offTargets: (c) => scans.get(c.spacer)?.offTargets ?? 0,
  // No off-targets means no worst case, which is the best possible value --
  // distinct from a scan that failed, which is handled as unknown below.
  worstCfd: (c) => scans.get(c.spacer)?.worstCfd ?? 0,
  worstModel: (c) => scans.get(c.spacer)?.worstModel ?? 0,
};

const SCAN_COLUMNS = new Set(["specificity", "offTargets", "worstCfd", "worstModel"]);
const TEXT_COLUMNS = new Set(["spacer", "pam", "strand"]);

// The summary line under the table used to state the ranking as a fixed
// string, which stopped being true the moment a column header was clicked.
// It is derived from the sort state instead, and rewritten on every re-sort.

const SORT_LABELS = {
  spacer: "spacer",
  pam: "PAM",
  strand: "strand",
  cut_site: "cut site",
  gc: "GC content",
  gene: "position in gene",
  score: "sequence rule score",
  specificity: "MIT specificity",
  offTargets: "off-target count",
  worstCfd: "worst CFD",
  worstModel: "worst model score",
};

function describeSort() {
  if (!sortKey) return "the order the API returned";
  const label = SORT_LABELS[sortKey] ?? sortKey;
  const direction = TEXT_COLUMNS.has(sortKey)
    ? (sortDir > 0 ? "A–Z" : "Z–A")
    : (sortDir > 0 ? "lowest first" : "highest first");
  return `${label}, ${direction}`;
}

function renderBatchSummary() {
  if (!batchSummary) return;
  const { wanted, failures } = batchSummary;
  $("batchProgress").innerHTML =
    `${wanted} scanned, ranked by ${describeSort()}` +
    (failures ? ` · <span class="err">${failures} failed</span>` : "") +
    " · click any column to re-rank";
}

function sortCandidates() {
  if (!sortKey) return;
  const read = SORT_VALUES[sortKey];
  const scanColumn = SCAN_COLUMNS.has(sortKey);
  const known = (c) => {
    if (!scanColumn) return true;
    const scan = scans.get(c.spacer);
    return Boolean(scan) && !scan.failed;
  };

  candidates.sort((a, b) => {
    // A guide that was never scanned, or whose scan failed, has no value for
    // this column.  It sinks to the bottom either way round rather than
    // pretending to be the best or the worst.
    if (known(a) !== known(b)) return known(a) ? -1 : 1;
    if (!known(a)) return 0;

    const left = read(a), right = read(b);
    const order = TEXT_COLUMNS.has(sortKey)
      ? String(left).localeCompare(String(right))
      : (left < right ? -1 : left > right ? 1 : 0);
    return sortDir * order;
  });
}

function sortOn(key) {
  if (sortKey === key) sortDir = -sortDir;
  else { sortKey = key; sortDir = TEXT_COLUMNS.has(key) ? 1 : -1; }

  // Keep the selected guide selected across a re-order.
  const chosen = selected === null ? null : candidates[selected]?.spacer;
  sortCandidates();
  selected = chosen === null ? null
    : candidates.findIndex((c) => c.spacer === chosen);
  renderCandidates(candidates);
  drawCandidateTrack();
  renderBatchSummary();
}

function renderCandidates(rows) {
  $("candidatesBox").classList.remove("hidden");
  $("batchBtn").disabled = false;
  $("candCount").textContent = `top ${rows.length} of ${num(geneInfo?.n_candidates ?? rows.length)}`;

  // The genome-wide columns only appear once something has been scanned;
  // showing empty ones first would suggest the guides had been checked.
  const scanned = rows.some((candidate) => scans.has(candidate.spacer));

  const arrow = (key) => key === sortKey
    ? ` <span class="arrow">${sortDir === -1 ? "▾" : "▴"}</span>` : "";
  const column = (key, label, extra = "") => {
    const sortState = key === sortKey
      ? (sortDir === -1 ? "descending" : "ascending") : null;
    return `<th class="sortable${extra}" data-sort="${key}" scope="col"
                 tabindex="0" role="button"
                 ${sortState ? `aria-sort="${sortState}"` : ""}
                 title="Sort by ${esc(SORT_LABELS[key] || label)}">${label}${arrow(key)}</th>`;
  };

  const header = `<thead><tr>
      ${column("spacer", "spacer")}${column("pam", "PAM")}${column("strand", "strand")}
      ${column("cut_site", "cut site", " num")}${column("gc", "GC", " num")}
      ${column("gene", "gene%", " num")}${column("score", "rule score")}${scanned ? `
      ${column("specificity", "specificity")}${column("offTargets", "off-targets", " num")}
      ${column("worstCfd", "worst CFD", " num")}${column("worstModel", "worst model", " num")}` : ""}
      <th scope="col">flags</th><th scope="col"><span class="sr-only">Actions</span></th>
    </tr></thead>`;

  const body = rows.map((candidate, index) => {
    const scan = scans.get(candidate.spacer);
    // A failed scan must read as "not known", not as "nothing found": a zero
    // in the off-target column would be the most dangerous thing on the page.
    const unknown = `<td>—</td><td class="num">—</td>
                     <td class="num">—</td><td class="num">—</td>`;

    let genomeColumns = "";
    if (scanned) {
      if (!scan || scan.failed) {
        genomeColumns = unknown;
      } else {
        const state = specificityState(scan.specificity);
        genomeColumns = `
          <td>
            <div class="meter-row" title="${esc(state.word)}">
              <span class="meter-value">${scan.specificity === null ? "—" : scan.specificity.toFixed(1)}</span>
              <div class="meter" data-state="${state.key || ""}" role="img"
                   aria-label="MIT specificity ${scan.specificity ?? "unknown"} of 100, ${esc(state.word)}">
                <i style="width:${Math.max(2, scan.specificity ?? 0)}%"></i>
              </div>
            </div>
          </td>
          <td class="num">${num(scan.offTargets)}</td>
          <td class="num">${scan.offTargets ? scan.worstCfd.toFixed(3) : "—"}</td>
          <td class="num">${scan.worstModel === null ? "—" : scan.worstModel.toFixed(3)}</td>`;
      }
    }

    // Everything the scan learned that the rule-based filter could not know.
    const flags = candidate.warnings.map((w) => ({ kind: "warning", text: w }));
    if (scan && scan.duplicates > 1) {
      flags.push({ kind: "critical", text: `${scan.duplicates} perfect matches` });
    }
    if (scan && scan.failed) flags.push({ kind: "info", text: "scan failed" });

    return `
    <tr class="pick${index === selected ? " on" : ""}" data-i="${index}">
      <td class="seq">${esc(candidate.spacer)}</td>
      <td class="seq pam">${esc(candidate.pam)}</td>
      <td><span class="strand">${esc(candidate.strand)}</span></td>
      <td class="num">${num(candidate.cut_site)}</td>
      <td class="num">${(candidate.gc_content * 100).toFixed(0)}%</td>
      <td class="num">${(candidate.gene_fraction * 100).toFixed(0)}%</td>
      <td>
        <div class="meter-row">
          <span class="meter-value">${candidate.rule_score.toFixed(2)}</span>
          <div class="meter" role="img"
               aria-label="Sequence rule score ${candidate.rule_score.toFixed(2)} of 1">
            <i style="width:${Math.max(2, candidate.rule_score * 100)}%"></i>
          </div>
        </div>
      </td>
      ${genomeColumns}
      <td>${flags.map((f) =>
        `<span class="chip" data-kind="${f.kind}">${esc(f.text)}</span>`).join("")}</td>
      <td><button class="btn btn-ghost btn-sm" data-run="${index}"
                  title="Scan this guide against the index">Scan</button></td>
    </tr>`;
  }).join("");

  const table = $("candidates");
  table.innerHTML = `<caption class="sr-only">Candidate protospacers, ranked by ${describeSort()}</caption>`
    + header + "<tbody>" + body + "</tbody>";

  table.querySelectorAll("th.sortable").forEach((cell) => {
    const run = () => sortOn(cell.dataset.sort);
    cell.addEventListener("click", run);
    cell.addEventListener("keydown", (event) => {
      if (event.key === "Enter" || event.key === " ") { event.preventDefault(); run(); }
    });
  });

  table.querySelectorAll("tr.pick").forEach((row) => {
    row.addEventListener("click", (event) => {
      const index = Number(row.dataset.i);
      select(index);
      const scan = scans.get(candidates[index].spacer);
      if (scan && scan.result) {
        // Already scanned in a batch: show it rather than asking again.
        $("offBox").classList.remove("hidden");
        renderOffTargets(scan.result, candidates[index]);
      } else if (event.target.dataset.run !== undefined) {
        scanOffTargets(index);
      }
    });
  });
}

function select(index) {
  selected = index;
  document.querySelectorAll("#candidates tr.pick")
    .forEach((row) => row.classList.toggle("on", Number(row.dataset.i) === index));
  const candidate = candidates[index];
  browserSelect(candidate);
  // Frame the guide closely enough that the sequence track turns on, so
  // picking a guide answers "where does it sit, and on what bases".
  browserGoTo(candidate.start - 45, candidate.end + 45);
}

/* ------------------------------------------------------------- browser */

/* The browser is drawn by browser.js from this project's own data.  It used
   to be IGV.js against a remote hg38 reference, which hangs indefinitely when
   any of the three hosts it pulls from is slow, and whose coordinates mean
   nothing on the toy index. */

function showBrowser(data) {
  browserOpenGene(data);
}

function drawCandidateTrack() {
  if (!candidates.length) return;
  browserSelect(selected === null ? null : candidates[selected]);
}

function drawOffTargetTrack(hits) {
  browserShowScan(lastCandidate || (selected === null ? null : candidates[selected]), hits);
}

/* The browser hands a spacer back when one of its guides is clicked. */
window.selectBySpacer = (spacer) => {
  const index = candidates.findIndex((c) => c.spacer === spacer);
  if (index < 0) return;
  select(index);
  const row = document.querySelector(`#candidates tr.pick[data-i="${index}"]`);
  if (row) row.scrollIntoView({ block: "nearest" });
  const scan = scans.get(spacer);
  if (scan && scan.result) {
    $("offBox").classList.remove("hidden");
    renderOffTargets(scan.result, candidates[index]);
  }
};

// --------------------------------------------------------------- off-target

async function scanOffTargets(index) {
  const candidate = candidates[index];
  clearInterval(pollTimer);

  $("offBox").classList.remove("hidden");
  $("offSummary").innerHTML = `
    <p class="note" style="margin:0">
      <span class="spin"></span> Queuing a scan for
      <span class="mono">${esc(candidate.spacer)}</span> at up to ${MAX_MISMATCH} substitutions…
    </p>`;
  $("offTargets").innerHTML = "";
  $("offTableCount").textContent = "";
  // Every panel below describes one specific guide.  Leaving the previous
  // guide's chart on screen while the next scan runs would attribute it to the
  // wrong guide, which is worse than showing nothing.
  ["scanTiles", "attentionBox", "riskMapBox", "mismatchBox", "explorerBox", "alignBox"]
    .forEach((id) => $(id).classList.add("hidden"));
  $("scanNotes").innerHTML = "";
  lastResult = null;
  lastCandidate = null;
  $("csvBtn").disabled = true;
  $("offBox").scrollIntoView({ behavior: "smooth", block: "nearest" });

  try {
    const response = await fetch(`${API}/search`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ query: candidate.spacer, max_mismatch: MAX_MISMATCH }),
    });
    const job = await readJson(response);
    poll(job.job_id, candidate);
  } catch (error) {
    $("offSummary").innerHTML =
      `<p class="err" style="margin:0">${glyph("critical", 14)} ${esc(error.message || error)}</p>`;
  }
}

/* A guide scanned on its own, with no gene behind it.  Its coordinates are
   unknown until the scan comes back and reports an exact match, so they start
   empty rather than fabricated. */
function directCandidate(spacer) {
  return {
    spacer, pam: "—", strand: "?", chrom: "—", cut_site: null,
    gc_content: [...spacer].filter((b) => b === "G" || b === "C").length / spacer.length,
    gene_fraction: 0, rule_score: null, warnings: [], direct: true,
  };
}

async function scanDirect(event) {
  if (event) event.preventDefault();
  const raw = $("directSeq").value.trim().toUpperCase();
  const message = $("directMsg");

  if (!/^[ACGT]{20}$/.test(raw)) {
    message.innerHTML = `${glyph("critical", 14)} <span class="err">` +
      `Enter exactly 20 bases using A, C, G and T — got ${raw.length}.</span>`;
    return;
  }

  clearInterval(pollTimer);
  $("directBtn").disabled = true;
  message.innerHTML = `<span class="spin"></span> Queuing a scan for ` +
    `<span class="mono">${esc(raw)}</span>…`;

  const candidate = directCandidate(raw);
  $("offBox").classList.remove("hidden");
  $("emptyState").classList.add("hidden");
  ["scanTiles", "attentionBox", "riskMapBox", "mismatchBox", "explorerBox", "alignBox"]
    .forEach((id) => $(id).classList.add("hidden"));
  $("scanNotes").innerHTML = "";
  $("offTargets").innerHTML = "";
  lastResult = null;
  lastCandidate = null;
  $("csvBtn").disabled = true;

  try {
    const response = await fetch(`${API}/search`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ query: raw, max_mismatch: MAX_MISMATCH }),
    });
    const job = await readJson(response);
    message.textContent = "";
    poll(job.job_id, candidate);
  } catch (error) {
    message.innerHTML =
      `${glyph("critical", 14)} <span class="err">${esc(error.message || error)}</span>`;
  } finally {
    $("directBtn").disabled = false;
  }
}

// ----------------------------------------------------------- batch scanning

// The rule-based score ranks guides on sequence alone.  What actually decides
// whether a guide is usable is where else in the genome it binds, and that is
// only knowable after a scan.  Scanning the whole shortlist at once, then
// re-ranking by measured specificity, is the question the tool exists to
// answer: "which guide for this gene is safest?"

const BATCH_POLL_MS = 1500;
const BATCH_DEADLINE_MS = 10 * 60 * 1000;

function awaitJob(jobId) {
  const deadline = Date.now() + BATCH_DEADLINE_MS;
  return new Promise((resolve) => {
    const tick = async () => {
      if (Date.now() > deadline) {
        resolve({ ok: false, error: "timed out" });
        return;
      }
      let status;
      try {
        status = await readJson(await fetch(`${API}/jobs/${jobId}`));
      } catch (error) {
        setTimeout(tick, BATCH_POLL_MS);   // transient; try again
        return;
      }
      if (status.status === "DONE") resolve({ ok: true, result: status.result });
      else if (status.status === "FAILED") resolve({ ok: false, error: status.error });
      else setTimeout(tick, BATCH_POLL_MS);
    };
    tick();
  });
}

function summariseScan(result) {
  const hits = result.hits || [];
  const offTargets = hits.filter((hit) => hit.mismatches > 0);
  const modelled = offTargets.filter((hit) => hit.model_score !== undefined);
  return {
    specificity: result.scoring?.mit_guide_specificity ?? null,
    offTargets: offTargets.length,
    // More than one exact match means the guide cuts somewhere else as
    // cleanly as it cuts the target.  No score expresses that; it is a
    // disqualification.
    duplicates: hits.length - offTargets.length,
    worstCfd: offTargets.length ? Math.max(...offTargets.map((h) => h.cfd_score ?? 0)) : 0,
    worstModel: modelled.length ? Math.max(...modelled.map((h) => h.model_score)) : null,
    failed: false,
    result,
  };
}

async function scanBatch() {
  if (batchRunning || !candidates.length) return;
  const wanted = Math.min(Number($("batchN").value), candidates.length);
  const shortlist = candidates.slice(0, wanted);

  batchRunning = true;
  $("batchBtn").disabled = true;
  batchSummary = null;      // a stale summary must not survive a new batch
  $("batchProgress").innerHTML =
    `<span class="spin"></span> submitting ${wanted} guides…`;

  try {
    const response = await fetch(`${API}/search/batch`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        queries: shortlist.map((c) => ({ query: c.spacer, max_mismatch: MAX_MISMATCH })),
      }),
    });
    const jobs = await readJson(response);

    let finished = 0;
    const started = Date.now();
    const report = () => {
      const seconds = ((Date.now() - started) / 1000).toFixed(0);
      $("batchProgress").innerHTML =
        `<span class="spin"></span> ${finished} / ${wanted} scanned · ${seconds}s`;
    };
    report();

    await Promise.all(jobs.map(async (job, i) => {
      const outcome = await awaitJob(job.job_id);
      scans.set(shortlist[i].spacer, outcome.ok
        ? summariseScan(outcome.result)
        : { specificity: null, offTargets: 0, duplicates: 0, worstCfd: 0,
            worstModel: null, failed: true, result: null });
      finished += 1;
      report();
    }));

    const failures = [...scans.values()].filter((scan) => scan.failed).length;
    batchSummary = { wanted, failures };

    // Re-rank by what was measured rather than by the sequence rule.  sortOn()
    // writes the summary line, so it states this ranking and every later one.
    sortKey = null;           // so sortOn() does not read this as a toggle
    sortOn("specificity");
  } catch (error) {
    batchSummary = null;        // the error line stands until the next batch
    $("batchProgress").innerHTML =
      `${glyph("critical", 13)} <span class="err">${esc(error.message || error)}</span>`;
  } finally {
    batchRunning = false;
    $("batchBtn").disabled = false;
  }
}

function poll(jobId, candidate) {
  const started = Date.now();
  pollTimer = setInterval(async () => {
    let status;
    try {
      status = await readJson(await fetch(`${API}/jobs/${jobId}`));
    } catch (error) {
      return; // transient; the next tick retries
    }
    const seconds = ((Date.now() - started) / 1000).toFixed(0);

    if (status.status === "DONE") {
      clearInterval(pollTimer);
      renderOffTargets(status.result, candidate);
    } else if (status.status === "FAILED") {
      clearInterval(pollTimer);
      $("offSummary").innerHTML =
        `<p class="err" style="margin:0">${glyph("critical", 14)} Scan failed: ${esc(status.error || "")}</p>`;
    } else {
      $("offSummary").innerHTML = `
        <p class="note" style="margin:0">
          <span class="spin"></span> ${esc(status.status.toLowerCase())} ·
          <span class="mono">${esc(candidate.spacer)}</span> · ${seconds}s
        </p>`;
    }
  }, 700);
}

// Colour the mismatching bases rather than printing a row of pipes: the
// position of a mismatch is what decides how dangerous it is, and a wall of
// identical characters hides it.
function alignmentHtml(alignment, target) {
  if (!alignment) return "";
  return [...alignment].map((mark, i) =>
    `<span class="${mark === "X" ? "mism" : "match"}" data-col="${i}"
      >${esc(target[i] || "")}</span>`
  ).join("");
}

// ------------------------------------------------- chart: mismatch spectrum

/* Counts over an ordered set of tiers (1 to 4 substitutions), so the form is
   a column chart and the colour is the validated one-hue ordinal ramp: the
   closest tier takes the darkest step, because closeness is what makes a site
   dangerous. */
function drawMismatchChart(offTargets) {
  const box = $("mismatchBox");
  if (!offTargets.length) { box.classList.add("hidden"); return; }
  box.classList.remove("hidden");

  const tiers = Array.from({ length: MAX_MISMATCH }, (_, i) => i + 1);
  const counts = tiers.map((tier) =>
    offTargets.filter((hit) => hit.mismatches === tier).length);
  const worst = tiers.map((tier) => {
    const band = offTargets.filter((hit) => hit.mismatches === tier);
    return band.length ? Math.max(...band.map((hit) => hit.cfd_score ?? 0)) : null;
  });
  const peak = Math.max(...counts, 1);

  const width = 420, height = 190;
  const padLeft = 38, padRight = 10, padTop = 10, axisBand = 40;
  const plotWidth = width - padLeft - padRight;
  const plotHeight = height - padTop - axisBand;
  const baseline = padTop + plotHeight;
  const band = plotWidth / tiers.length;
  // Capped at 24px, and the band's leftover is deliberately left as air.
  const barWidth = Math.min(24, band - 14);

  const ticks = niceTicks(peak, { minStep: 1 });
  const scale = (value) => plotHeight * (value / ticks[ticks.length - 1]);

  const grid = ticks.map((tick) => {
    const y = baseline - scale(tick);
    return `<line x1="${padLeft}" x2="${width - padRight}" y1="${y}" y2="${y}"
                  stroke="${tick === 0 ? "var(--axis)" : "var(--grid)"}" stroke-width="1"/>
            <text x="${padLeft - 8}" y="${y + 3.5}" text-anchor="end" font-size="10"
                  fill="var(--ink-2)" style="font-variant-numeric:tabular-nums">${tick}</text>`;
  }).join("");

  const bars = tiers.map((tier, i) => {
    const x = padLeft + i * band + (band - barWidth) / 2;
    const barHeight = scale(counts[i]);
    const y = baseline - barHeight;
    const severity = worst[i] === null ? null : severityOf(worst[i]);
    const label = `<b>${counts[i]} site${counts[i] === 1 ? "" : "s"}</b> at ${tier} ` +
      `substitution${tier === 1 ? "" : "s"}` +
      (severity ? `<div class="tip-sub">worst CFD ${worst[i].toFixed(3)} · ${severity.word} predicted activity</div>` : "");
    // The hit area covers the whole band, so a 3-pixel bar is still hoverable.
    const hit = `<rect x="${padLeft + i * band}" y="${padTop}" width="${band}"
                   height="${plotHeight}" fill="transparent" tabindex="0"
                   role="img" aria-label="${esc(counts[i] + " off-target sites at " + tier + " substitutions")}"
                   data-tip="${esc(label)}"/>`;
    const bar = counts[i] === 0 ? "" :
      `<path d="${columnPath(x, y, barWidth, barHeight)}" fill="var(--ord-${tier})"/>`;
    const cap = counts[i] === 0 ? "" :
      `<text x="${x + barWidth / 2}" y="${y - 6}" text-anchor="middle" font-size="10.5"
             fill="var(--ink)" style="font-variant-numeric:tabular-nums">${counts[i]}</text>`;
    return `${bar}${cap}
      <text x="${padLeft + i * band + band / 2}" y="${baseline + 16}" text-anchor="middle"
            font-size="11" fill="var(--ink-2)">${tier}</text>
      ${hit}`;
  }).join("");

  $("mismatchChart").innerHTML = `
    <svg viewBox="0 0 ${width} ${height}" role="group"
         aria-label="Off-target site count by number of substitutions">
      ${grid}${bars}
      <text x="${padLeft + plotWidth / 2}" y="${height - 6}" text-anchor="middle"
            font-size="10.5" fill="var(--ink-3)">substitutions from the guide</text>
    </svg>`;
  wireTips($("mismatchChart"));

  const closest = tiers.find((tier, i) => counts[i] > 0);
  $("mismatchNote").textContent = closest
    ? `Closest match sits ${closest} substitution${closest === 1 ? "" : "s"} from the guide. ` +
      `The closer the tier, the stronger its column colour.`
    : "";

  $("mismatchTable").innerHTML = `
    <thead><tr><th scope="col">substitutions</th><th scope="col" class="num">sites</th>
      <th scope="col" class="num">worst CFD</th><th scope="col">predicted activity</th></tr></thead>
    <tbody>${tiers.map((tier, i) => {
      const severity = worst[i] === null ? null : severityOf(worst[i]);
      return `<tr><td>${tier}</td><td class="num">${counts[i]}</td>
        <td class="num">${worst[i] === null ? "—" : worst[i].toFixed(4)}</td>
        <td>${severity ? `${glyph(severity.key, 12)} ${severity.word}` : "—"}</td></tr>`;
    }).join("")}</tbody>`;
}

// ------------------------------------------------------- chart: attention

// The model's attention, averaged over this guide's off-targets.  It is the
// only view of what the network used, and the expected shape -- rising
// toward the PAM-proximal end -- is a claim a reader can check.
function drawAttention(hits) {
  const withAttention = hits.filter((hit) => Array.isArray(hit.attention));
  const box = $("attentionBox");
  if (!withAttention.length) {
    box.classList.add("hidden");
    return;
  }
  const length = withAttention[0].attention.length;
  const mean = Array.from({ length }, (_, i) =>
    withAttention.reduce((sum, hit) => sum + hit.attention[i], 0) / withAttention.length);
  const peak = Math.max(...mean);

  // How many of these sites are mismatched at each position.  Attention
  // usually tracks this, and saying so is more honest than asserting a fixed
  // PAM-proximal shape: that tendency holds on average over the test set, not
  // for any one guide.
  const mismatchCount = Array.from({ length }, (_, i) =>
    withAttention.filter((hit) => (hit.alignment || "")[i] === "X").length);
  const mismatched = mismatchCount.filter(Boolean).length;

  const width = 420, height = 190;
  const padLeft = 34, padRight = 10, padTop = 14, axisBand = 46;
  const plotWidth = width - padLeft - padRight;
  const plotHeight = height - padTop - axisBand;
  const baseline = padTop + plotHeight;
  const band = plotWidth / length;
  const barWidth = Math.min(24, Math.max(3, band - 3));   // 2px of surface gap

  // One quantitative series, so one colour: the bar's own length already
  // carries the magnitude and a ramp would spend the hue channel on it twice.
  const bars = mean.map((value, i) => {
    const barHeight = (value / peak) * plotHeight;
    const x = padLeft + i * band + (band - barWidth) / 2;
    const y = baseline - barHeight;
    const marks = mismatchCount[i];
    const label = `<b>position ${i + 1}</b><div class="tip-sub">mean attention ${value.toFixed(4)}` +
      (marks ? ` · mismatched in ${marks} of ${withAttention.length} site${withAttention.length === 1 ? "" : "s"}` : "") +
      `</div>`;
    return `
      <path d="${columnPath(x, y, barWidth, barHeight, 3)}" fill="var(--series-1)"/>
      ${marks ? `<rect x="${x}" y="${baseline + 5}" width="${barWidth}" height="3" rx="1.5"
                   fill="var(--critical)" opacity="${(0.4 + 0.6 * marks / withAttention.length).toFixed(2)}"/>` : ""}
      <rect class="chart-hit" x="${padLeft + i * band}" y="${padTop}" width="${band}"
            height="${plotHeight + 12}" data-pos="${i}" tabindex="0" role="button"
            aria-label="${esc(`Position ${i + 1}: mean attention ${value.toFixed(4)}${marks ? `, mismatched in ${marks} of ${withAttention.length} sites` : ""}`)}"
            data-tip="${esc(label)}"/>`;
  }).join("");

  box.classList.remove("hidden");
  $("attentionNote").innerHTML = withAttention.length === 1
    ? `Attention weights for this guide's single off-target site. The ticks mark the
       ${mismatched} mismatched position${mismatched === 1 ? "" : "s"}; the model
       generally weights these most heavily, so the peaks should sit near them.`
    : `Mean attention weight across this guide's ${withAttention.length} off-target
       sites. Ticks mark positions that are mismatched in at least one of them, shaded
       by how many. Across the test set as a whole the model leans toward PAM-proximal
       positions, matching seed-region biology, but for any single guide the weights
       follow where that guide's mismatches actually fall.`;

  $("attention").innerHTML = `
    <svg viewBox="0 0 ${width} ${height}" role="group"
         aria-label="Mean model attention weight by guide position">
      <line x1="${padLeft}" x2="${width - padRight}" y1="${padTop}" y2="${padTop}"
            stroke="var(--grid)" stroke-width="1"/>
      <text x="${padLeft - 8}" y="${padTop + 3.5}" text-anchor="end" font-size="10"
            fill="var(--ink-2)" style="font-variant-numeric:tabular-nums">${peak.toFixed(2)}</text>
      <line x1="${padLeft}" x2="${width - padRight}" y1="${baseline}" y2="${baseline}"
            stroke="var(--axis)" stroke-width="1"/>
      <text x="${padLeft - 8}" y="${baseline + 3.5}" text-anchor="end" font-size="10"
            fill="var(--ink-2)" style="font-variant-numeric:tabular-nums">0</text>
      ${bars}
      <text x="${padLeft}" y="${height - 8}" font-size="10.5" fill="var(--ink-3)">1 · 5′ end</text>
      <text x="${width - padRight}" y="${height - 8}" font-size="10.5" fill="var(--ink-3)"
            text-anchor="end">${length} · PAM-proximal</text>
    </svg>
    <div class="legend">
      <span class="legend-item"><i class="legend-swatch" style="background:var(--series-1)"></i>mean attention weight</span>
      <span class="legend-item"><i class="legend-swatch" data-mark="line" style="background:var(--critical)"></i>mismatched position</span>
    </div>`;
  wireTips($("attention"));

  $("attentionTable").innerHTML = `
    <thead><tr><th scope="col">position</th><th scope="col" class="num">mean attention</th>
      <th scope="col" class="num">sites mismatched here</th></tr></thead>
    <tbody>${mean.map((value, i) => `
      <tr><td>${i + 1}${i + 1 === length ? " (PAM-proximal)" : ""}</td>
        <td class="num">${value.toFixed(4)}</td>
        <td class="num">${mismatchCount[i]}</td></tr>`).join("")}</tbody>`;
}

// ------------------------------------------------------- chart: risk map

// GRCh38 primary assembly, in base pairs.  Hard-coded because the lanes have
// to be drawn to scale before any result arrives, and these do not change
// between releases of the same assembly.
const CHROM_LENGTHS = {
  "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555,
  "5": 181538259, "6": 170805979, "7": 159345973, "8": 145138636,
  "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309,
  "13": 114364328, "14": 107043718, "15": 101991189, "16": 90338345,
  "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
  "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
};
const CHROM_ORDER = Object.keys(CHROM_LENGTHS);
const bareChrom = (chrom) => String(chrom).replace(/^chr/i, "").toUpperCase();

// A guide's risk is not one number: three mismatches in a gene desert matter
// less than one in an exon elsewhere.  Showing where the matches fall, to
// scale, is the part a score cannot carry.
// What the index actually covers, as the worker declared it.  Returns null
// when nothing was declared, or when the declaration contradicts the hits --
// a wrong scope drawn confidently is worse than an unknown one.
function searchedScope(result, hits) {
  const declared = result.searched_contigs;
  if (!Array.isArray(declared) || !declared.length) return null;
  const scope = new Set(declared.map((name) => bareChrom(name)));
  const contradicted = hits.some((hit) => !scope.has(bareChrom(hit.chrom)));
  return contradicted ? null : scope;
}

function drawRiskMap(hits, result) {
  const box = $("riskMapBox");
  const usable = hits.filter((hit) => CHROM_LENGTHS[bareChrom(hit.chrom)]);
  if (!usable.length || result.assembly === "toy") {
    box.classList.add("hidden");
    return;
  }

  // A lane with no marks means one of two very different things: searched and
  // clean, or never searched at all.  The map has to tell them apart, or it
  // reads as a genome-wide clean bill of health for an index that may hold
  // one chromosome.
  const scope = searchedScope(result, usable);

  const longest = CHROM_LENGTHS["1"];
  const labelWidth = 30, width = 660, laneHeight = 17, markHeight = 11;
  const trackWidth = width - labelWidth - 26;
  const height = CHROM_ORDER.length * laneHeight + 8;

  const byChrom = new Map();
  for (const hit of usable) {
    const key = bareChrom(hit.chrom);
    if (!byChrom.has(key)) byChrom.set(key, []);
    byChrom.get(key).push(hit);
  }

  const lanes = CHROM_ORDER.map((chrom, row) => {
    const y = row * laneHeight + 4;
    const laneWidth = (CHROM_LENGTHS[chrom] / longest) * trackWidth;
    // On-target last, so it stays visible where it lands within a pixel of a
    // nearby off-target -- which is the common case, since the near-identical
    // sites tend to be in the same neighbourhood.
    const ordered = (byChrom.get(chrom) || [])
      .slice().sort((a, b) => (a.mismatches === 0) - (b.mismatches === 0));
    const marks = ordered.map((hit) => {
      const x = labelWidth + (hit.start / CHROM_LENGTHS[chrom]) * laneWidth;
      const onTarget = hit.mismatches === 0;
      const severity = severityOf(hit.cfd_score);
      const model = hit.model_score !== undefined
        ? ` · model ${hit.model_score.toFixed(3)}` : "";
      const label = onTarget
        ? `<b>on-target</b><div class="tip-sub">${esc(hit.chrom)}:${num(hit.start)}</div>`
        : `<b>${esc(hit.chrom)}:${num(hit.start)}</b><div class="tip-sub">${hit.mismatches} ` +
          `substitutions · CFD ${(hit.cfd_score ?? 0).toFixed(3)} · ${severity.word} predicted activity${model}</div>`;
      const aria = onTarget
        ? `On-target site at ${hit.chrom} position ${hit.start}`
        : `Off-target at ${hit.chrom} position ${hit.start}, ${hit.mismatches} substitutions, CFD ${(hit.cfd_score ?? 0).toFixed(3)}, ${severity.word} predicted activity`;
      // The on-target mark is identity, not state, so it takes categorical
      // slot 1 and a 2px surface ring to survive overlapping neighbours.
      if (onTarget) {
        return `<rect x="${(x - 2.5).toFixed(2)}" y="${y - 2}" width="5" height="${markHeight + 4}"
                  rx="2" fill="var(--series-1)" stroke="var(--surface)" stroke-width="2"
                  tabindex="0" role="img" aria-label="${esc(aria)}" data-tip="${esc(label)}"/>`;
      }
      return `<rect x="${(x - 1.5).toFixed(2)}" y="${y}" width="3" height="${markHeight}"
                rx="1.5" fill="${statusVar(severity.key)}"
                tabindex="0" role="img" aria-label="${esc(aria)}" data-tip="${esc(label)}"/>`;
    }).join("");
    // Two sites a few tens of kb apart share a pixel on a chromosome-wide
    // lane, so the mark count is not readable.  The tally says how many are
    // really there.
    const offTargets = ordered.filter((hit) => hit.mismatches > 0).length;
    const tally = offTargets
      ? `<text x="${labelWidth + laneWidth + 6}" y="${y + markHeight - 2}" font-size="9.5"
               fill="var(--ink-2)" style="font-variant-numeric:tabular-nums">${offTargets}</text>`
      : "";
    const searched = !scope || scope.has(chrom);
    return `
      <text x="${labelWidth - 7}" y="${y + markHeight - 2}" font-size="10"
            fill="var(--ink-2)" text-anchor="end"
            opacity="${searched ? 1 : 0.45}">${chrom}</text>
      <rect x="${labelWidth + 0.5}" y="${y + 3.5}" width="${laneWidth - 1}" height="${markHeight - 7}"
            rx="2" fill="${searched ? "var(--grid)" : "none"}"
            ${searched ? "" : 'stroke="var(--grid)" stroke-width="1"'}>
        ${searched ? "" : `<title>${chrom} is not in this index; it was not searched</title>`}
      </rect>
      ${marks}${tally}`;
  }).join("");

  const unsearched = scope
    ? CHROM_ORDER.filter((chrom) => !scope.has(chrom))
    : CHROM_ORDER;
  $("riskMapScope").innerHTML = !scope
    ? `<div class="callout" data-kind="critical">${glyph("critical", 15)}
         <p><strong>The searched scope was not declared.</strong> An empty lane here
         means no match was reported, not that the chromosome was searched and found
         clean. Set <code>CRISPR_INDEX_CONTIGS</code> to what the index covers and
         this map will say which chromosomes were actually looked at.</p></div>`
    : unsearched.length
      ? `<div class="callout">${glyph("warning", 15)}
           <p>Searched: ${[...scope].sort((a, b) => CHROM_ORDER.indexOf(a) - CHROM_ORDER.indexOf(b))
             .map((c) => "chr" + c).join(", ")}. The ${unsearched.length} faded lanes are
           not in this index and were <strong>not searched</strong>, so they are blank
           for want of looking, not for want of matches.</p></div>`
      : `<div class="callout" data-kind="info">${glyph("good", 15)}
           <p>Every chromosome in this assembly is in the index and was searched.</p></div>`;

  box.classList.remove("hidden");
  $("riskMap").innerHTML = `
    <svg viewBox="0 0 ${width} ${height}" role="group"
         aria-label="Matching sites placed on their chromosome, to scale">
      ${lanes}
    </svg>`;
  wireTips($("riskMap"));

  $("riskLegend").innerHTML = `
    <span class="legend-item"><i class="legend-swatch" style="background:var(--series-1)"></i>on-target site</span>
    ${SEVERITY.slice().reverse().map((band) => `
      <span class="legend-item">${glyph(band.key, 12)}${band.word} predicted activity</span>`).join("")}
    <span class="legend-item"><i class="legend-swatch" style="background:var(--grid)"></i>searched, to scale</span>
    <span class="legend-item"><i class="legend-swatch" style="background:none;box-shadow:inset 0 0 0 1px var(--grid)"></i>not in this index</span>`;

  const rows = usable.slice()
    .sort((a, b) => (b.cfd_score ?? 0) - (a.cfd_score ?? 0))
    .map((hit) => {
      const severity = severityOf(hit.cfd_score);
      return `<tr>
        <td class="mono">${esc(hit.chrom)}:${num(hit.start)}</td>
        <td class="num">${hit.mismatches}</td>
        <td class="num">${(hit.cfd_score ?? 0).toFixed(4)}</td>
        <td>${hit.mismatches === 0 ? "on-target" : `${glyph(severity.key, 12)} ${severity.word}`}</td>
      </tr>`;
    }).join("");
  $("riskTable").innerHTML = `
    <thead><tr><th scope="col">position</th><th scope="col" class="num">substitutions</th>
      <th scope="col" class="num">CFD</th><th scope="col">predicted activity</th></tr></thead>
    <tbody>${rows}</tbody>`;
}

/* The charts hold colour tokens that only resolve at paint time, so a theme
   change has to re-serialise them from the data that is still in hand. */
function redrawCharts() {
  if (!lastResult || !lastCandidate) return;
  const hits = lastResult.hits || [];
  const offTargets = hits.filter((hit) => hit.mismatches > 0);
  drawMismatchChart(offTargets);
  drawAttention(offTargets);
  drawRiskMap(hits, lastResult);
  wirePositions();
  paintFocus();
}

// ------------------------------------------------------------------- CSV

// One row per match, every column the scan produced.  Spreadsheets are where
// a result like this actually gets used, and retyping it by hand is how
// coordinates get corrupted.
function offTargetsCsv(result, candidate) {
  const hits = result.hits || [];
  const hasModel = hits.some((hit) => hit.model_score !== undefined);
  const columns = ["chrom", "start", "end", "strand", "target", "pam",
                   "mismatches", "alignment", "mit_score", "cfd_score"];
  if (hasModel) columns.push("model_score");

  const header = ["guide", "guide_pam", "guide_strand", "assembly",
                  "coordinate_system", ...columns];
  const quote = (value) => {
    const text = value === undefined || value === null ? "" : String(value);
    return /[",\n]/.test(text) ? '"' + text.replace(/"/g, '""') + '"' : text;
  };

  const rows = hits.map((hit) => [
    candidate.spacer, candidate.pam, candidate.strand,
    result.assembly, result.coordinate_system,
    ...columns.map((column) => hit[column]),
  ].map(quote).join(","));

  return [header.join(","), ...rows].join("\n");
}

function downloadCsv() {
  if (!lastResult || !lastCandidate) return;
  const blob = new Blob([offTargetsCsv(lastResult, lastCandidate)],
                        { type: "text/csv;charset=utf-8" });
  const url = URL.createObjectURL(blob);
  const link = document.createElement("a");
  link.href = url;
  link.download = `offtargets_${lastCandidate.spacer}.csv`;
  link.click();
  URL.revokeObjectURL(url);
}

// "GRCh38" is where people read how much was searched, and with a
// chr22 index it overstates it by a factor of thirty-five.
function scopeLabel(result) {
  const declared = result.searched_contigs;
  if (!Array.isArray(declared) || !declared.length) return "";
  const names = declared.map((c) => "chr" + bareChrom(c));
  return names.length > 4
    ? `${names.length} contigs searched`
    : `${names.join(", ")} searched`;
}

// ------------------------------------------------------------- result view

function renderOffTargets(result, candidate) {
  const allHits = result.hits || [];
  // A directly scanned spacer learns where it sits from its own exact match.
  // With no exact match in this index, the coordinates stay unknown.
  if (candidate.direct) {
    const exact = allHits.find((hit) => hit.mismatches === 0);
    if (exact) {
      candidate.pam = exact.pam;
      candidate.strand = exact.strand;
      candidate.chrom = exact.chrom;
      candidate.cut_site = exact.start;
    }
  }
  lastResult = result;
  lastCandidate = candidate;
  $("csvBtn").disabled = false;
  const hits = result.hits || [];
  const offTargets = hits.filter((hit) => hit.mismatches > 0);
  const duplicates = hits.length - offTargets.length;
  const specificity = result.scoring?.mit_guide_specificity ?? null;
  const state = specificityState(specificity);
  const worstCfd = offTargets.length
    ? Math.max(...offTargets.map((hit) => hit.cfd_score ?? 0)) : null;
  const modelled = offTargets.filter((hit) => hit.model_score !== undefined);
  const worstModel = modelled.length
    ? Math.max(...modelled.map((hit) => hit.model_score)) : null;

  // The guide itself, read as a sequence rather than as a table cell.
  const scope = scopeLabel(result);
  $("offSummary").innerHTML = `
    <div class="readout">
      <div>
        <div class="guide-strip">
          <div class="spacer-seq">${esc(candidate.spacer)}</div>
          <div class="pam-seq">${esc(candidate.pam)}</div>
        </div>
        <div class="ruler" style="max-width:420px">
          <span>5′ · position 1</span><span>PAM-proximal · 20</span>
        </div>
        <p class="note" style="margin:12px 0 0">
          ${candidate.cut_site === null
            ? "no exact match in this index, so the on-target position is unknown"
            : `${esc(candidate.strand)} strand · cut site ${esc(candidate.chrom)}:${num(candidate.cut_site)}`}
          · ${esc(result.assembly)}${scope ? ` (${esc(scope)})` : ""}
          · scored in ${esc(String(result.elapsed_s))}s
        </p>
        <p class="note-sm" style="margin:4px 0 0">
          scorers: ${(result.scoring?.models || []).map(esc).join(" · ") || "none reported"}
        </p>
      </div>
      <div style="min-width:170px">
        <div class="tile-label">MIT guide specificity</div>
        <div class="tile-value" style="font-size:34px;letter-spacing:-0.03em">
          ${specificity === null ? "—" : specificity}<span class="note-sm" style="font-size:14px"> / 100</span>
        </div>
        <div class="meter" data-state="${state.key || ""}" style="margin-top:8px"
             role="img" aria-label="MIT guide specificity ${specificity ?? "unknown"} of 100, ${esc(state.word)}">
          <i style="width:${Math.max(2, specificity ?? 0)}%"></i>
        </div>
        <div class="tile-foot" style="display:flex;align-items:center;gap:5px;margin-top:7px">
          ${glyph(state.key, 12)} ${esc(state.word)}
        </div>
      </div>
    </div>`;

  // Headline numbers, so the verdict does not have to be read out of a table.
  const worstSeverity = worstCfd === null ? null : severityOf(worstCfd);
  $("scanTiles").classList.remove("hidden");
  $("scanTiles").innerHTML = [
    ["Matching sites", num(result.n_hits),
      `${num(offTargets.length)} off-target · ${num(duplicates)} exact`],
    ["Closest off-target",
      offTargets.length ? num(Math.min(...offTargets.map((h) => h.mismatches))) : "none",
      offTargets.length
        ? `substitution${Math.min(...offTargets.map((h) => h.mismatches)) === 1 ? "" : "s"} from the guide`
        : `none within ${MAX_MISMATCH} substitutions`],
    ["Worst CFD", worstCfd === null ? "—" : worstCfd.toFixed(3),
      worstSeverity ? `${worstSeverity.word} predicted activity` : "no off-target site"],
    ["Worst model score", worstModel === null ? "—" : worstModel.toFixed(3),
      worstModel === null ? "model output unavailable" : "project CNN-BiLSTM, 0–1"],
  ].map(([label, value, foot]) => `
    <div class="tile">
      <div class="tile-label">${label}</div>
      <div class="tile-value">${value}</div>
      <div class="tile-foot">${foot}</div>
    </div>`).join("");

  // Anything that changes how the numbers above should be read.
  const notes = [];
  if (result.assembly === "toy") {
    notes.push(["critical", "critical",
      "Synthetic toy index. These coordinates and scores are not biological and must not be read as a result for a real genome."]);
  }
  if (duplicates > 1) {
    notes.push(["critical", "critical",
      `This guide has ${duplicates} perfect matches in the index. It cuts somewhere else exactly as cleanly as it cuts the target, which no score can offset.`]);
  }
  // The worker reports this inside `scoring`; the top-level read is only a
  // fallback in case that ever moves.
  const modelAvailable = result.scoring?.model_available ?? result.model_available;
  if (modelAvailable === false) {
    notes.push(["warning", "warning",
      "The model was unavailable for this scan, so only MIT and CFD are reported."]);
  }
  $("scanNotes").innerHTML = notes.length ? `<div style="margin-bottom:20px">${notes
    .map(([kind, icon, text]) =>
      `<div class="callout" data-kind="${kind === "critical" ? "critical" : ""}">${glyph(icon, 15)}<p>${esc(text)}</p></div>`)
    .join("")}</div>` : "";

  $("indexPill").classList.remove("hidden");
  $("indexText").textContent = `${result.assembly}${scope ? ` · ${scope}` : ""}`;

  $("offTableCount").textContent = offTargets.length
    ? `${num(offTargets.length)} site${offTargets.length === 1 ? "" : "s"}`
    : "";

  if (!offTargets.length) {
    $("offTargets").innerHTML = `
      <tbody><tr><td style="padding:22px 12px">
        <div class="callout" data-kind="info">${glyph("good", 15)}
          <p>No off-target site within ${MAX_MISMATCH} substitutions in the contigs this
             index holds. That is a statement about the searched scope, not the genome.</p>
        </div>
      </td></tr></tbody>`;
    drawOffTargetTrack([]);
    drawMismatchChart([]);
    drawAttention([]);
    drawRiskMap(hits, result);
    $("alignBox").classList.remove("hidden");
    renderGuideExplorer(candidate, []);
    return;
  }

  const hasModel = offTargets.some((hit) => hit.model_score !== undefined);

  const header = `<thead><tr>
      <th scope="col">position</th><th scope="col">strand</th>
      <th scope="col">site (mismatches marked)</th><th scope="col">PAM</th>
      <th scope="col" class="num">subs</th><th scope="col" class="num">MIT</th>
      <th scope="col" class="num">CFD</th>
      ${hasModel ? '<th scope="col" class="num">model</th>' : ""}
      <th scope="col">predicted activity</th>
      <th scope="col"><span class="sr-only">Show in the browser</span></th>
    </tr></thead>`;

  const body = offTargets.slice()
    .sort((a, b) => (b.cfd_score ?? 0) - (a.cfd_score ?? 0))
    .map((hit) => {
      const severity = severityOf(hit.cfd_score);
      return `
      <tr>
        <td class="mono">${esc(hit.chrom)}:${num(hit.start)}</td>
        <td><span class="strand">${esc(hit.strand)}</span></td>
        <td class="seq">${alignmentHtml(hit.alignment, hit.target)}</td>
        <td class="seq pam">${esc(hit.pam)}</td>
        <td class="num">${hit.mismatches}</td>
        <td class="num">${(hit.mit_score ?? 0).toFixed(3)}</td>
        <td class="num">${(hit.cfd_score ?? 0).toFixed(4)}</td>
        ${hasModel
          ? `<td class="num" style="font-weight:600">${hit.model_score.toFixed(4)}</td>`
          : ""}
        <td><span style="display:inline-flex;align-items:center;gap:5px">
          ${glyph(severity.key, 12)}${severity.word}</span></td>
        <td><button class="btn btn-ghost btn-sm" data-show="${hit.start}"
                    data-chrom="${esc(String(hit.chrom))}"
                    title="Show this site in the genome browser">View</button></td>
      </tr>`;
    }).join("");

  $("offTargets").innerHTML = header + "<tbody>" + body + "</tbody>";
  $("offTargets").querySelectorAll("[data-show]").forEach((button) => {
    button.addEventListener("click", () => {
      const hit = hits.find((h) => h.start === Number(button.dataset.show)
        && String(h.chrom) === button.dataset.chrom);
      if (hit) browserGoToHit(hit, hits);
    });
  });
  drawMismatchChart(offTargets);
  drawAttention(offTargets);
  drawOffTargetTrack(hits);
  drawRiskMap(hits, result);
  $("alignBox").classList.remove("hidden");
  renderGuideExplorer(candidate, offTargets);
}

// ---------------------------------------------------------------- wiring

$("searchForm").addEventListener("submit", findGuides);
$("directForm").addEventListener("submit", scanDirect);
$("toySeq").addEventListener("click", () => {
  $("directSeq").value = $("toySeq").textContent.trim();
  scanDirect();
});
$("batchBtn").addEventListener("click", scanBatch);
$("csvBtn").addEventListener("click", downloadCsv);
$("themeBtn").addEventListener("click", toggleTheme);
document.querySelectorAll(".chip-btn[data-gene]").forEach((chip) => {
  chip.addEventListener("click", () => {
    $("gene").value = chip.dataset.gene;
    findGuides();
  });
});
window.addEventListener("scroll", hideTip, { passive: true });

wireVizControls();
wireBrowserControls();
// The focused position is echoed in every sequence cell of the off-target
// table, so the table and the explorer always agree on where you are looking.
onFocusChange((position) => {
  document.querySelectorAll("#offTargets [data-col]").forEach((cell) => {
    cell.classList.toggle("col-focus", Number(cell.dataset.col) === position);
  });
});

initTheme();
pollHealth();
setInterval(pollHealth, 30000);

const presentationButton = $("presentationBtn");
presentationButton.addEventListener("click", () => {
  const active = document.body.classList.toggle("presentation");
  presentationButton.setAttribute("aria-pressed", String(active));
  presentationButton.textContent = active ? "Exit presentation" : "Presentation view";
  if (active) presentationButton.closest("nav").scrollIntoView({ block: "start" });
});

/* A link that arrives already showing something: ?gene=HBB runs the design,
   ?spacer=ACGT... runs a direct scan.  Demonstrating this to a room is much
   easier from a bookmark than from a sequence of clicks. */
(function openFromLink() {
  const query = new URLSearchParams(location.search);
  const spacer = (query.get("spacer") || "").trim().toUpperCase();
  const gene = (query.get("gene") || "").trim();
  if (/^[ACGT]{20}$/.test(spacer)) {
    $("directBox").open = true;
    $("directSeq").value = spacer;
    scanDirect();
  } else if (gene) {
    $("gene").value = gene;
    findGuides();
  }
})();
