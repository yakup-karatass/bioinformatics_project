"use strict";
/* Presentation view.  Every number and sequence on these slides is read from
   the API's own response; the page invents nothing.  The only fixed text is
   the explanation of what each part of the system does. */

const API = "/api/v1/grna";
const LEN = 20;          // protospacer length
const SEED_FROM = 11;    // seed = positions 11..20, nearest the PAM
const DEFAULT_GUIDE = "GAGTCCGAGCAGAAGAAGAA";
const MAX_MISMATCH = 4;  // the most the engine supports

/* The two example stacks.  They are separate Docker stacks, each with its own
   index, on fixed ports (see the README).  Guides were chosen by scanning real
   candidates: the toy guide is planted in the synthetic genome; the human one
   is a NEFH guide (NEFH sits on chromosome 22) with one exact site and several
   near-matches on that chromosome. */
const STACKS = {
  toy: { port: "8000", name: "toy genome", guide: "GAGTCCGAGCAGAAGAAGAA" },
  human: { port: "8001", name: "human chromosome 22", guide: "CTCCTTCTCACTGCGTGAGG", gene: "NEFH" },
};
const thisStack = () =>
  Object.keys(STACKS).find((k) => STACKS[k].port === location.port) || null;
const stackURL = (key, path) =>
  `${location.protocol}//${location.hostname}:${STACKS[key].port}${path}`;

const $ = (selector, root = document) => root.querySelector(selector);
const $$ = (selector, root = document) => [...root.querySelectorAll(selector)];
const esc = (value) => String(value).replace(/[&<>"]/g,
  (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const fmt = (n) => Number(n).toLocaleString("en-US");
const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));
const PAIR = { A: "T", C: "G", G: "C", T: "A", N: "N" };
const complement = (seq) => [...seq].map((b) => PAIR[b] || "N").join("");
const contigLabel = (list) => !list || !list.length ? "an undeclared set of sequences"
  : list.map((c) => (/^(chr)?(\d+|X|Y|M)$/i.test(String(c)) ? `chromosome ${String(c).replace(/^chr/i, "")}` : String(c)))
      .join(" and ");
const isToy = (r) => Boolean(r && r.assembly === "toy");
const plural = (n, one, many) => `${n} ${n === 1 ? one : many}`;
const listOf = (items) => items.length < 2 ? items.join("")
  : `${items.slice(0, -1).join(", ")} and ${items[items.length - 1]}`;

const state = {
  guide: DEFAULT_GUIDE,
  result: null,
  hits: [],
  selected: 0,
  view: "side",
  slide: 0,
  cached: false,
};

/* --------------------------------------------------------------- the data */

async function search(guide) {
  const submit = await fetch(`${API}/search`, {
    method: "POST",
    headers: { "content-type": "application/json" },
    body: JSON.stringify({ query: guide, max_mismatch: MAX_MISMATCH }),
  });
  if (!submit.ok) {
    const detail = await submit.text();
    throw new Error(`The API refused the guide (${submit.status}). ${detail.slice(0, 160)}`);
  }
  const job = await submit.json();
  for (let attempt = 0; attempt < 240; attempt++) {
    const poll = await fetch(`${API}/jobs/${job.job_id}`);
    const body = await poll.json();
    if (body.status === "DONE") return { ...body, cached: Boolean(job.cached) };
    if (body.status === "FAILED") throw new Error("The search job failed on the worker.");
    await sleep(250);
  }
  throw new Error("The search did not finish in time.");
}

/* ---------------------------------------------------------- sequence parts */

const differences = (hit) =>
  new Set([...hit.alignment].flatMap((c, i) => (c === "X" ? [i] : [])));
const seedCount = (diff) => [...diff].filter((i) => i + 1 >= SEED_FROM).length;
const siteName = (hit) => `${hit.chrom}:${fmt(hit.start)}`;
const strandWord = (hit) => (hit.strand === "-" ? "reverse strand" : "forward strand");
const tile = (base, extra = "", style = "") =>
  `<span class="t b-${base}${extra}" style="${style}">${base}</span>`;

/* The double helix.  Each position is one rung whose two halves carry the two
   paired bases; the strands cross every 10.5 positions, the real pitch of
   B-DNA.  Positions line up with the tile grid because every position is
   exactly 100 units wide and the SVG spans the same 23 columns. */
function helixSVG(seq, diff = new Set()) {
  const n = seq.length, W = n * 100, H = 250, cy = H / 2, amp = 92;
  const turn = (2 * Math.PI) / 10.5, start = 0.9;
  const phase = (u) => u * turn + start;
  const colour = (b) => `var(--${"ACGT".includes(b) ? b : "N"})`;

  const back = [], front = [];
  const step = 0.1;
  for (let u = -0.5; u < n - 0.5 - 1e-9; u += step) {
    const a = phase(u), b = phase(u + step), mid = (a + b) / 2;
    for (const side of [1, -1]) {
      const depth = side * Math.cos(mid);              // +1 front, -1 back
      const seg = {
        x1: (u + 0.5) * 100, y1: cy + side * amp * Math.sin(a),
        x2: (u + step + 0.5) * 100, y2: cy + side * amp * Math.sin(b),
        width: 9 + 5 * depth, opacity: 0.45 + 0.55 * (depth + 1) / 2,
        stroke: side === 1 ? "var(--accent)" : "var(--strand2)",
      };
      (depth < 0 ? back : front).push(seg);
    }
  }
  const line = (s) => `<line x1="${s.x1.toFixed(1)}" y1="${s.y1.toFixed(1)}" x2="${s.x2.toFixed(1)}"
    y2="${s.y2.toFixed(1)}" stroke="${s.stroke}" stroke-width="${s.width.toFixed(1)}"
    stroke-linecap="round" opacity="${s.opacity.toFixed(2)}"/>`;

  const bands = [...diff].map((i) =>
    `<rect class="hx-miss" x="${i * 100 + 4}" y="2" width="92" height="${H - 4}" rx="16"/>`).join("");

  const rungs = [...seq].map((base, i) => {
    const x = i * 100 + 50, s = Math.sin(phase(i));
    const y1 = cy + amp * s, y2 = cy - amp * s, other = PAIR[base] || "N";
    const ring = diff.has(i) ? ` stroke="var(--miss)" stroke-width="5"` : "";
    const dim = i >= LEN ? ` opacity=".8"` : "";
    return `<g${dim}>
      <line x1="${x}" y1="${y1.toFixed(1)}" x2="${x}" y2="${cy}" stroke="${colour(base)}" stroke-width="11" stroke-linecap="round"/>
      <line x1="${x}" y1="${cy}" x2="${x}" y2="${y2.toFixed(1)}" stroke="${colour(other)}" stroke-width="11" stroke-linecap="round"/>
      <circle cx="${x}" cy="${y1.toFixed(1)}" r="14" fill="${colour(base)}"${ring}/>
      <circle cx="${x}" cy="${y2.toFixed(1)}" r="14" fill="${colour(other)}"/>
    </g>`;
  }).join("");

  return `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Double helix of ${n} base pairs">
    ${bands}${back.map(line).join("")}${rungs}${front.map(line).join("")}</svg>`;
}

/* One aligned block: top strand, middle (bonds or helix), bottom strand,
   position numbers, the seed bracket and the cut line.  Twenty guide positions
   plus the three PAM positions, all in equal columns. */
function alignHTML({ top, bottom, topLabel, midLabel, bottomLabel, helix, diff = new Set() }) {
  const col = (i) => i + 2;
  let html = `<div class="aln">`;
  html += `<span class="cutlbl">Cas9 cuts here</span><span class="pamlbl">PAM</span>`;
  html += `<span class="rl" style="grid-row:2">${topLabel}</span>`;
  html += `<span class="rl mid-label">${midLabel}</span>`;
  html += `<span class="rl" style="grid-row:4">${bottomLabel}</span>`;

  [...top].forEach((b, i) => {
    const extra = (i >= LEN ? " pam" : "") + (diff.has(i) ? " miss-ref" : "");
    html += tile(b, extra, `grid-row:2;grid-column:${col(i)}`);
  });
  [...bottom].forEach((b, i) => {
    const extra = (i >= LEN ? " pam" : "") + (diff.has(i) ? " miss" : "");
    html += tile(b, extra, `grid-row:4;grid-column:${col(i)}`);
  });

  if (helix) {
    html += `<div class="hx">${helix}</div>`;
  } else {
    [...top].forEach((b, i) => {
      if (diff.has(i)) html += `<b class="x" style="grid-column:${col(i)}" aria-label="differs">&#x2715;</b>`;
      else if (b !== "N") html += `<i class="bond" style="grid-column:${col(i)}"></i>`;
    });
  }

  for (let i = 0; i < LEN; i++) {
    const seed = i + 1 >= SEED_FROM ? " seed-n" : "";
    html += `<span class="num${seed}" style="grid-row:5;grid-column:${col(i)}">${i + 1}</span>`;
  }
  html += `<i class="seed" style="grid-row:6"></i>`;
  html += `<span class="seedlbl" style="grid-row:7">Seed: positions ${SEED_FROM} to ${LEN}, next to the PAM</span>`;
  html += `<i class="cut" style="grid-row:2 / 6"></i>`;
  return html + `</div>`;
}

/* ------------------------------------------------------------------ slides */

function renderIntro() {
  const guide = state.guide;
  $("#heroTiles").innerHTML = [...guide, ..."NGG"].map((b, i) =>
    tile(b, i >= LEN ? " pam" : "")).join("");
  $("#guideInput").value = guide;

  const r = state.result;
  if (!r) return;
  const exact = state.hits.filter((h) => h.mismatches === 0).length;
  const others = state.hits.length - exact;
  const seconds = r.elapsed_s !== undefined ? ` in ${r.elapsed_s} s` : "";
  $("#answerLine").textContent =
    `Found ${plural(state.hits.length, "site", "sites")}${seconds}: ` +
    `${exact} identical to the guide and ${others} with substitutions.`;
}

function renderIdea() {
  const g = state.guide;
  $("#ideaAln").innerHTML = alignHTML({
    top: g + "NGG", bottom: complement(g) + "NCC",
    topLabel: "Strand the guide matches", midLabel: "DNA double helix",
    bottomLabel: "Partner strand",
    helix: helixSVG(g + "NGG"),
  });
}

function renderPipeline() {
  const n = state.result ? state.result.max_mismatch : "up to a few";
  const stages = [
    ["This page", "Browser", "Sends the 20-letter guide to the API."],
    ["API", "FastAPI", "Checks the guide and answers at once with a job ID."],
    ["Queue", "Redis", "Holds the job until a worker is free."],
    ["Search", "Celery worker, C++ engine", `An FM-index finds every site within ${n} substitutions that has an NGG PAM, on both strands.`],
    ["Scoring", "MIT, CFD, CNN-BiLSTM", "Three scorers rate every site found."],
    ["Result", "JSON", "Sites, scores and alignments come back to this page."],
  ];
  $("#pipe").innerHTML = stages.map(([name, tech, text]) =>
    `<li><h3>${name}</h3><div class="tech">${tech}</div><p>${text}</p></li>`).join("");
}

async function playPipeline() {
  const boxes = $$("#pipe li");
  const button = $("#runBtn"), msg = $("#pipeMsg");
  button.disabled = true;
  boxes.forEach((b) => b.classList.remove("on", "now"));
  msg.textContent = "Sending the guide…";
  const request = search(state.guide).catch((e) => e);

  for (let i = 0; i < boxes.length; i++) {
    boxes[i].classList.add("on", "now");
    if (i > 0) boxes[i - 1].classList.remove("now");
    await sleep(550);
  }
  const outcome = await request;
  if (outcome instanceof Error) {
    boxes[boxes.length - 1].classList.remove("now");
    msg.textContent = outcome.message;
  } else {
    adopt(outcome);   // re-renders the boxes, so light them all again
    $$("#pipe li").forEach((b) => b.classList.add("on"));
    const cached = outcome.cached ? " The API reused a stored result for this guide." : "";
    msg.textContent = `Done. The search itself took ${outcome.result.elapsed_s} s.${cached}`;
  }
  button.disabled = false;
}

function renderFound() {
  const r = state.result;
  if (!r) return;
  $("#foundTitle").textContent =
    `The search found ${plural(state.hits.length, "matching site", "matching sites")}`;

  const by = r.hits_by_mismatch || {};
  const keys = Object.keys(by).sort((a, b) => a - b);
  $("#counts").innerHTML = keys.map((k) => {
    const label = k === "0" ? "identical to the guide"
      : `with ${plural(Number(k), "substitution", "substitutions")}`;
    return `<div class="count${k === "0" && by[k] > 1 ? " hot" : ""}"><b>${by[k]}</b><span>${label}</span></div>`;
  }).join("");

  const call = $("#foundCall");
  const exact = by["0"] || 0;
  call.hidden = exact < 2;
  if (exact >= 2) {
    call.textContent = `This guide has ${exact} perfect matches. It would cut at all of them, ` +
      `not only the one it was designed for. No score can offset that.`;
  }

  $("#foundRows").innerHTML = state.hits.map((h, i) => {
    const diff = differences(h);
    const strip = [...h.target].map((b, p) => tile(b, diff.has(p) ? " miss" : "")).join("")
      + `<i></i>` + [...h.pam].map((b) => tile(b, " pam")).join("");
    const what = h.mismatches === 0 ? "identical to the guide"
      : plural(h.mismatches, "substitution", "substitutions");
    return `<button type="button" class="row" data-i="${i}">
      <span class="where"><b>${esc(siteName(h))}</b><span>${strandWord(h)} · ${what}</span></span>
      <span class="strip" aria-label="Site sequence">${strip}</span>
      <span class="go">Compare &rarr;</span></button>`;
  }).join("");
  $$("#foundRows .row").forEach((row) => row.addEventListener("click", () => {
    choose(Number(row.dataset.i));
    go(slides().findIndex((s) => s.id === "s-compare"));
  }));
}

function renderCompare() {
  const hit = state.hits[state.selected];
  const box = $("#compareAln");
  if (!hit) { box.innerHTML = `<p class="empty">Waiting for the search…</p>`; return; }
  const diff = differences(hit);
  const site = hit.target + hit.pam;

  $("#siteChips").innerHTML = state.hits.map((h, i) =>
    `<button type="button" class="chip" data-i="${i}" aria-pressed="${i === state.selected}">
      ${esc(siteName(h))} ${h.strand === "-" ? "(&minus;)" : "(+)"}
      &middot; ${h.mismatches === 0 ? "identical" : plural(h.mismatches, "difference", "differences")}</button>`).join("");
  $$("#siteChips .chip").forEach((c) => c.addEventListener("click", () => choose(Number(c.dataset.i))));

  box.innerHTML = alignHTML({
    top: state.guide + "NGG", bottom: site, diff,
    topLabel: "Guide<br>what Cas9 looks for", midLabel: state.view === "helix" ? "Site as DNA" : "Match",
    bottomLabel: `Site in the genome<br>${esc(siteName(hit))}`,
    helix: state.view === "helix" ? helixSVG(site, diff) : null,
  });
  $("#viewSide").setAttribute("aria-pressed", state.view === "side");
  $("#viewHelix").setAttribute("aria-pressed", state.view === "helix");

  const inSeed = seedCount(diff);
  const where = hit.mismatches === 0
    ? `The site is identical to the guide, so Cas9 cuts here exactly as it does at the intended target.`
    : `${plural(hit.mismatches, "letter differs", "letters differ")} (position${diff.size === 1 ? "" : "s"} ${listOf([...diff].map((i) => i + 1))}). ` +
      `${inSeed === 0 ? "None is in the seed." : `${inSeed} of them ${inSeed === 1 ? "is" : "are"} in the seed.`}`;
  $("#facts").innerHTML = `
    <div class="fact${hit.mismatches ? " bad" : ""}"><small>Differences</small>
      <b>${hit.mismatches === 0 ? "None" : hit.mismatches}</b><span>${where}</span></div>
    <div class="fact"><small>Where</small><b>${esc(siteName(hit))}</b>
      <span>${strandWord(hit)}${hit.strand === "-" ? ", read as the guide reads it" : ""}. PAM ${esc(hit.pam)}.</span></div>
    <div class="fact"><small>Predicted activity at this site</small>
      <b>CFD ${hit.cfd_score.toFixed(3)}</b><span>MIT ${hit.mit_score.toFixed(2)} of 100${hit.model_score !== undefined ? ` · model ${hit.model_score.toFixed(3)}` : ""}</span></div>`;
}

function renderScores() {
  const r = state.result;
  if (!r) return;
  const hasModel = state.hits.some((h) => h.model_score !== undefined);
  $("#scoreLede").textContent = (r.scoring && r.scoring.note) ||
    "Higher means higher predicted activity at that site.";
  const rows = state.hits.map((h, i) => `
    <tr data-i="${i}" class="${i === state.selected ? "sel" : ""}">
      <td>${esc(siteName(h))} ${h.strand === "-" ? "(&minus;)" : "(+)"}</td>
      <td>${h.mismatches}</td><td>${h.mit_score.toFixed(2)}</td><td>${h.cfd_score.toFixed(3)}</td>
      ${hasModel ? `<td>${(h.model_score ?? 0).toFixed(3)}</td>` : ""}</tr>`).join("");
  $("#scoreTable").innerHTML = `<table class="scores">
    <thead><tr><th>Site</th><th>Differences</th>
      <th>MIT<small>0 to 100</small></th><th>CFD<small>0 to 1</small></th>
      ${hasModel ? "<th>CNN-BiLSTM model<small>0 to 1</small></th>" : ""}</tr></thead>
    <tbody>${rows}</tbody></table>`;
  $$("#scoreTable tbody tr").forEach((tr) => tr.addEventListener("click", () => choose(Number(tr.dataset.i))));

  const spec = r.scoring && r.scoring.mit_guide_specificity;
  $("#spec").innerHTML = spec === undefined ? "" :
    `Guide specificity (MIT): <b>${Number(spec).toFixed(1)}</b> out of 100. Higher means the guide has fewer risky look-alikes.`;
}

function renderIndex() {
  const r = state.result;
  const pill = $("#indexPill"), line = $("#indexLine");
  if (!r) return;
  const toy = isToy(r);
  const where = contigLabel(r.searched_contigs);
  pill.dataset.kind = toy ? "toy" : "human";
  $("#indexPillText").textContent = toy ? "Index: synthetic toy genome" : `Index: human ${where} only`;
  line.className = "index-line" + (toy ? "" : " human");
  line.textContent = toy
    ? `Searched here: a small synthetic genome (${where}). Its coordinates and scores are not biological, and real human genes find nothing in it.`
    : `Searched here: human ${where} only (GRCh38). Indexing the whole genome needs more than 100 GB of RAM, so a guide is checked against this chromosome and nothing else.`;
  const key = thisStack();
  $("#exToy").setAttribute("aria-pressed", key === "toy" && state.guide === STACKS.toy.guide);
  $("#exHuman").setAttribute("aria-pressed", key === "human" && state.guide === STACKS.human.guide);
}

function renderDiff() {
  const off = state.hits.filter((h) => h.mismatches > 0 && h.model_score !== undefined);
  $("#diffTitle").textContent = off.length
    ? "Same sites, two answers (the guide you just searched)"
    : "Run a search to see the two scores side by side.";
  if (!off.length) { $("#diffLive").innerHTML = ""; return; }
  const rank = (key) => {
    const order = [...off].sort((a, b) => b[key] - a[key]);
    return new Map(order.map((h, i) => [h, i + 1]));
  };
  const byCfd = rank("cfd_score"), byModel = rank("model_score");
  const rows = [...off].sort((a, b) => b.cfd_score - a.cfd_score).map((h) => {
    const split = Math.abs(byCfd.get(h) - byModel.get(h)) >= 2;
    return `<tr class="${split ? "split" : ""}"><td>${esc(siteName(h))}</td>
      <td>${h.cfd_score.toFixed(3)} <small>(#${byCfd.get(h)})</small></td>
      <td>${h.model_score.toFixed(3)} <small>(#${byModel.get(h)})</small></td></tr>`;
  }).join("");
  const cfd = off.map((h) => h.cfd_score), mod = off.map((h) => h.model_score);
  const span = (a) => `${Math.min(...a).toFixed(2)} to ${Math.max(...a).toFixed(2)}`;
  $("#diffLive").innerHTML = `<table class="live"><thead><tr><th>Off-target site</th><th>CFD (rank)</th><th>Model (rank)</th></tr></thead>
    <tbody>${rows}</tbody></table>
    <p class="note" style="margin-top:.5rem">Off-target sites only. CFD spans ${span(cfd)}; the model spans ${span(mod)}.
    Highlighted rows are ranked at least two places apart by the two scores.</p>`;
}

function renderEngine() {
  if (state.result) $("#engN").textContent = state.result.max_mismatch;
}

function renderLimits() {
  const r = state.result;
  const toy = isToy(r);
  const where = r ? contigLabel(r.searched_contigs) : "the loaded index";
  const groups = [
    ["What we searched", true, [
      toy ? `This page is on the synthetic toy genome (${where}). It is not biology.`
          : `This page is on human ${where} only.`,
      "Chromosome 22 is the largest real target a 16 GB computer can index: the whole human genome needs more than 100 GB of RAM.",
      "A guide is only clean where we looked. Off-targets on other chromosomes are not seen.",
      "The toy genome has planted answers, so it proves the search is correct, not that it works on real DNA.",
    ]],
    ["What the search can find", false, [
      "Only NGG PAMs (standard SpCas9), on both strands.",
      `Up to ${r ? r.max_mismatch : MAX_MISMATCH} substitutions, and no bulges (insertions or deletions).`,
      "So it reaches only 7.9% of CHANGE-seq and 56.0% of GUIDE-seq off-targets. Every score is blind to the rest.",
    ]],
    ["What the scores mean", false, [
      "They rank sites and guides. They are not probabilities and not a safety decision.",
      "The model is uncalibrated (trained on 47.5% positives, tested on 6.6%). CFD's PAM term is always 1.0 here.",
      "The three scorers agree only moderately on which guide is riskiest, so every column in the tool sorts.",
    ]],
    ["What the evidence supports", false, [
      "CFD and the model both beat MIT at ranking real off-targets.",
      "We cannot show that the model beats CFD: 58 test guides, overlap with training, intervals that include zero.",
      "Chromatin accessibility is linked to real off-targets but did not improve ranking.",
      "We ran no wet-lab experiment: evaluation uses published data. Results expire after 24 hours.",
    ]],
  ];
  $("#limGrid").innerHTML = groups.map(([title, hot, items]) =>
    `<div class="group${hot && !toy ? " hot" : ""}"><h3>${title}</h3><ul>${items.map((i) => `<li>${i}</li>`).join("")}</ul></div>`).join("");

  $("#openWorkbench").href = `/?spacer=${encodeURIComponent(state.guide)}`;
  const gene = $("#openGene"), key = thisStack();
  gene.hidden = !(key && STACKS[key].gene);
  if (!gene.hidden) {
    gene.href = `/?gene=${STACKS[key].gene}`;
    gene.textContent = `Design guides for ${STACKS[key].gene} (a chromosome 22 gene)`;
  }
}

/* --------------------------------------------------------------- the deck */

function adopt(job) {
  state.result = job.result;
  state.hits = job.result.hits || [];
  state.selected = Math.min(state.selected, Math.max(0, state.hits.length - 1));
  state.cached = job.cached;
  renderAll();
}

function renderAll() {
  renderIntro(); renderIdea(); renderPipeline();
  renderEngine(); renderIndex(); renderFound(); renderCompare(); renderScores(); renderDiff(); renderLimits();
}

function choose(index) {
  if (index < 0 || index >= state.hits.length) return;
  state.selected = index;
  renderCompare();
  renderScores();
}

const slides = () => $$("#deck .slide");
function go(index) {
  const all = slides();
  const target = all[Math.max(0, Math.min(all.length - 1, index))];
  target.scrollIntoView({ behavior: "auto", block: "start" });
}
function track() {
  const all = slides();
  const mid = window.innerHeight * 0.45;
  let current = 0;
  all.forEach((s, i) => { if (s.getBoundingClientRect().top <= mid) current = i; });
  state.slide = current;
  $("#where").textContent = `${current + 1} of ${all.length} · ${all[current].dataset.title}`;
  $("#prev").disabled = current === 0;
  $("#next").disabled = current === all.length - 1;
}

async function checkHealth() {
  const pill = $("#health");
  try {
    const r = await fetch("/readyz");
    const ok = r.ok;
    pill.dataset.state = ok ? "up" : "down";
    $("#healthText").textContent = ok ? "API and queue ready" : "API not ready";
  } catch {
    pill.dataset.state = "down";
    $("#healthText").textContent = "API not reachable";
  }
}

async function runGuide(guide) {
  state.guide = guide;
  $("#answerLine").textContent = "Searching…";
  renderIntro(); renderIdea();
  try {
    adopt(await search(guide));
  } catch (error) {
    $("#answerLine").textContent =
      `${error.message} Start the stack, then reload this page.`;
  }
}

/* Run an example.  Same stack: search in place.  The other stack lives on its
   own port, so open its copy of this page with the guide already set -- after
   checking that it is actually running, so a dead port never becomes a blank
   browser error in front of the class. */
async function runExample(key) {
  const target = STACKS[key], msg = $("#exMsg");
  msg.textContent = "";
  if (thisStack() === key) {
    $("#guideInput").value = target.guide;
    go(0);
    await runGuide(target.guide);
    return;
  }
  const url = stackURL(key, `/present.html?spacer=${target.guide}`);
  try {
    await fetch(stackURL(key, "/readyz"), { mode: "no-cors" });
  } catch {
    msg.textContent = key === "human"
      ? "The chromosome 22 stack is not running. Start it (see the README), then press this again."
      : "The toy stack is not running. Start it (see the README), then press this again.";
    return;
  }
  location.href = url;
}

function wire() {
  $("#exToy").addEventListener("click", () => runExample("toy"));
  $("#exHuman").addEventListener("click", () => runExample("human"));
  $("#prev").addEventListener("click", () => go(state.slide - 1));
  $("#next").addEventListener("click", () => go(state.slide + 1));
  window.addEventListener("scroll", track, { passive: true });
  window.addEventListener("resize", track);

  $("#viewSide").addEventListener("click", () => { state.view = "side"; renderCompare(); });
  $("#viewHelix").addEventListener("click", () => { state.view = "helix"; renderCompare(); });
  $("#runBtn").addEventListener("click", playPipeline);

  $("#themeBtn").addEventListener("click", () => {
    const root = document.documentElement;
    root.dataset.theme = root.dataset.theme === "light" ? "dark" : "light";
  });

  $("#guideForm").addEventListener("submit", (event) => {
    event.preventDefault();
    const guide = $("#guideInput").value.trim().toUpperCase();
    if (!/^[ACGT]{20}$/.test(guide)) {
      $("#formMsg").textContent = `Enter exactly 20 letters using A, C, G and T (got ${guide.length}).`;
      return;
    }
    $("#formMsg").textContent = "";
    runGuide(guide);
  });

  document.addEventListener("keydown", (event) => {
    if (event.target.matches("input, textarea")) return;
    const k = event.key;
    if (["ArrowDown", "ArrowRight", "PageDown", " "].includes(k)) { event.preventDefault(); go(state.slide + 1); }
    else if (["ArrowUp", "ArrowLeft", "PageUp"].includes(k)) { event.preventDefault(); go(state.slide - 1); }
    else if (k === "Home") go(0);
    else if (k === "End") go(slides().length - 1);
    else if (k === "]") choose(state.selected + 1);
    else if (k === "[") choose(state.selected - 1);
    else if (k.toLowerCase() === "v") { state.view = state.view === "side" ? "helix" : "side"; renderCompare(); }
  });
}

(async function start() {
  const query = new URLSearchParams(location.search);
  const guide = (query.get("spacer") || "").trim().toUpperCase();
  const own = thisStack();
  if (own) state.guide = STACKS[own].guide;       // each stack opens on its own example
  if (/^[ACGT]{20}$/.test(guide)) state.guide = guide;
  if (query.get("view") === "helix") state.view = "helix";
  if (query.get("theme") === "light") document.documentElement.dataset.theme = "light";
  if (query.has("site")) state.selected = Number(query.get("site")) || 0;

  wire();
  renderAll();
  track();
  checkHealth();
  setInterval(checkHealth, 30000);

  try {
    adopt(await search(state.guide));
  } catch (error) {
    $("#answerLine").textContent =
      `${error.message} Start the stack, then reload this page.`;
  }
  if (query.has("slide")) go(Number(query.get("slide")));
  track();
  if (query.has("run")) playPipeline();
})();
