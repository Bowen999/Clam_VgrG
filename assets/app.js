/* VgrG clam omics explorer: data in data/*.json (built by build_data.py). */
"use strict";

const GROUPS = ["Control", "VgrG", "Inhibitor"];
const GCOL = { Control: "#6b7280", VgrG: "#b2182b", Inhibitor: "#d08c1e" };
const GSYM = { Control: "circle", VgrG: "square", Inhibitor: "triangle-up" };
const UP = "#b2182b", DOWN = "#2166ac", NS = "#c5cad2";
const LAYERS = {
  rna:  { label: "Transcriptome", tissue: "Gill", color: "#2f6fb0", n: 3, noun: "genes", q: "FDR",
          unit: "log<sub>2</sub> CPM (TMM)", sig: (s) => s && s[2] < 0.05 && Math.abs(s[0]) >= 1.2 },
  prot: { label: "Proteome", tissue: "Hemocyte", color: "#1f9e8f", n: 3, noun: "proteins", q: "q",
          unit: "log<sub>2</sub> intensity", sig: (s) => s && s[2] < 0.1 },
  met:  { label: "Metabolome", tissue: "Hemocyte", color: "#7b5cc4", n: 6, noun: "metabolites", q: "q",
          unit: "log<sub>2</sub> intensity", sig: (s) => s && s[2] < 0.1 },
};
const FONT = { family: '-apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif', size: 12, color: "#1f2733" };
const CFG = { displaylogo: false, responsive: true,
              modeBarButtonsToRemove: ["lasso2d", "select2d", "autoScale2d", "toggleSpikelines"] };
const $ = (id) => document.getElementById(id);
const cache = {};
let pcaData = null, gsData = null;

/* ------------------------------------------------------------ data */
async function getJSON(url) {
  const r = await fetch(url);
  if (!r.ok) throw new Error(url + " " + r.status);
  return r.json();
}

function tidy(layer, raw) {
  return raw.rows.map((r) => {
    let o;
    if (layer === "rna") {
      const desc = r[1] && r[1] !== "--" && r[1] !== "nan" ? r[1] : "";
      o = { id: r[0], name: desc || r[0], sub: [r[0], r[2] ? "Swiss-Prot: " + r[2] : ""].filter(Boolean).join(" · "),
            values: r[3], vgrg: r[4], inhib: r[5], de: !!r[6] };
    } else if (layer === "prot") {
      o = { id: r[0], name: r[1], sub: `${r[0]} · ${r[2]} · ${r[3]} peptide${r[3] === 1 ? "" : "s"}`,
            values: r[4], vgrg: r[5], inhib: r[6], de: !!r[7] };
    } else {
      o = { id: r[0], name: r[1], sub: `${r[0]} · ${r[2]} · level ${r[3]} · ${r[4].replace("_", " ")}`,
            values: r[5], vgrg: r[6], inhib: r[7], de: !!r[8] };
    }
    o.key = (o.id + " " + o.name + " " + o.sub).toLowerCase();
    return o;
  });
}

async function layerData(layer) {
  if (!cache[layer]) {
    const raw = await getJSON(`data/${layer}.json`);
    const rows = tidy(layer, raw);
    cache[layer] = { rows, byId: new Map(rows.map((r) => [r.id, r])) };
  }
  return cache[layer];
}

/* ------------------------------------------------------------ formatting */
const fmtFC = (v) => (v == null ? "–" : (v > 0 ? "+" : "") + v.toFixed(2));
function fmtP(v) {
  if (v == null) return "–";
  if (v >= 0.001) return v.toPrecision(2).replace(/^0\.0*$/, "0");
  const [m, e] = v.toExponential(1).split("e");
  return `${m} × 10<sup>${Number(e)}</sup>`;
}
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

/* ------------------------------------------------------------ geometry */
function hull(pts) {
  const p = pts.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  const cross = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
  const lo = [], hi = [];
  for (const q of p) { while (lo.length >= 2 && cross(lo[lo.length - 2], lo[lo.length - 1], q) <= 0) lo.pop(); lo.push(q); }
  for (const q of p.slice().reverse()) { while (hi.length >= 2 && cross(hi[hi.length - 2], hi[hi.length - 1], q) <= 0) hi.pop(); hi.push(q); }
  return lo.slice(0, -1).concat(hi.slice(0, -1));
}
const hexA = (hex, a) => {
  const n = parseInt(hex.slice(1), 16);
  return `rgba(${n >> 16},${(n >> 8) & 255},${n & 255},${a})`;
};

/* ------------------------------------------------------------ overview */
function axis(title) {
  return { title: { text: title, font: { size: 12 } }, zeroline: false, gridcolor: "#eef1f5", linecolor: "#cfd6e0",
           ticks: "outside", tickcolor: "#cfd6e0", ticklen: 4, automargin: true };
}

function drawPCA(div, layer) {
  const d = pcaData[layer];
  const traces = [];
  for (const g of GROUPS) {
    const idx = d.group.map((x, i) => (x === g ? i : -1)).filter((i) => i >= 0);
    const pts = idx.map((i) => d.pc[i]);
    const h = hull(pts);
    traces.push({ x: h.map((q) => q[0]).concat(h[0][0]), y: h.map((q) => q[1]).concat(h[0][1]), mode: "lines",
                  fill: "toself", fillcolor: hexA(GCOL[g], 0.12), line: { color: hexA(GCOL[g], 0.7), width: 1 },
                  hoverinfo: "skip", showlegend: false });
    traces.push({ x: pts.map((q) => q[0]), y: pts.map((q) => q[1]), mode: "markers", name: g,
                  text: idx.map((i) => d.samples[i]), hovertemplate: "%{text}<extra></extra>",
                  marker: { color: GCOL[g], symbol: GSYM[g], size: 10, line: { color: "#fff", width: 1 } } });
  }
  Plotly.newPlot(div, traces, {
    font: FONT, margin: { l: 54, r: 10, t: 10, b: 46 }, showlegend: false, paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(0,0,0,0)", xaxis: axis(`PC1 (${d.var[0]}%)`), yaxis: axis(`PC2 (${d.var[1]}%)`),
    hoverlabel: { font: FONT },
  }, CFG);
}

function drawVolcano(div, layer, rows) {
  const cls = { up: [], down: [], ns: [] };
  for (const r of rows) {
    if (!r.vgrg || r.vgrg[0] == null || r.vgrg[1] == null) continue;
    const k = r.de ? (r.vgrg[0] > 0 ? "up" : "down") : "ns";
    cls[k].push(r);
  }
  const type = layer === "rna" ? "scattergl" : "scatter";
  const mk = (arr, color, size, name) => ({
    type, mode: "markers", name, x: arr.map((r) => r.vgrg[0]), y: arr.map((r) => -Math.log10(Math.max(r.vgrg[1], 1e-300))),
    customdata: arr.map((r) => r.id), text: arr.map((r) => r.name),
    hovertemplate: "<b>%{text}</b><br>log<sub>2</sub>FC %{x:.2f}<extra></extra>",
    marker: { color, size, opacity: name === "ns" ? 0.55 : 1, line: name === "ns" ? undefined : { color: "#fff", width: 0.8 } },
  });
  const traces = [mk(cls.ns, NS, layer === "rna" ? 4 : 5, "ns"), mk(cls.up, UP, 9, "Up"), mk(cls.down, DOWN, 9, "Down")];
  const lim = Math.max(...rows.filter((r) => r.vgrg && r.vgrg[0] != null).map((r) => Math.abs(r.vgrg[0])));
  Plotly.newPlot(div, traces, {
    font: FONT, margin: { l: 54, r: 10, t: 10, b: 46 }, showlegend: false, paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(0,0,0,0)", hovermode: "closest", hoverlabel: { font: FONT },
    xaxis: Object.assign(axis("log<sub>2</sub> fold change (VgrG vs Control)"), { range: [-lim * 1.05, lim * 1.05] }),
    yaxis: axis("−log<sub>10</sub> <i>P</i>"),
  }, CFG);
  $(div).on("plotly_click", (ev) => {
    const id = ev.points[0].customdata;
    if (id) location.hash = `#explore/${layer}/${encodeURIComponent(id)}`;
  });
}

async function buildOverview() {
  pcaData = await getJSON("data/pca.json");
  const cards = $("omics-cards");
  for (const layer of ["rna", "prot", "met"]) {
    const L = LAYERS[layer];
    const { rows } = await layerData(layer);
    const nde = rows.filter((r) => r.de).length;
    cards.insertAdjacentHTML("beforeend", `
      <div class="card omics">
        <div class="omics-head">
          <h2>${L.tissue} ${L.label.toLowerCase()}</h2>
          <p class="meta"><b>${rows.length.toLocaleString()}</b> ${L.noun}<span>·</span><b>${nde}</b> differential<span>·</span>n = ${L.n}</p>
        </div>
        <div class="omics-grid">
          <div id="pca-${layer}" class="plot-sm"></div>
          <div id="vol-${layer}" class="plot-sm"></div>
        </div>
        ${layer === "met" ? '<p class="caveat">Groups were run in separate blocks; run order may contribute.</p>' : ""}
      </div>`);
    drawPCA(`pca-${layer}`, layer);
    drawVolcano(`vol-${layer}`, layer, rows);
  }
}

/* ------------------------------------------------------------ explore */
const state = { layer: "rna", q: "", onlyDE: false, id: null };
const DEFAULT = { rna: "LOC132752019", prot: "A0A9D4RAH7", met: "MW0053757" };

async function renderList() {
  const { rows } = await layerData(state.layer);
  const toks = state.q.toLowerCase().split(/\s+/).filter(Boolean);
  let hits = rows.filter((r) => (!state.onlyDE || r.de) && toks.every((t) => r.key.includes(t)));
  hits.sort((a, b) => (a.vgrg?.[1] ?? 2) - (b.vgrg?.[1] ?? 2));
  const shown = hits.slice(0, 200);
  $("count").textContent = hits.length > shown.length
    ? `Top ${shown.length} of ${hits.length.toLocaleString()}`
    : `${hits.length.toLocaleString()} ${LAYERS[state.layer].noun}`;
  $("results").innerHTML = shown.map((r) => {
    const fc = r.vgrg?.[0];
    const cl = r.de ? (fc > 0 ? "up" : "down") : "";
    return `<li data-id="${esc(r.id)}" class="${r.id === state.id ? "on" : ""}">
      <div><div class="nm">${esc(r.name)}</div><div class="id">${esc(r.id)}</div></div>
      <span class="fc ${cl}">${fmtFC(fc)}</span></li>`;
  }).join("");
}

async function renderDetail() {
  const L = LAYERS[state.layer];
  const { byId } = await layerData(state.layer);
  const r = byId.get(state.id);
  if (!r) return;
  $("d-name").textContent = r.name;
  $("d-sub").textContent = r.sub;
  $("d-badge").hidden = !r.de;
  $("d-qlab").textContent = L.q;
  const rowsHTML = [["VgrG vs Control", r.vgrg], ["Inhibitor vs Control", r.inhib]].map(([lab, s]) => {
    const sig = L.sig(s) ? "sig" : "";
    return `<tr><td>${lab}</td><td class="${sig}">${s ? fmtFC(s[0]) : "–"}</td>
            <td>${s ? fmtP(s[1]) : "–"}</td><td class="${sig}">${s ? fmtP(s[2]) : "–"}</td></tr>`;
  }).join("");
  $("d-stats").innerHTML = rowsHTML;

  const notes = [];
  if (r.values) {
    const traces = GROUPS.map((g, i) => ({
      type: "box", name: g, y: r.values[i], boxpoints: "all", jitter: 0.35, pointpos: 0,
      fillcolor: hexA(GCOL[g], 0.10), line: { color: GCOL[g], width: 1.5 },
      marker: { color: GCOL[g], size: 9, symbol: GSYM[g], line: { color: "#fff", width: 1 } },
      hovertemplate: `${g}: %{y:.2f}<extra></extra>`,
    }));
    Plotly.react("d-plot", traces, {
      font: FONT, margin: { l: 60, r: 10, t: 8, b: 34 }, showlegend: false, paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(0,0,0,0)", yaxis: axis(L.unit), xaxis: { tickfont: { size: 13 }, linecolor: "#cfd6e0" },
      hoverlabel: { font: FONT },
    }, CFG);
    const missing = GROUPS.filter((g, i) => r.values[i].every((v) => v == null));
    if (missing.length && state.layer === "prot") notes.push(`Not detected in ${missing.join(" and ")}; fold change from imputed values.`);
  } else {
    Plotly.purge("d-plot");
    $("d-plot").innerHTML = '<p class="note">No sample values.</p>';
  }
  $("d-note").textContent = notes.join(" ");
  document.querySelectorAll("#results li").forEach((li) => li.classList.toggle("on", li.dataset.id === state.id));
}

async function setLayer(layer, id) {
  state.layer = layer;
  document.querySelectorAll("#seg button").forEach((b) => b.classList.toggle("on", b.dataset.layer === layer));
  const { byId } = await layerData(layer);
  state.id = id && byId.has(id) ? id : DEFAULT[layer];
  await renderList();
  await renderDetail();
}

function initExplore() {
  $("seg").addEventListener("click", (e) => {
    const b = e.target.closest("button");
    if (b) location.hash = `#explore/${b.dataset.layer}`;
  });
  let t;
  $("q").addEventListener("input", (e) => { clearTimeout(t); t = setTimeout(() => { state.q = e.target.value; renderList(); }, 120); });
  $("only-de").addEventListener("change", (e) => { state.onlyDE = e.target.checked; renderList(); });
  $("results").addEventListener("click", (e) => {
    const li = e.target.closest("li");
    if (li) location.hash = `#explore/${state.layer}/${encodeURIComponent(li.dataset.id)}`;
  });
}

/* ------------------------------------------------------------ gene sets */
const gsState = { q: "", sig: true, n: 100 };
function nesCell(v) {
  if (v == null) return "<td>–</td>";
  const w = Math.min(Math.abs(v) / 3, 1) * 50;
  const style = v >= 0 ? `left:50%;width:${w}%;background:${UP}` : `left:${50 - w}%;width:${w}%;background:${DOWN}`;
  return `<td><div class="nes"><div class="bar"><span style="${style}"></span></div>${v.toFixed(2)}</div></td>`;
}
function renderGS() {
  const toks = gsState.q.toLowerCase().split(/\s+/).filter(Boolean);
  const hits = gsData.filter((r) => (!gsState.sig || (r[4] != null && r[4] < 0.05)) &&
    toks.every((t) => (r[0] + " " + r[1]).toLowerCase().includes(t)));
  hits.sort((a, b) => (a[4] ?? 2) - (b[4] ?? 2));
  const shown = hits.slice(0, gsState.n);
  $("g-count").textContent = `${hits.length.toLocaleString()} terms`;
  $("g-body").innerHTML = shown.map((r) => `<tr>
      <td>${esc(r[1])}<span class="go">${esc(r[0])}</span></td><td class="num">${r[2]}</td>
      ${nesCell(r[3])}<td class="num ${r[4] < 0.05 ? "sig-cell" : ""}">${fmtP(r[4])}</td>
      ${nesCell(r[5])}<td class="num ${r[6] != null && r[6] < 0.05 ? "sig-cell" : ""}">${fmtP(r[6])}</td></tr>`).join("");
  $("g-more").hidden = hits.length <= shown.length;
}
async function initGS() {
  gsData = (await getJSON("data/gsea.json")).rows;
  let t;
  $("gq").addEventListener("input", (e) => { clearTimeout(t); t = setTimeout(() => { gsState.q = e.target.value; gsState.n = 100; renderGS(); }, 120); });
  $("g-sig").addEventListener("change", (e) => { gsState.sig = e.target.checked; gsState.n = 100; renderGS(); });
  $("g-more").addEventListener("click", () => { gsState.n += 100; renderGS(); });
  renderGS();
}

/* ------------------------------------------------------------ routing */
const inited = {};
async function route() {
  const [tab, layer, id] = (location.hash.replace(/^#/, "") || "overview").split("/");
  const name = ["overview", "explore", "genesets", "methods"].includes(tab) ? tab : "overview";
  document.querySelectorAll(".panel").forEach((p) => (p.hidden = p.id !== name));
  document.querySelectorAll("#tabs a").forEach((a) => a.classList.toggle("on", a.dataset.tab === name));
  try {
    if (name === "overview" && !inited.overview) { inited.overview = true; await buildOverview(); }
    if (name === "overview") window.dispatchEvent(new Event("resize"));
    if (name === "explore") {
      if (!inited.explore) { inited.explore = true; initExplore(); }
      await setLayer(LAYERS[layer] ? layer : state.layer, id ? decodeURIComponent(id) : state.id);
    }
    if (name === "genesets" && !inited.gs) { inited.gs = true; await initGS(); }
  } catch (err) {
    console.error(err);
    document.querySelector(`#${name}`).insertAdjacentHTML("afterbegin",
      '<p class="caveat">Data could not be loaded.</p>');
  }
}
window.addEventListener("hashchange", route);
route();
