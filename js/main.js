// UI state, timeline (Lloyd iterations), statistics and wiring.
import * as THREE from 'three';
import { CATALOGUE } from './polyhedra.js';
import { buildSurface } from './surface.js';
import { PLACEMENTS, makeSeeds, seedCount } from './seeds.js';
import { METHODS, computeVoronoi, lloydStep, interpolateSeed, pinSeeds } from './voronoi.js';
import { View3D } from './view3d.js';

const SOLIDS = CATALOGUE.filter((e) => e.group === 'Platonic' || e.group === 'Archimedean');

const DEFAULTS = {
  solid: 'cube', method: 'geodesic',
  placement: 'random', count: 24, level: 1, perFace: true, rngSeed: 1, jitter: 0,
  iters: 30, smooth: true, speed: '2', loop: false, t: 0,
  colorBy: 'cell', showBoundaries: true, showSeeds: true, showEdges: true, showDual: false,
  lineWidth: 1, seedSize: 1,
};
const state = structuredClone(DEFAULTS);

const HELP = {
  geodesic: 'd(x, s) = length of the shortest path from s to x on the surface (computed exactly: it is a straight line in the unfolding of the faces it crosses). Lloyd moves each seed to the centroid of its cell unfolded around the seed.',
  spherical: 'Project the surface centrally onto the circumscribed sphere; d(x, s) = angle between x and s seen from the centre. Lloyd uses the spherical centroid of the projected cell.',
  euclidean: 'd(x, s) = |x − s|, the straight-line distance through space. Lloyd uses the 3D centroid of the cell moved to the closest point of the surface (constrained CVT).',
};

const $ = (id) => document.getElementById(id);
const view = new View3D($('view3d'));

// ---- computation cache -----------------------------------------------------
let S = null, Skey = '';
let frames = []; // frames[k] = { seeds, D } after k Lloyd steps
let framesKey = '';
let pinned = null; // per seed: face it must stay in (one cell per face), or -1
let shown = null; // diagram currently shown

// The helper mesh only localises the (exact) computation, so its resolution is chosen
// automatically: about 30 mesh triangles per cell, between 3 and 20 subdivisions per edge.
function autoRes(base, N) {
  const fan = 2 * base.mesh.edges.length; // fan triangles = sum of face degrees
  return Math.max(3, Math.min(20, Math.ceil(Math.sqrt((30 * N) / fan))));
}
let base = null, baseId = '';
function surface(N) {
  if (baseId !== state.solid) { base = buildSurface(state.solid, 1); baseId = state.solid; Skey = ''; }
  if (N === undefined) return base;
  const key = `${state.solid}|${autoRes(base, N)}`;
  if (key !== Skey) { S = buildSurface(state.solid, autoRes(base, N)); Skey = key; }
  return S;
}

function ensureFrames(upTo) {
  const key = `${state.solid}|${state.method}|${state.placement}|${state.count}|${state.level}|${state.perFace}|${state.rngSeed}|${state.jitter}`;
  if (key !== framesKey) {
    framesKey = key;
    surface(); // base surface of the current solid (seeds do not depend on the mesh)
    const seeds = makeSeeds(base, state);
    surface(seeds.length);
    const Sx = S;
    frames = [{ seeds, D: computeVoronoi(Sx, seeds, state.method) }];
    pinned = state.perFace ? pinSeeds(Sx, seeds) : null;
  }
  const Sx = S;
  while (frames.length <= upTo) {
    const last = frames[frames.length - 1];
    const seeds = lloydStep(Sx, last.D, pinned);
    frames.push({ seeds, D: computeVoronoi(Sx, seeds, state.method) });
  }
}

// ---- colours ---------------------------------------------------------------
function cellColors(D) {
  const N = D.seeds.length;
  const out = [];
  if (state.colorBy === 'cell') {
    // pastel: golden-ratio hues, high lightness, three lightness levels so neighbours rarely match
    for (let i = 0; i < N; i++) out.push(new THREE.Color().setHSL((i * 0.61803398875) % 1, 0.62, 0.8 + 0.04 * ((i % 3) - 1)));
  } else if (state.colorBy === 'area') {
    const mean = D.cells.reduce((s, c) => s + c.area, 0) / N;
    const lo = new THREE.Color('#8fb8e8'), mid = new THREE.Color('#f7f5ef'), hi = new THREE.Color('#f2a1a1');
    for (const c of D.cells) {
      const r = Math.max(-1, Math.min(1, (c.area / mean - 1) / 0.3)); // ±30 % saturates
      out.push(r < 0 ? mid.clone().lerp(lo, -r) : mid.clone().lerp(hi, r));
    }
  } else {
    for (const c of D.cells) out.push(new THREE.Color(NEIGHBOUR_COLORS[Math.min(9, c.neighbours.size)] || '#888'));
  }
  return out;
}
const NEIGHBOUR_COLORS = { 0: '#c9c9c9', 1: '#c9c9c9', 2: '#d9c2f0', 3: '#f3c4e4', 4: '#b5e6d8', 5: '#b3cdf2', 6: '#f7f5ef', 7: '#fbd7a8', 8: '#f5b3b3', 9: '#e39a9a' };

// ---- rendering -------------------------------------------------------------
function render() {
  const t = Math.max(0, Math.min(state.iters, state.t));
  const k = Math.floor(t + 1e-9), u = t - k;
  busy(true);
  ensureFrames(Math.min(state.iters, u > 1e-9 ? k + 1 : k));
  const Sx = S;
  let D;
  if (u > 1e-9 && state.smooth && frames[k + 1]) {
    const a = frames[k].seeds, b = frames[k + 1].seeds;
    const seeds = a.map((s, i) => interpolateSeed(Sx, s, b[i], u, state.method));
    D = computeVoronoi(Sx, seeds, state.method);
  } else D = frames[k].D;
  shown = D;
  view.draw(Sx, D, cellColors(D), state);
  busy(false);
  updateStats(Sx, D, k);
  drawEnergy();
  $('tLabel').textContent = `iter ${t.toFixed(state.smooth ? 2 : 0)}`;
}

let busyTimer = 0;
function busy(on) {
  clearTimeout(busyTimer);
  if (on) busyTimer = setTimeout(() => { $('busy').hidden = false; }, 150);
  else $('busy').hidden = true;
}

function updateStats(Sx, D, k) {
  const N = D.seeds.length;
  const areas = D.cells.map((c) => c.area);
  const mean = Sx.area / N;
  const sd = Math.sqrt(areas.reduce((s, a) => s + (a - mean) ** 2, 0) / N);
  const hist = {};
  for (const c of D.cells) hist[c.neighbours.size] = (hist[c.neighbours.size] || 0) + 1;
  const histHtml = Object.keys(hist).sort((a, b) => a - b).map((n) => `<span class="swatch" style="background:${NEIGHBOUR_COLORS[Math.min(9, n)] || '#888'}"></span>${n}: ${hist[n]}`).join(' ');
  const empty = areas.filter((a) => a <= 0).length;
  const moved = frames[k + 1] ? Math.max(...frames[k].seeds.map((s, i) => Math.hypot(s.p[0] - frames[k + 1].seeds[i].p[0], s.p[1] - frames[k + 1].seeds[i].p[1], s.p[2] - frames[k + 1].seeds[i].p[2]))) : null;
  const solid = SOLIDS.find((e) => e.id === state.solid);
  const rows = [
    ['Polyhedron', `${solid.name}: V ${Sx.V.length}, E ${Sx.mesh.edges.length}, F ${Sx.faces.length}`],
    ['Surface area', `${Sx.area.toFixed(4)} (circumradius 1)`],
    ['Cells', `${N}${empty ? ` <span class="warn">(${empty} empty)</span>` : ''}`],
    ['Cell area', `min ${Math.min(...areas).toFixed(4)} · mean ${mean.toFixed(4)} · max ${Math.max(...areas).toFixed(4)}`],
    ['Uniformity', `max/min ${(Math.max(...areas) / Math.max(1e-12, Math.min(...areas))).toFixed(3)} · CV ${(sd / mean).toFixed(4)}`],
    ['Energy', `${D.energy.toPrecision(6)} ${state.method === 'spherical' ? '(chordal, on the unit sphere)' : '(∫ d² dA)'}`],
    ['Neighbours', histHtml],
    ['Next step moves', moved === null ? '–' : `max ${moved.toExponential(2)}`],
    ['Compute', `${D.info.ms.toFixed(0)} ms · helper mesh ${Sx.res}×${Sx.res} per fan triangle (${Sx.ft.length})${state.method === 'geodesic' ? ` · ${D.info.windows} windows` : ''}${D.info.truncated ? ' <span class="warn">(window limit hit)</span>' : ''}`],
  ];
  $('stats').innerHTML = `<table>${rows.map(([a, b]) => `<tr><td>${a}</td><td>${b}</td></tr>`).join('')}</table>`;
}

function drawEnergy() {
  const cv = $('energyChart');
  const dpr = window.devicePixelRatio || 1;
  const W = cv.clientWidth || 280, H = cv.clientHeight || 90;
  cv.width = W * dpr; cv.height = H * dpr;
  const ctx = cv.getContext('2d');
  ctx.scale(dpr, dpr);
  ctx.clearRect(0, 0, W, H);
  const E = frames.map((f) => f.D.energy);
  const K = Math.max(1, state.iters);
  const lo = Math.min(...E), hi = Math.max(...E);
  const pad = 6;
  const X = (k) => pad + (k / K) * (W - 2 * pad);
  const Y = (e) => (hi > lo ? H - pad - ((e - lo) / (hi - lo)) * (H - 2 * pad - 12) : H / 2);
  ctx.strokeStyle = '#2563eb'; ctx.lineWidth = 1.5;
  ctx.beginPath();
  E.forEach((e, k) => { if (k <= K) (k ? ctx.lineTo(X(k), Y(e)) : ctx.moveTo(X(k), Y(e))); });
  ctx.stroke();
  ctx.fillStyle = '#2563eb';
  E.forEach((e, k) => { if (k <= K) { ctx.beginPath(); ctx.arc(X(k), Y(e), 1.8, 0, 7); ctx.fill(); } });
  ctx.strokeStyle = '#d62828'; ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(X(state.t), 0); ctx.lineTo(X(state.t), H); ctx.stroke();
  ctx.fillStyle = '#6b6b70'; ctx.font = '11px system-ui, sans-serif';
  ctx.fillText(`energy ${E[0].toPrecision(4)} → ${E[E.length - 1].toPrecision(4)} · ${E.length - 1}/${state.iters} iter.`, pad, 11);
}

// ---- animation -------------------------------------------------------------
let playing = false, lastTime = 0;
function setPlaying(p) {
  playing = p;
  $('play').textContent = p ? '⏸' : '▶';
  if (p) {
    if (state.t >= state.iters) state.t = 0;
    lastTime = performance.now();
    requestAnimationFrame(tick);
  }
}
function tick(now) {
  if (!playing) return;
  const dt = Math.min(0.25, (now - lastTime) / 1000);
  lastTime = now;
  let t = state.t + dt * Number(state.speed);
  if (!state.smooth && Math.floor(t) === Math.floor(state.t)) { state.t = t; requestAnimationFrame(tick); return; }
  if (t >= state.iters) {
    if (state.loop) t = 0; else { t = state.iters; setPlaying(false); }
  }
  state.t = state.smooth ? t : Math.floor(t);
  syncTimeline();
  render();
  if (!state.smooth) state.t = t; // keep the fractional clock between discrete frames
  if (playing) requestAnimationFrame(tick);
  lastTime = performance.now();
}

function syncTimeline() {
  const T = $('t');
  T.max = String(state.iters);
  T.step = state.smooth ? '0.01' : '1';
  T.value = String(state.t);
}

// ---- controls --------------------------------------------------------------
function fillSelect(sel, items, groups = false) {
  sel.innerHTML = '';
  if (groups) {
    const byGroup = new Map();
    for (const it of items) { if (!byGroup.has(it.group)) byGroup.set(it.group, []); byGroup.get(it.group).push(it); }
    for (const [g, list] of byGroup) {
      const og = document.createElement('optgroup');
      og.label = g;
      for (const it of list) og.append(new Option(it.name, it.id));
      sel.append(og);
    }
  } else for (const it of items) sel.append(new Option(it.name, it.id));
}

function syncControls() {
  $('solid').value = state.solid;
  $('method').value = state.method;
  $('methodHelp').textContent = HELP[state.method];
  $('placement').value = state.placement;
  const counted = PLACEMENTS.find((p) => p.id === state.placement).counted;
  $('countRow').hidden = !counted;
  $('levelRow').hidden = counted;
  $('level').value = state.level; $('levelRange').value = state.level;
  $('perFace').checked = state.perFace;
  const fixed = !counted && state.jitter === 0;
  $('rngRow').hidden = fixed; $('rngNote').hidden = !fixed;
  $('levelCount').textContent = counted ? '' : `${seedCount(surface(), state)} cells`;
  $('countNote').textContent = counted && state.perFace && state.count < surface().faces.length ? `raised to ${surface().faces.length} (one per face)` : '';
  $('count').value = state.count; $('countRange').value = Math.min(400, state.count);
  $('rngSeed').value = state.rngSeed;
  $('jitter').value = state.jitter; $('jitterRange').value = Math.min(1, state.jitter);
  $('iters').value = state.iters;
  $('smooth').checked = state.smooth;
  $('speed').value = state.speed;
  $('loop').checked = state.loop;
  for (const id of ['colorBy']) $(id).value = state[id];
  for (const id of ['showBoundaries', 'showSeeds', 'showEdges', 'showDual']) $(id).checked = state[id];
  $('lineWidth').value = state.lineWidth; $('seedSize').value = state.seedSize;
  syncTimeline();
}

function writeHash() {
  const diff = {};
  for (const k of Object.keys(DEFAULTS)) if (k !== 't' && state[k] !== DEFAULTS[k]) diff[k] = state[k];
  const h = new URLSearchParams(diff).toString();
  history.replaceState(null, '', h ? `#${h}` : location.pathname + location.search);
}
function readHash() {
  const p = new URLSearchParams(location.hash.slice(1));
  for (const [k, v] of p) {
    if (!(k in DEFAULTS)) continue;
    const d = DEFAULTS[k];
    state[k] = typeof d === 'number' ? Number(v) : typeof d === 'boolean' ? v === 'true' : v;
  }
  if (!SOLIDS.some((s) => s.id === state.solid)) state.solid = DEFAULTS.solid;
}

function changed(recomputeTimeline) {
  if (recomputeTimeline) { state.t = 0; setPlaying(false); }
  state.t = Math.min(state.t, state.iters);
  syncControls();
  writeHash();
  try { render(); } catch (err) { console.error(err); $('stats').textContent = `Error: ${err.message}`; }
}

function bindNumber(id, key, { range, int = true, min = -Infinity, max = Infinity, timeline = true } = {}) {
  const apply = (v) => {
    let x = int ? Math.round(Number(v)) : Number(v);
    if (!Number.isFinite(x)) return;
    x = Math.max(min, Math.min(max, x));
    if (x === state[key]) return;
    state[key] = x;
    changed(timeline);
  };
  $(id).addEventListener('change', (e) => apply(e.target.value));
  if (range) $(range).addEventListener('input', (e) => apply(e.target.value));
}

function resetAll() {
  setPlaying(false);
  Object.assign(state, structuredClone(DEFAULTS));
  view.resetCamera();
  changed(true);
}

function init() {
  readHash();
  fillSelect($('solid'), SOLIDS, true);
  fillSelect($('method'), METHODS);
  fillSelect($('placement'), PLACEMENTS);
  $('solid').addEventListener('change', (e) => { state.solid = e.target.value; changed(true); });
  $('method').addEventListener('change', (e) => { state.method = e.target.value; changed(true); });
  $('placement').addEventListener('change', (e) => { state.placement = e.target.value; changed(true); });
  bindNumber('level', 'level', { range: 'levelRange', min: 1, max: 10 });
  bindNumber('count', 'count', { range: 'countRange', min: 1, max: 2000 });
  bindNumber('rngSeed', 'rngSeed', { min: 0, max: 2 ** 31 });
  bindNumber('jitter', 'jitter', { range: 'jitterRange', int: false, min: 0, max: 5 });
  bindNumber('iters', 'iters', { min: 0, max: 500, timeline: false });
  $('perFace').addEventListener('change', (e) => { state.perFace = e.target.checked; changed(true); });
  $('dice').addEventListener('click', () => { state.rngSeed = Math.floor(Math.random() * 1e6); changed(true); });
  $('smooth').addEventListener('change', (e) => { state.smooth = e.target.checked; if (!state.smooth) state.t = Math.round(state.t); changed(false); });
  $('speed').addEventListener('change', (e) => { state.speed = e.target.value; writeHash(); });
  $('loop').addEventListener('change', (e) => { state.loop = e.target.checked; writeHash(); });
  $('colorBy').addEventListener('change', (e) => { state.colorBy = e.target.value; changed(false); });
  for (const id of ['showBoundaries', 'showSeeds', 'showEdges', 'showDual']) $(id).addEventListener('change', (e) => { state[id] = e.target.checked; changed(false); });
  for (const id of ['lineWidth', 'seedSize']) $(id).addEventListener('input', (e) => { state[id] = Number(e.target.value); changed(false); });
  $('t').addEventListener('input', (e) => { setPlaying(false); state.t = Number(e.target.value); try { render(); } catch (err) { console.error(err); } });
  $('play').addEventListener('click', () => setPlaying(!playing));
  window.addEventListener('keydown', (e) => {
    if (e.code === 'Space' && !['INPUT', 'SELECT', 'BUTTON'].includes(document.activeElement.tagName)) { e.preventDefault(); setPlaying(!playing); }
  });
  $('resetAll').addEventListener('click', resetAll);
  $('resetCam').addEventListener('click', () => view.resetCamera());
  $('png').addEventListener('click', async () => {
    const blob = await view.pngBlob();
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `voronoi-${state.solid}-${state.method}-${state.placement}-iter${Math.round(state.t)}.png`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  });
  changed(false);
}

init();
// for debugging / automated checks
window.__voronoi = { state, frames: () => frames, shown: () => shown, render };
