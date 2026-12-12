// Node test suite for the Voronoi math core. Run: node tests/run-tests.mjs
import { buildSurface, closestSurfacePoint, radialProject, insideFace, contact } from '../js/surface.js';
import { makeSeeds } from '../js/seeds.js';
import { geodesicGenerators, nearestGenerator, seedChart } from '../js/geodesic.js';
import { computeVoronoi, lloydStep, dualEdges, pathFromSeed, pinSeeds } from '../js/voronoi.js';
import { CATALOGUE } from '../js/polyhedra.js';
import { statSync, readdirSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

let pass = 0, fail = 0;
const failures = [];
function check(cond, msg) { if (cond) pass++; else { fail++; if (failures.length < 40) failures.push(msg); } }
const subv = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const crossv = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const d3 = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const SOLIDS = CATALOGUE.filter((e) => e.group === 'Platonic' || e.group === 'Archimedean').map((e) => e.id);
const PLATONIC = ['tetrahedron', 'cube', 'octahedron', 'dodecahedron', 'icosahedron'];
const METHODS = ['geodesic', 'spherical', 'euclidean'];
const onSurface = (S, s) => Math.abs(S.faces[s.f].n[0] * s.p[0] + S.faces[s.f].n[1] * s.p[1] + S.faces[s.f].n[2] * s.p[2] - S.faces[s.f].d) < 1e-9 && insideFace(S, s.f, s.p, 1e-9);

// 1. surface + seeds
for (const id of SOLIDS) {
  const S = buildSurface(id, 4);
  let fa = 0;
  for (let t = 0; t < S.ft.length; t++) { const [i, j, k] = S.ft[t]; const a = S.fv[i].p, b = S.fv[j].p, c = S.fv[k].p; fa += 0.5 * Math.hypot(...[0, 1, 2].map((q) => { const u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]], v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]]; return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]][q]; })); }
  check(Math.abs(fa - S.area) < 1e-9 * S.area, `${id}: fine triangulation area`);
  for (const placement of ['random', 'fibonacci', 'faces', 'vertices', 'edges']) {
    const seeds = makeSeeds(S, { placement, count: 37, rngSeed: 3, jitter: placement === 'faces' ? 0.2 : 0 });
    check(seeds.every((s) => onSurface(S, s)), `${id}/${placement}: seeds on surface`);
  }
  for (const placement of ['faces', 'vertices', 'edges']) for (const level of [2, 3]) {
    const seeds = makeSeeds(S, { placement, level, rngSeed: 1, jitter: 0 });
    const keys = new Set(seeds.map((s) => s.p.map((x) => Math.round(x * 1e6)).join(',')));
    check(seeds.every((s) => onSurface(S, s)) && keys.size === seeds.length && seeds.length > makeSeeds(S, { placement, level: level - 1 }).length, `${id}/${placement}/level ${level}: denser distinct seeds on surface`);
  }
  for (const placement of ['random', 'fibonacci', 'vertices', 'edges']) {
    const seeds = makeSeeds(S, { placement, count: 5, rngSeed: 2, jitter: 0, perFace: true });
    const covered = new Set(seeds.filter((s) => contact(S, s.p, s.f).type === 'face').map((s) => s.f));
    check(covered.size === S.faces.length && seeds.every((s) => onSurface(S, s)), `${id}/${placement}: one seed inside every face`);
    const D = computeVoronoi(S, seeds, 'geodesic');
    check(D.cells.every((c) => c.area > 0), `${id}/${placement}: one cell per face, none empty`);
  }
  const r = radialProject(S, [0.3, -0.5, 0.8]);
  check(onSurface(S, r), `${id}: radial projection on surface`);
  const c = closestSurfacePoint(S, [0.1, 0.2, 0.3]);
  check(onSurface(S, c), `${id}: closest point on surface`);
}

// 2. exact geodesic distance
{
  const S = buildSurface('cube', 2);
  const top = S.faces.findIndex((F) => F.n[2] > 0.9), bot = S.faces.findIndex((F) => F.n[2] < -0.9);
  const G = geodesicGenerators(S, [{ p: S.faces[top].c, f: top }]);
  check(Math.abs(nearestGenerator(S, G, S.faces[bot].c, bot).d - 4 / Math.sqrt(3)) < 1e-12, 'cube: centre of top to centre of bottom = 2 edges');
  const ch = seedChart(S, { p: S.V[S.faces[top].verts[0]], f: top });
  check(Math.abs(ch.Theta - 1.5 * Math.PI) < 1e-12 && ch.faces.length === 3, 'cube: vertex chart has angle 3π/2 and 3 faces');
}
for (const id of ['tetrahedron', 'cube', 'icosahedron', 'truncatedTetrahedron', 'snubCube', 'truncatedIcosahedron']) {
  const S = buildSurface(id, 3);
  const pts = makeSeeds(S, { placement: 'random', count: 8, rngSeed: 11, jitter: 0 });
  pts.push(...makeSeeds(S, { placement: 'vertices' }).slice(0, 2), ...makeSeeds(S, { placement: 'edges' }).slice(0, 2));
  const Gs = pts.map((p) => geodesicGenerators(S, [p]));
  let asym = 0, below = 0, self = 0;
  for (let i = 0; i < pts.length; i++) for (let j = 0; j < pts.length; j++) {
    const dij = nearestGenerator(S, Gs[i], pts[j].p, pts[j].f).d, dji = nearestGenerator(S, Gs[j], pts[i].p, pts[i].f).d;
    asym = Math.max(asym, Math.abs(dij - dji));
    if (dij < d3(pts[i].p, pts[j].p) - 1e-12) below++;
    if (i === j) self = Math.max(self, dij);
  }
  check(asym < 1e-12, `${id}: geodesic distance symmetric (max asym ${asym})`);
  check(below === 0, `${id}: geodesic >= euclidean`);
  check(self < 1e-12, `${id}: d(p, p) = 0`);
  // same face: the straight segment; adjacent faces: never longer than the best path crossing
  // the common edge once (= equal when that path is the shortest)
  const R = makeSeeds(S, { placement: 'random', count: 300, rngSeed: 5, jitter: 0 });
  let sameFace = 0, worse = 0, eqAdj = 0, nAdj = 0;
  for (let k = 0; k + 1 < R.length; k += 2) {
    const p = R[k], q = R[k + 1];
    const d = nearestGenerator(S, geodesicGenerators(S, [p]), q.p, q.f).d;
    if (p.f === q.f) { sameFace = Math.max(sameFace, Math.abs(d - d3(p.p, q.p))); continue; }
    const e = S.faces[p.f].edges.find((ei) => S.across(ei, p.f) === q.f);
    if (e === undefined) continue;
    const [ia, ib] = S.mesh.edges[e].v;
    const at = (t) => S.V[ia].map((x, i) => x + (S.V[ib][i] - x) * t);
    let lo = 0, hi = 1; // the length through the edge is convex in the crossing point
    for (let it = 0; it < 200; it++) { const m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3; if (d3(p.p, at(m1)) + d3(at(m1), q.p) < d3(p.p, at(m2)) + d3(at(m2), q.p)) hi = m2; else lo = m1; }
    const via = d3(p.p, at(lo)) + d3(at(lo), q.p);
    nAdj++;
    if (d > via + 1e-12) worse++;
    if (Math.abs(d - via) < 1e-9) eqAdj++;
  }
  check(sameFace < 1e-12, `${id}: geodesic = straight segment within a face`);
  check(worse === 0, `${id}: geodesic <= any path through the common edge (${worse} violations)`);
  check(eqAdj >= 0.5 * nAdj, `${id}: adjacent-face geodesics mostly cross the common edge (${eqAdj}/${nAdj})`);
}

// 3. diagrams: area partition, no empty cells, labels agree with brute force
for (const id of SOLIDS) {
  const S = buildSurface(id, 6);
  const seeds = makeSeeds(S, { placement: 'random', count: 25, rngSeed: 5, jitter: 0 });
  for (const m of METHODS) {
    const D = computeVoronoi(S, seeds, m);
    const tot = D.cells.reduce((s, c) => s + c.area, 0);
    check(Math.abs(tot - S.area) < 1e-9 * S.area, `${id}/${m}: cells partition the surface (${tot} vs ${S.area})`);
    check(D.cells.every((c) => c.area > 0), `${id}/${m}: no empty cell`);
    check(D.adjacency.length >= seeds.length, `${id}/${m}: adjacency graph has >= N edges`);
    check(!D.info.truncated && D.info.missing === 0, `${id}/${m}: generator coverage`);
  }
  // geodesic labels vs per-seed exact distances at piece centroids
  const D = computeVoronoi(S, seeds, 'geodesic');
  const Gs = seeds.map((s) => geodesicGenerators(S, [s]));
  // area of pieces whose centroid is nearer to another seed (slivers on cone lines may be misfiled)
  let badArea = 0, n = 0;
  D.pieces.forEach((pc, k) => {
    if (k % 5) return;
    const c = pc.poly.reduce((a, p) => [a[0] + p[0] / pc.poly.length, a[1] + p[1] / pc.poly.length, a[2] + p[2] / pc.poly.length], [0, 0, 0]);
    const ds = Gs.map((G) => nearestGenerator(S, G, c, pc.f).d);
    n++;
    if (ds[pc.seed] > Math.min(...ds) + 1e-9) for (let i = 1; i + 1 < pc.poly.length; i++) badArea += 0.5 * Math.hypot(...crossv(subv(pc.poly[i], pc.poly[0]), subv(pc.poly[i + 1], pc.poly[0])));
  });
  check(badArea < 1e-9 * S.area, `${id}: geodesic cells match brute-force nearest seed (misfiled area ${badArea.toExponential(2)} in ${n} pieces)`);
}

// 4. Euclidean and spherical cells are exact: independent of the resolution
for (const id of ['cube', 'icosahedron', 'truncatedOctahedron']) {
  const a = buildSurface(id, 5), b = buildSurface(id, 17);
  const seeds = makeSeeds(a, { placement: 'random', count: 20, rngSeed: 9, jitter: 0 });
  for (const m of ['euclidean', 'spherical']) {
    const A = computeVoronoi(a, seeds, m), B = computeVoronoi(b, seeds, m);
    const diff = Math.max(...A.cells.map((c, i) => Math.abs(c.area - B.cells[i].area)));
    check(diff < 1e-9, `${id}/${m}: cell areas independent of resolution (diff ${diff})`);
  }
  const A = computeVoronoi(a, seeds, 'geodesic'), B = computeVoronoi(b, seeds, 'geodesic');
  const diff = Math.max(...A.cells.map((c, i) => Math.abs(c.area - B.cells[i].area) / B.cells[i].area));
  check(diff < 1e-9, `${id}/geodesic: cell areas independent of resolution (rel diff ${diff.toExponential(2)})`);
}

// 5. symmetric configurations on the Platonic solids
for (const id of PLATONIC) {
  const S = buildSurface(id, 6);
  const deg = {
    faces: S.faces[0].verts.length,
    vertices: S.mesh.vertexEdges[0].length,
    edges: 4,
  };
  for (const placement of ['faces', 'vertices', 'edges']) {
    const seeds = makeSeeds(S, { placement });
    for (const m of METHODS) {
      const D = computeVoronoi(S, seeds, m);
      const ar = D.cells.map((c) => c.area);
      check(Math.min(...ar) / Math.max(...ar) > 1 - 1e-9, `${id}/${placement}/${m}: congruent cells have equal area`);
      check(D.cells.every((c) => c.neighbours.size === deg[placement]), `${id}/${placement}/${m}: every cell has ${deg[placement]} neighbours (${[...new Set(D.cells.map((c) => c.neighbours.size))]})`);
      if (m !== 'euclidean' && placement !== 'edges') {
        const L = lloydStep(S, D);
        const mv = Math.max(...L.map((s, i) => d3(s.p, seeds[i].p)));
        check(mv < 1e-9, `${id}/${placement}/${m}: symmetric seeds are a Lloyd fixed point (moved ${mv})`);
      }
    }
  }
}

// 6. Lloyd: seeds stay on the surface; energy decreases (guaranteed for euclidean CCVT; observed for the others)
for (const id of ['cube', 'octahedron', 'truncatedCube', 'icosidodecahedron']) {
  const S = buildSurface(id, 6);
  for (const m of METHODS) {
    let seeds = makeSeeds(S, { placement: 'random', count: 30, rngSeed: 2, jitter: 0 });
    const E = [];
    for (let k = 0; k < 12; k++) {
      const D = computeVoronoi(S, seeds, m);
      E.push(D.energy);
      seeds = lloydStep(S, D);
      check(seeds.every((s) => onSurface(S, s)), `${id}/${m}: Lloyd seeds on surface`);
    }
    const ups = E.filter((e, k) => k && e > E[k - 1] * (1 + 1e-9)).length;
    check(ups === 0, `${id}/${m}: Lloyd energy non-increasing (${E.map((e) => e.toFixed(5)).join(' ')})`);
    check(E[E.length - 1] < 0.8 * E[0], `${id}/${m}: Lloyd reduces energy by > 20 %`);
  }
}

// 6b. one cell per face is kept during Lloyd
for (const id of ['truncatedTetrahedron', 'truncatedIcosahedron']) {
  const S = buildSurface(id, 5);
  for (const m of METHODS) {
    let seeds = makeSeeds(S, { placement: 'random', count: 10, rngSeed: 1, jitter: 0, perFace: true });
    const pinned = pinSeeds(S, seeds);
    for (let k = 0; k < 15; k++) seeds = lloydStep(S, computeVoronoi(S, seeds, m), pinned);
    const cov = new Set(seeds.filter((s) => contact(S, s.p, s.f).type === 'face').map((s) => s.f));
    check(cov.size === S.faces.length && seeds.every((s) => onSurface(S, s)), `${id}/${m}: every face keeps a seed during Lloyd (${cov.size}/${S.faces.length})`);
  }
}

// 7. dual edges and geodesic paths
{
  const S = buildSurface('dodecahedron', 8);
  const seeds = makeSeeds(S, { placement: 'random', count: 20, rngSeed: 4, jitter: 0 });
  const D = computeVoronoi(S, seeds, 'geodesic');
  const E = dualEdges(D);
  check(E.length === D.adjacency.length, 'dual edge per adjacent pair');
  let worst = 0;
  for (const e of E) {
    const path = pathFromSeed(S, D, e.i, e.m, 12);
    const G = geodesicGenerators(S, [seeds[e.i]]);
    const total = nearestGenerator(S, G, e.m, path[path.length - 1].f).d;
    // along a shortest path the distance from the seed grows linearly
    path.forEach((q, k) => { worst = Math.max(worst, Math.abs(nearestGenerator(S, G, q.p, q.f).d - (k / 12) * total) / total); });
    check(path.every((q) => onSurface(S, q)), 'geodesic path on surface');
  }
  check(worst < 1e-6, `geodesic dual paths are shortest paths (worst rel err ${worst.toExponential(2)})`);
}

// 8. bundle is up to date
{
  const root = join(dirname(fileURLToPath(import.meta.url)), '..');
  const built = statSync(join(root, 'dist/app.js')).mtimeMs;
  const newest = Math.max(...['js', 'css'].flatMap((d) => readdirSync(join(root, d)).map((f) => statSync(join(root, d, f)).mtimeMs)), statSync(join(root, 'index.html')).mtimeMs);
  check(built >= newest, 'dist/app.js is newer than the sources (run npm run build)');
}

console.log(`${pass}/${pass + fail} checks passed`);
if (fail) { console.log(failures.join('\n')); process.exit(1); }
