// Voronoi tessellation of the polyhedral surface for three notions of distance, plus the
// quantities Lloyd relaxation needs (cell areas, centroids, energy).
//
// Every method is expressed through "generators" g with a value function val_g(x) such that
//   (a) the nearest seed of x is the seed of the generator with the smallest value, and
//   (b) val_g - val_h is an affine function of x.
// (b) makes each bisector a straight line inside a face, so a fine triangle is split into
// cells exactly by clipping it with half-planes {val_g - val_h <= 0}.
//   euclidean : one generator per seed s, val = |x - s|²             (exact)
//   spherical : one generator per seed s, val = -x · s/|s|           (exact: angle order)
//   geodesic  : one generator per window image I, val = |x - I|²    (exact inside its
//               visibility cone; cones are ignored when clipping, see PROJECT.md)
import { sub, add, scale, dot, norm, normalize, apply } from './geom.js';
import { triArea, solidAngle, closestSurfacePoint, closestOnFace, radialProject, contact } from './surface.js';
import { geodesicGenerators, nearestGenerator, inCone } from './geodesic.js';
import { to2 } from './surface.js';


export const METHODS = [
  { id: 'geodesic', name: 'Geodesic (shortest path on the surface)' },
  { id: 'spherical', name: 'Spherical (central projection to the sphere)' },
  { id: 'euclidean', name: 'Euclidean in 3D, restricted to the surface' },
];

const dist2 = (a, b) => { const x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2]; return x * x + y * y + z * z; };

/** Inverse of a rigid motion T (3x4 row-major): x' = Rᵀ (x - t). */
function invApply(T, x) {
  const y = [x[0] - T[3], x[1] - T[7], x[2] - T[11]];
  return [
    T[0] * y[0] + T[4] * y[1] + T[8] * y[2],
    T[1] * y[0] + T[5] * y[1] + T[9] * y[2],
    T[2] * y[0] + T[6] * y[1] + T[10] * y[2],
  ];
}

function makeGenerators(S, seeds, method) {
  if (method === 'geodesic') {
    const G = geodesicGenerators(S, seeds);
    return {
      list: G.gens, G,
      val: (g, x) => dist2(x, g.I),
    };
  }
  const list = seeds.map((s, i) => ({ id: i, seed: i, I: method === 'spherical' ? normalize(s.p) : s.p }));
  const val = method === 'spherical' ? (g, x) => -dot(x, g.I) : (g, x) => dist2(x, g.I);
  return {
    list, val,
  };
}

/** Sutherland–Hodgman clip of polygon (vertices {p, tag}) to {x : d(x) <= 0}; new edge gets tag `tag`. */
function clip(poly, d, tag) {
  const out = [];
  const n = poly.length;
  const ds = poly.map((v) => d(v.p));
  for (let i = 0; i < n; i++) {
    const cur = poly[i], nxt = poly[(i + 1) % n];
    const dc = ds[i], dn = ds[(i + 1) % n];
    const cin = dc <= 1e-13, nin = dn <= 1e-13;
    if (cin) out.push(cur);
    if (cin !== nin) {
      const t = dc / (dc - dn);
      const x = add(cur.p, scale(sub(nxt.p, cur.p), t));
      out.push({ p: x, tag: cin ? tag : cur.tag });
    }
  }
  return out;
}

function polyArea(P) {
  let a = 0;
  for (let i = 1; i + 1 < P.length; i++) a += triArea(P[0], P[i], P[i + 1]);
  return a;
}

/**
 * Compute the restricted Voronoi diagram.
 * Returns { method, seeds, pieces, boundaries, cells, energy, adjacency, gens, info }.
 *   pieces[k]  = { poly: [p...], f, seed, gen }            (planar convex polygons)
 *   boundaries = [{ a, b, f, s, t }]  segment of the bisector between cells s and t
 *   cells[i]   = { area, energy, neighbours: Set, pieces: [k...] }
 */
export function computeVoronoi(S, seeds, method) {
  const t0 = (typeof performance !== 'undefined' ? performance : Date).now();
  const GEN = makeGenerators(S, seeds, method);
  const geo = method === 'geodesic';
  const pieces = [], boundaries = [];
  let missing = 0;
  for (let t = 0; t < S.ft.length; t++) {
    const f = S.ftFace[t];
    const F = S.faces[f];
    const base = S.ft[t].map((vi) => ({ p: S.fv[vi].p, tag: -1 }));
    const P0 = base.map((v) => v.p);
    const c = scale(add(add(P0[0], P0[1]), P0[2]), 1 / 3);
    const r = Math.sqrt(Math.max(dist2(c, P0[0]), dist2(c, P0[1]), dist2(c, P0[2]))) * (1 + 1e-9) + 1e-12;

    // Candidate generators: every generator that can be nearest somewhere in the triangle.
    // The tests below are necessary conditions, so no cell is ever missed.
    let cand;
    if (method === 'euclidean') {
      const dc = GEN.list.map((g) => Math.sqrt(dist2(c, g.I)));
      const m = Math.min(...dc);
      cand = GEN.list.filter((g, k) => dc[k] <= m + 2 * r);
    } else if (method === 'spherical') {
      const dc = GEN.list.map((g) => dot(c, g.I));
      const m = Math.max(...dc);
      cand = GEN.list.filter((g, k) => dc[k] >= m - 2 * r);
    } else {
      // geodesic: d(x) <= d(c) + r on the triangle, and |x - I| >= |c - I| - r
      const dcen = nearestGenerator(S, GEN.G, c, f).d;
      if (!isFinite(dcen)) missing++;
      cand = GEN.G.faceGens[f].filter((g) => (Math.sqrt(dist2(c, g.I)) - r <= dcen + r) && coneMeets(S, F, g, base));
    }
    if (!cand.length) continue;
    // Drop dominated candidates: h never wins in T if some g, valid on all of T, is no worse
    // than h at the three vertices (val_g - val_h is affine, so then g <= h on all of T).
    if (cand.length > 1) {
      const vals = cand.map((g) => P0.map((x) => GEN.val(g, x)));
      const full = cand.map((g) => !geo || !g.A || P0.every((x) => inCone(g, to2(F, x), 0)));
      cand = cand.filter((h, j) => !cand.some((g, i) => i !== j && full[i] &&
        vals[i][0] <= vals[j][0] && vals[i][1] <= vals[j][1] && vals[i][2] <= vals[j][2] &&
        (vals[i][0] < vals[j][0] || vals[i][1] < vals[j][1] || vals[i][2] < vals[j][2] || i < j)));
    }
    if (cand.length === 1) { pieces.push({ poly: P0, f, seed: cand[0].seed, gen: cand[0] }); continue; }

    // Geodesic: split the triangle along the visibility-cone boundaries of the candidates, so
    // that each part has a fixed set of valid generators.
    let parts = [base];
    if (geo && cand.some((g) => g.seed !== cand[0].seed)) {
      for (const g of cand) {
        if (!g.A) continue;
        for (const L of coneLines(S, F, g)) {
          const next = [];
          for (const q of parts) {
            const a = clip(q, L, -1), b = clip(q, (x) => -L(x), -1);
            if (a.length >= 3) next.push(a);
            if (b.length >= 3) next.push(b);
          }
          parts = next;
        }
      }
    }
    for (const part of parts) {
      let valid = cand;
      if (parts.length > 1) {
        const pc = part.reduce((acc, v) => add(acc, scale(v.p, 1 / part.length)), [0, 0, 0]);
        const x2 = to2(F, pc);
        valid = cand.filter((g) => inCone(g, x2, 0));
        if (!valid.length) valid = cand;
      }
      for (const g of valid) {
        let poly = part;
        for (const h of valid) {
          if (h === g || poly.length < 3) continue;
          poly = clip(poly, (x) => GEN.val(g, x) - GEN.val(h, x), h.id);
        }
        if (poly.length < 3) continue;
        const P = poly.map((v) => v.p);
        pieces.push({ poly: P, f, seed: g.seed, gen: g });
        for (let i = 0; i < poly.length; i++) {
          const tag = poly[i].tag;
          if (tag < 0) continue;
          const other = GEN.list[tag].seed;
          if (other === g.seed) continue;
          const a = P[i], b = P[(i + 1) % P.length];
          if (dist2(a, b) < 1e-24) continue;
          boundaries.push({ a, b, f, s: g.seed, t: other, I: g.I });
        }
      }
    }
  }
  // Polyhedron edges and fine-triangle edges are never clipped, so a cell boundary lying exactly
  // on one of them (symmetric configurations) is found by comparing the two sides.
  addBoundariesOnMeshEdges(S, pieces, boundaries);

  // cell statistics
  const N = seeds.length;
  const cells = seeds.map(() => ({ area: 0, energy: 0, neighbours: new Set(), pieces: [], acc: [0, 0, 0] }));
  const charts = method === 'geodesic' ? GEN.G.charts : null;
  pieces.forEach((pc, k) => {
    const C = cells[pc.seed];
    C.pieces.push(k);
    const P = pc.poly;
    const s = seeds[pc.seed].p;
    for (let i = 1; i + 1 < P.length; i++) {
      const a = P[0], b = P[i], c = P[i + 1];
      const A = triArea(a, b, c);
      if (A <= 0) continue;
      C.area += A;
      const ctr = scale(add(add(a, b), c), 1 / 3);
      // energy ∫ d² dA by the edge-midpoint rule (exact for quadratics)
      const mids = [scale(add(a, b), 0.5), scale(add(b, c), 0.5), scale(add(c, a), 0.5)];
      let e = 0;
      if (method === 'spherical') {
        // chordal energy on the unit sphere, ∫ |x/|x| - s/|s||² dΩ: the quantity spherical Lloyd decreases
        const sh = normalize(s);
        for (const m of mids) e += dist2(normalize(m), sh);
        C.energy += (solidAngle(a, b, c) * e) / 3;
      } else {
        for (const m of mids) e += dist2(m, method === 'geodesic' ? pc.gen.I : s);
        C.energy += (A * e) / 3;
      }
      if (method === 'euclidean') C.acc = add(C.acc, scale(ctr, A));
      else if (method === 'spherical') C.acc = add(C.acc, scale(normalize(ctr), solidAngle(a, b, c)));
      else {
        const y = chartCoords(charts[pc.seed], invApply(pc.gen.T, ctr));
        C.acc = add(C.acc, [A * y[0], A * y[1], 0]);
      }
    }
  });
  const pairLen = new Map();
  for (const b of boundaries) {
    cells[b.s].neighbours.add(b.t);
    const key = b.s < b.t ? `${b.s},${b.t}` : `${b.t},${b.s}`;
    const L = Math.sqrt(dist2(b.a, b.b));
    pairLen.set(key, (pairLen.get(key) || 0) + L / 2);
  }
  const adjacency = [];
  for (const [key, len] of pairLen) {
    const [i, j] = key.split(',').map(Number);
    if (len > 1e-9) adjacency.push([i, j, len]);
  }
  for (const C of cells) C.neighbours = new Set();
  for (const [i, j] of adjacency) { cells[i].neighbours.add(j); cells[j].neighbours.add(i); }
  const energy = cells.reduce((s, c) => s + c.energy, 0);
  const ms = (typeof performance !== 'undefined' ? performance : Date).now() - t0;
  return {
    method, seeds, pieces, boundaries, cells, adjacency, energy, charts,
    info: { ms, generators: GEN.list.length, windows: GEN.G ? GEN.G.windows : 0, truncated: GEN.G ? GEN.G.truncated : false, missing },
  };
}

/** Exponential-map coordinates (rescaled so a vertex's total angle Θ becomes 2π) of a chart point. */
function chartCoords(ch, x) {
  const v = sub(x, ch.s);
  const r = norm(v);
  let th = Math.atan2(dot(v, ch.r1), dot(v, ch.r0));
  if (th < 0) th += 2 * Math.PI;
  const thp = (th * 2 * Math.PI) / ch.Theta;
  return [r * Math.cos(thp), r * Math.sin(thp)];
}

/**
 * One Lloyd step: move every seed to the centroid of its cell.
 *   euclidean : 3D centroid, then the closest point of the surface (constrained CVT, Du–Gunzburger–Ju 2003)
 *   spherical : spherical centroid of the projected cell, projected back centrally
 *   geodesic  : centroid in the seed's exponential-map chart (the cell unfolded from its seed),
 *               mapped back to the surface along the straight (geodesic) ray from the seed
 */
export function lloydStep(S, D, pinned = null) {
  const next = lloydCentroids(S, D);
  if (!pinned) return next;
  // pinned[i] = face that seed i must stay inside (keeps one cell per face): clamp the centroid
  // to that face, then pull it a hair towards the face centre so it stays in the interior
  return next.map((s, i) => {
    const f = pinned[i];
    if (f < 0 || (s.f === f && contact(S, s.p, f).type === 'face')) return s;
    const q = closestOnFace(S, f, s.p);
    return { p: add(scale(q, 1 - 1e-6), scale(S.faces[f].c, 1e-6)), f };
  });
}

/** Which seed keeps each face covered: pinned[i] = face index, or -1 (first interior seed per face). */
export function pinSeeds(S, seeds) {
  const pinned = seeds.map(() => -1), done = new Set();
  seeds.forEach((s, i) => { if (!done.has(s.f) && contact(S, s.p, s.f).type === 'face') { pinned[i] = s.f; done.add(s.f); } });
  return pinned;
}

function lloydCentroids(S, D) {
  return D.seeds.map((s, i) => {
    const C = D.cells[i];
    if (C.area <= 0) return s;
    if (D.method === 'euclidean') return closestSurfacePoint(S, scale(C.acc, 1 / C.area));
    if (D.method === 'spherical') return norm(C.acc) > 1e-15 ? radialProject(S, C.acc) : s;
    return geodesicCentroid(S, D, i);
  });
}

function geodesicCentroid(S, D, i) {
  const ch = D.charts[i];
  const C = D.cells[i];
  const yc = [C.acc[0] / C.area, C.acc[1] / C.area];
  const r = Math.hypot(yc[0], yc[1]);
  let thp = Math.atan2(yc[1], yc[0]);
  if (thp < 0) thp += 2 * Math.PI;
  const th = (thp * ch.Theta) / (2 * Math.PI);
  const target = add(ch.s, add(scale(ch.r0, r * Math.cos(th)), scale(ch.r1, r * Math.sin(th))));
  const t2 = [dot(sub(target, ch.s), ch.r0), dot(sub(target, ch.s), ch.r1)];
  // find the piece of the cell whose unfolding (into the chart) contains the target
  let best = null, bd = Infinity;
  for (const k of C.pieces) {
    const pc = D.pieces[k];
    if (polyArea(pc.poly) < 1e-14) continue; // degenerate slivers on cell borders
    const Q = pc.poly.map((p) => { const x = sub(invApply(pc.gen.T, p), ch.s); return [dot(x, ch.r0), dot(x, ch.r1)]; });
    const { d, q } = closestInPolygon2(Q, t2);
    if (d < bd) {
      bd = d;
      const x3 = add(ch.s, add(scale(ch.r0, q[0]), scale(ch.r1, q[1])));
      best = { p: apply(pc.gen.T, x3), f: pc.f };
      if (d === 0) break;
    }
  }
  return best || D.seeds[i];
}

/** Closest point of a convex 2D polygon (either orientation) to x: { d, q } (d = 0 inside). */
function closestInPolygon2(Q, x) {
  let sgn = 0, inside = true;
  for (let i = 0; i < Q.length; i++) {
    const a = Q[i], b = Q[(i + 1) % Q.length];
    const c = (b[0] - a[0]) * (x[1] - a[1]) - (b[1] - a[1]) * (x[0] - a[0]);
    if (Math.abs(c) < 1e-15) continue;
    const s = Math.sign(c);
    if (!sgn) sgn = s; else if (s !== sgn) { inside = false; break; }
  }
  if (inside) return { d: 0, q: x };
  let bd = Infinity, bq = null;
  for (let i = 0; i < Q.length; i++) {
    const a = Q[i], b = Q[(i + 1) % Q.length];
    const ab = [b[0] - a[0], b[1] - a[1]];
    const L2 = ab[0] * ab[0] + ab[1] * ab[1];
    const t = L2 > 0 ? Math.max(0, Math.min(1, ((x[0] - a[0]) * ab[0] + (x[1] - a[1]) * ab[1]) / L2)) : 0;
    const q = [a[0] + t * ab[0], a[1] + t * ab[1]];
    const d = Math.hypot(q[0] - x[0], q[1] - x[1]);
    if (d < bd) { bd = d; bq = q; }
  }
  return { d: bd, q: bq };
}

/** Move a point on the surface towards another (for smooth animation between Lloyd iterations). */
export function interpolateSeed(S, a, b, u, method) {
  if (u <= 0) return a;
  if (u >= 1) return b;
  const p = add(scale(a.p, 1 - u), scale(b.p, u));
  return method === 'spherical' ? radialProject(S, p) : closestSurfacePoint(S, p);
}


/** Points of a chart (2D, origin at the seed) for every non-degenerate piece of cell i (cached). */
function cellChartPolys(D, i) {
  D._chartPolys = D._chartPolys || [];
  if (D._chartPolys[i]) return D._chartPolys[i];
  const ch = D.charts[i];
  const out = [];
  for (const k of D.cells[i].pieces) {
    const pc = D.pieces[k];
    if (polyArea(pc.poly) < 1e-14) continue;
    out.push({ pc, Q: pc.poly.map((p) => { const x = sub(invApply(pc.gen.T, p), ch.s); return [dot(x, ch.r0), dot(x, ch.r1)]; }) });
  }
  return (D._chartPolys[i] = out);
}

/**
 * A curve on the surface from seed i to the point m (which lies in cell i), as `steps` + 1
 * points. Geodesic: the true shortest path (a straight segment in the seed's chart, mapped
 * back piece by piece). Other methods: the 3D chord projected back onto the surface.
 */
export function pathFromSeed(S, D, i, m, steps = 8) {
  const s = D.seeds[i];
  const out = [];
  if (D.method === 'geodesic') {
    const ch = D.charts[i];
    const polys = cellChartPolys(D, i);
    // chart image of m: the piece of cell i that contains m in 3D
    let m2 = null;
    let bd = Infinity;
    for (const { pc, Q } of polys) {
      const F = S.faces[pc.f];
      if (Math.abs(dot(F.n, m) - F.d) > 1e-9) continue;
      const x = sub(invApply(pc.gen.T, m), ch.s);
      const y = [dot(x, ch.r0), dot(x, ch.r1)];
      const { d } = closestInPolygon2(Q, y);
      if (d < bd) { bd = d; m2 = y; if (d === 0) break; }
    }
    if (m2 && bd < 1e-6) {
      for (let k = 0; k <= steps; k++) {
        const y = [m2[0] * k / steps, m2[1] * k / steps];
        let best = null, bb = Infinity;
        for (const { pc, Q } of polys) {
          const { d, q } = closestInPolygon2(Q, y);
          if (d < bb) { bb = d; best = { pc, q }; if (d === 0) break; }
        }
        if (!best) break;
        const x3 = add(ch.s, add(scale(ch.r0, best.q[0]), scale(ch.r1, best.q[1])));
        out.push({ p: apply(best.pc.gen.T, x3), f: best.pc.f });
      }
      if (out.length === steps + 1) return out;
      out.length = 0;
    }
  }
  for (let k = 0; k <= steps; k++) {
    const p = add(scale(s.p, 1 - k / steps), scale(m, k / steps));
    out.push(D.method === 'spherical' ? radialProject(S, p) : closestSurfacePoint(S, p));
  }
  return out;
}

/**
 * One dual (Delaunay) edge per pair of neighbouring cells, through the point m of their common
 * boundary nearest to the seeds (minimising d(s_i, x) = d(s_j, x) over the boundary). For
 * geodesic distance the two paths seed -> m -> seed then form the shortest path between the
 * seeds whenever that path crosses the common boundary.
 */
export function dualEdges(D) {
  const best = new Map();
  for (const b of D.boundaries) {
    const key = b.s < b.t ? `${b.s},${b.t}` : `${b.t},${b.s}`;
    const ab = sub(b.b, b.a);
    const L2 = dot(ab, ab);
    const u = L2 > 0 ? Math.max(0, Math.min(1, dot(sub(b.I, b.a), ab) / L2)) : 0;
    const m = add(b.a, scale(ab, u));
    const d = dist2(m, b.I);
    const cur = best.get(key);
    if (!cur || d < cur.d) best.set(key, { d, m, i: Math.min(b.s, b.t), j: Math.max(b.s, b.t) });
  }
  return [...best.values()];
}

/** The two lines bounding the visibility cone of generator g, as affine functions (<= 0 inside). */
function coneLines(S, F, g) {
  // a point x (3D, in the plane of F) is inside iff cross(A, x2 - I2) >= 0 and cross(x2 - I2, B) >= 0
  const f1 = (x) => { const q = to2(F, x); const v = [q[0] - g.I2[0], q[1] - g.I2[1]]; return -(g.A[0] * v[1] - g.A[1] * v[0]); };
  const f2 = (x) => { const q = to2(F, x); const v = [q[0] - g.I2[0], q[1] - g.I2[1]]; return -(v[0] * g.B[1] - v[1] * g.B[0]); };
  return [f1, f2];
}

/** Does the visibility cone of g meet the polygon (with a small tolerance)? */
function coneMeets(S, F, g, poly) {
  if (!g.A) return true;
  let q = poly;
  const tol = 1e-12;
  for (const L of coneLines(S, F, g)) {
    q = clip(q, (x) => L(x) - tol, -1);
    if (q.length < 3) return q.length > 0;
  }
  return true;
}

/**
 * Cell boundaries that run exactly along mesh edges: wherever two pieces with different seeds
 * share a segment of the fine-triangle boundary (within a face or across a polyhedron edge).
 */
function addBoundariesOnMeshEdges(S, pieces, boundaries) {
  // index piece edges that lie on fine-triangle boundary lines (untagged edges)
  const key = (p) => p.map((x) => Math.round(x * 1e7)).join(',');
  const seen = new Map();
  for (const pc of pieces) {
    const P = pc.poly;
    for (let i = 0; i < P.length; i++) {
      const a = P[i], b = P[(i + 1) % P.length];
      if (dist2(a, b) < 1e-20) continue;
      const ka = key(a), kb = key(b);
      const k = ka < kb ? ka + '|' + kb : kb + '|' + ka;
      const prev = seen.get(k);
      if (prev && prev.seed !== pc.seed) {
        boundaries.push({ a, b, f: pc.f, s: pc.seed, t: prev.seed, I: pc.gen.I });
        boundaries.push({ a, b, f: prev.f, s: prev.seed, t: pc.seed, I: prev.gen.I });
      } else if (!prev) seen.set(k, pc);
    }
  }
}
