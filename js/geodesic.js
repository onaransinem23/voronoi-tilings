// Exact geodesic distance on a convex polyhedral surface by continuous Dijkstra with
// "windows" (Mitchell–Mount–Papadimitriou 1987; Chen–Han 1990; Xin–Wang ICH 2009),
// specialised to CONVEX polyhedra: every vertex has positive curvature, so no shortest path
// passes through a vertex and no pseudo-sources are needed. A shortest path is then a
// straight segment in the unfolding of the faces it crosses.
//
// A window is a sub-interval [p0, p1] of an edge through which the unfolded image I of a
// seed sees the next face. Windows from all seeds propagate together in order of their
// minimum distance; a window is discarded when it cannot beat an upper bound of the
// nearest-seed distance on it (upper bounds come from the polyhedron vertices, which is
// sound by the triangle inequality). Every window that enters a face is kept as a
// "generator" of that face: within its visibility cone the distance to the seed is |x - I|.
import { sub, add, scale, dot, cross, norm, normalize, rotationAboutLine, compose, apply, IDENTITY } from './geom.js';
import { to2, contact } from './surface.js';

const cross2 = (a, b) => a[0] * b[1] - a[1] * b[0];
const sub2 = (a, b) => [a[0] - b[0], a[1] - b[1]];

/** Rotation about the common edge e that maps the plane of face g onto the plane of face h. */
export function hingeRotation(S, g, h, e) {
  const [ia, ib] = S.mesh.edges[e].v;
  const a = S.V[ia], u = normalize(sub(S.V[ib], a));
  const ng = S.faces[g].n, nh = S.faces[h].n;
  return rotationAboutLine(a, u, Math.atan2(dot(u, cross(ng, nh)), dot(ng, nh)));
}

/**
 * The exponential-map chart of a seed (used by geodesic Lloyd): the plane of its face, with
 * origin s, reference direction r0 and total angle Θ (2π, or the vertex's angle sum when the
 * seed sits on a vertex). faces: [{ f, T }] are the faces containing s with the rigid motion
 * T taking the chart plane to that face's plane (faces around a vertex are unfolded CCW).
 */
export function seedChart(S, seed) {
  const ct = contact(S, seed.p, seed.f);
  const f0 = seed.f;
  const F0 = S.faces[f0];
  const chart = { s: seed.p, n0: F0.n, r0: F0.u, Theta: 2 * Math.PI, faces: [{ f: f0, T: IDENTITY }], contact: ct };
  if (ct.type === 'edge') {
    const f1 = S.across(ct.e, f0);
    chart.faces.push({ f: f1, T: hingeRotation(S, f0, f1, ct.e) });
  } else if (ct.type === 'vertex') {
    const v = ct.v;
    // walk CCW (seen from outside) around v: next face is across the edge (v, prev)
    const nextVert = (f) => { const P = S.faces[f].verts, i = P.indexOf(v); return P[(i + 1) % P.length]; };
    const prevVert = (f) => { const P = S.faces[f].verts, i = P.indexOf(v); return P[(i + P.length - 1) % P.length]; };
    chart.r0 = normalize(sub(S.V[nextVert(f0)], S.V[v]));
    let f = f0, T = IDENTITY, Theta = 0;
    for (let guard = 0; guard < 64; guard++) {
      const a = normalize(sub(S.V[nextVert(f)], S.V[v])), b = normalize(sub(S.V[prevVert(f)], S.V[v]));
      Theta += Math.acos(Math.max(-1, Math.min(1, dot(a, b))));
      const pv = prevVert(f);
      const e = S.faces[f].edges.find((ei) => { const ev = S.mesh.edges[ei].v; return (ev[0] === v && ev[1] === pv) || (ev[1] === v && ev[0] === pv); });
      const g = S.across(e, f);
      if (g === f0) break;
      T = compose(hingeRotation(S, f, g, e), T);
      chart.faces.push({ f: g, T });
      f = g;
    }
    chart.Theta = Theta;
  }
  chart.r1 = cross(chart.n0, chart.r0);
  return chart;
}

class Heap {
  constructor() { this.a = []; }
  get size() { return this.a.length; }
  push(x) {
    const a = this.a; a.push(x);
    let i = a.length - 1;
    while (i > 0) { const p = (i - 1) >> 1; if (a[p].dmin <= a[i].dmin) break; [a[p], a[i]] = [a[i], a[p]]; i = p; }
  }
  pop() {
    const a = this.a, top = a[0], last = a.pop();
    if (a.length) {
      a[0] = last;
      let i = 0;
      for (;;) {
        const l = 2 * i + 1, r = l + 1;
        let m = i;
        if (l < a.length && a[l].dmin < a[m].dmin) m = l;
        if (r < a.length && a[r].dmin < a[m].dmin) m = r;
        if (m === i) break;
        [a[m], a[i]] = [a[i], a[m]]; i = m;
      }
    }
    return top;
  }
}

function segPointDist(p, a, b) {
  const ab = sub(b, a);
  const L2 = dot(ab, ab);
  const t = L2 > 0 ? Math.max(0, Math.min(1, dot(sub(p, a), ab) / L2)) : 0;
  return norm(sub(p, add(a, scale(ab, t))));
}

/**
 * Compute the generators of every face for the given seeds.
 * Returns { gens, faceGens, charts, windows, truncated }.
 *   gens[k] = { seed, f, I (3D image in the plane of f), I2, A, B (2D cone edge vectors, or
 *              null for a seed lying in f itself), T (chart -> plane of f) }
 */
export function geodesicGenerators(S, seeds, { maxWindows = 400000 } = {}) {
  const nF = S.faces.length;
  const ub = new Float64Array(S.V.length).fill(Infinity);
  const faceGens = Array.from({ length: nF }, () => []);
  const gens = [];
  const charts = seeds.map((s) => seedChart(S, s));
  const heap = new Heap();
  let windows = 0, truncated = false;

  const addGen = (gen) => { gen.id = gens.length; gens.push(gen); faceGens[gen.f].push(gen); };

  const ubMaxOnSeg = (e, q0, q1) => {
    const [ia, ib] = S.mesh.edges[e].v;
    const a = S.V[ia], b = S.V[ib];
    const L = norm(sub(b, a));
    let t0 = norm(sub(q0, a)) / L, t1 = norm(sub(q1, a)) / L;
    if (t0 > t1) [t0, t1] = [t1, t0];
    const ua = ub[ia], ubb = ub[ib];
    if (!isFinite(ua) && !isFinite(ubb)) return Infinity;
    if (!isFinite(ua)) return ubb + (1 - t0) * L;
    if (!isFinite(ubb)) return ua + t1 * L;
    const ts = Math.max(t0, Math.min(t1, (ubb - ua + L) / (2 * L)));
    return Math.min(ua + ts * L, ubb + (1 - ts) * L);
  };

  // Propagate from image I (in the plane of face g, with chart map T) through the part of
  // edge e of g that lies in the cone (I; A, B) (A = null: whole face visible).
  const emit = (seed, g, I, T, A, B, skipEdge) => {
    const F = S.faces[g];
    const I2 = to2(F, I);
    for (const e of F.edges) {
      if (e === skipEdge) continue;
      const [ia, ib] = S.mesh.edges[e].v;
      const a = S.V[ia], b = S.V[ib];
      const a2 = to2(F, a), b2 = to2(F, b), ab2 = sub2(b2, a2);
      let t0 = 0, t1 = 1;
      if (A) {
        const ai = sub2(a2, I2);
        // cross(A, x - I) >= 0  and  cross(x - I, B) >= 0  with x = a + t (b - a)
        for (const [c0, c1] of [[cross2(A, ai), cross2(A, ab2)], [-cross2(B, ai), -cross2(B, ab2)]]) {
          if (Math.abs(c1) < 1e-15) { if (c0 < -1e-12) { t0 = 1; t1 = 0; } continue; }
          const t = -c0 / c1;
          if (c1 > 0) t0 = Math.max(t0, t); else t1 = Math.min(t1, t);
        }
      } else if (Math.abs(cross2(ab2, sub2(I2, a2))) < 1e-12 * norm(sub(b, a))) {
        continue; // the seed lies on this edge: the face beyond is a start face too
      }
      if (t1 - t0 < 1e-12) continue;
      const q0 = add(a, scale(sub(b, a), t0)), q1 = add(a, scale(sub(b, a), t1));
      const dmin = segPointDist(I, q0, q1);
      if (dmin > ubMaxOnSeg(e, q0, q1) * (1 + 1e-12) + 1e-14) continue;
      const h = S.across(e, g);
      const R = hingeRotation(S, g, h, e);
      heap.push({ seed, f: h, e, I: apply(R, I), T: compose(R, T), q0, q1, dmin });
    }
  };

  const updateUb = (F, I, A, B, I2) => {
    for (const v of F.verts) {
      if (A) {
        const x = sub2(to2(F, S.V[v]), I2);
        const tol = 1e-12 * (Math.hypot(...x) + 1);
        if (cross2(A, x) < -tol || cross2(x, B) < -tol) continue;
      }
      const d = norm(sub(S.V[v], I));
      if (d < ub[v]) ub[v] = d;
    }
  };

  // start faces
  seeds.forEach((s, si) => {
    for (const { f, T } of charts[si].faces) {
      const F = S.faces[f];
      addGen({ seed: si, f, I: s.p, I2: to2(F, s.p), A: null, B: null, T });
      updateUb(F, s.p, null, null, null);
    }
  });
  seeds.forEach((s, si) => {
    for (const { f, T } of charts[si].faces) emit(si, f, s.p, T, null, null, -1);
  });

  while (heap.size) {
    const w = heap.pop();
    if (w.dmin > ubMaxOnSeg(w.e, w.q0, w.q1) * (1 + 1e-12) + 1e-14) continue;
    if (++windows > maxWindows) { truncated = true; break; }
    const F = S.faces[w.f];
    const I2 = to2(F, w.I);
    let A = sub2(to2(F, w.q0), I2), B = sub2(to2(F, w.q1), I2);
    if (cross2(A, B) < 0) [A, B] = [B, A];
    addGen({ seed: w.seed, f: w.f, I: w.I, I2, A, B, T: w.T });
    updateUb(F, w.I, A, B, I2);
    emit(w.seed, w.f, w.I, w.T, A, B, w.e);
  }
  return { gens, faceGens, charts, windows, truncated };
}

/** Is the 2D point x2 (frame of the generator's face) inside the generator's cone? */
export function inCone(gen, x2, tol = 1e-9) {
  if (!gen.A) return true;
  const x = sub2(x2, gen.I2);
  const t = tol * (Math.hypot(x[0], x[1]) + 1e-12) * (Math.hypot(gen.A[0], gen.A[1]) + Math.hypot(gen.B[0], gen.B[1]));
  return cross2(gen.A, x) >= -t && cross2(x, gen.B) >= -t;
}

/** Geodesic distance from the nearest seed to point p in face f: { d, gen } (gen may be null). */
export function nearestGenerator(S, G, p, f) {
  const F = S.faces[f];
  const x2 = to2(F, p);
  let best = null, bd = Infinity;
  for (const g of G.faceGens[f]) {
    if (!inCone(g, x2)) continue;
    const d = norm(sub(p, g.I));
    if (d < bd) { bd = d; best = g; }
  }
  return { d: bd, gen: best };
}

/** All generators of face f within tie tolerance of the nearest one at p (empty if none sees p). */
export function nearestGenerators(S, G, p, f, tie = 1e-10) {
  const F = S.faces[f];
  const x2 = to2(F, p);
  const vals = [];
  let bv = Infinity;
  for (const g of G.faceGens[f]) {
    if (!inCone(g, x2)) continue;
    const dx = p[0] - g.I[0], dy = p[1] - g.I[1], dz = p[2] - g.I[2];
    const v = dx * dx + dy * dy + dz * dz;
    vals.push([g, v]);
    if (v < bv) bv = v;
  }
  return vals.filter(([, v]) => v <= bv + tie).map(([g]) => g);
}
