// The polyhedral surface: faces with planes and 2D frames, a fine triangulation used to
// evaluate distances, and the geometric queries Lloyd relaxation needs (closest surface point,
// radial projection). Pure and DOM-free (runs in Node for the tests).
import { buildSolidMesh } from './pipeline.js';
import { across } from './mesh.js';
import { sub, add, scale, dot, cross, norm, normalize } from './geom.js';

export const EPS = 1e-9;

/**
 * Build the surface model for a catalogue solid (circumradius 1, centred at the origin).
 * res = number of subdivisions of every polyhedron edge in the fine triangulation.
 */
export function buildSurface(id, res = 8) {
  const mesh = buildSolidMesh(id);
  const V = mesh.vertices;
  const faces = mesh.faces.map((poly, f) => {
    const n = mesh.normals[f];
    const c = mesh.centroids[f];
    const u = normalize(sub(V[poly[1]], V[poly[0]]));
    const w = cross(n, u);
    let area = 0;
    for (let i = 0; i < poly.length; i++) area += triArea(c, V[poly[i]], V[poly[(i + 1) % poly.length]]);
    return { verts: poly, n, d: dot(n, V[poly[0]]), c, u, w, area, edges: mesh.faceEdges[f], gens: [] };
  });
  const S = { id, mesh, V, faces, res };
  S.area = faces.reduce((s, f) => s + f.area, 0);
  S.meanEdge = mesh.edges.reduce((s, e) => s + norm(sub(V[e.v[0]], V[e.v[1]])), 0) / mesh.edges.length;
  S.across = (e, f) => across(mesh, e, f);
  buildFine(S, res);
  return S;
}

export function triArea(a, b, c) { return 0.5 * norm(cross(sub(b, a), sub(c, a))); }

/** 2D coordinates of a point in the frame of face f. */
export const to2 = (F, p) => { const q = sub(p, F.c); return [dot(q, F.u), dot(q, F.w)]; };

/**
 * Fine triangulation: every face is fanned from its centroid and each fan triangle is split
 * into res² congruent triangles. Points along a polyhedron edge are the same on both sides
 * (all edges of one solid get the same number of subdivisions).
 *   S.fv  : fine vertices { p, f }   (deduplicated within a face)
 *   S.ft  : fine triangles [i, j, k] (CCW from outside), S.ftFace[t] = face
 */
function buildFine(S, k) {
  const fv = [], ft = [], ftFace = [];
  S.faces.forEach((F, f) => {
    const map = new Map();
    const key = (p) => p.map((x) => Math.round(x * 1e8)).join(',');
    const idx = (p) => {
      const kk = key(p);
      let i = map.get(kk);
      if (i === undefined) { i = fv.length; fv.push({ p, f }); map.set(kk, i); }
      return i;
    };
    const m = F.verts.length;
    for (let s = 0; s < m; s++) {
      const A = F.c, B = S.V[F.verts[s]], C = S.V[F.verts[(s + 1) % m]];
      const P = (i, j) => add(A, add(scale(sub(B, A), i / k), scale(sub(C, A), j / k)));
      // grid (i, j) with i + j <= k, P(i, j) = A + i/k (B - A) + j/k (C - A)
      for (let i = 0; i < k; i++) {
        for (let j = 0; i + j < k; j++) {
          const a = idx(P(i, j)), b = idx(P(i + 1, j)), c = idx(P(i, j + 1));
          ft.push([a, b, c]); ftFace.push(f);
          if (i + j + 1 < k) {
            const d = idx(P(i + 1, j + 1));
            ft.push([b, d, c]); ftFace.push(f);
          }
        }
      }
    }
  });
  S.fv = fv; S.ft = ft; S.ftFace = ftFace;
  S.faceTriStart = new Int32Array(S.faces.length + 1);
  for (let t = 0, f = 0; f <= S.faces.length; f++) {
    while (t < ftFace.length && ftFace[t] < f) t++;
    S.faceTriStart[f] = t;
  }
}

/** Is the point p (assumed on the plane of face f) inside the face polygon (with tolerance)? */
export function insideFace(S, f, p, tol = 1e-9) {
  const F = S.faces[f];
  const m = F.verts.length;
  for (let i = 0; i < m; i++) {
    const a = S.V[F.verts[i]], b = S.V[F.verts[(i + 1) % m]];
    if (dot(cross(sub(b, a), sub(p, a)), F.n) < -tol) return false;
  }
  return true;
}

function closestOnSegment(p, a, b) {
  const ab = sub(b, a);
  const t = Math.max(0, Math.min(1, dot(sub(p, a), ab) / dot(ab, ab)));
  return add(a, scale(ab, t));
}

/** Closest point of face f to p. */
export function closestOnFace(S, f, p) {
  const F = S.faces[f];
  const q = sub(p, scale(F.n, dot(F.n, p) - F.d));
  if (insideFace(S, f, q, 0)) return q;
  let best = null, bd = Infinity;
  const m = F.verts.length;
  for (let i = 0; i < m; i++) {
    const c = closestOnSegment(q, S.V[F.verts[i]], S.V[F.verts[(i + 1) % m]]);
    const d = norm(sub(c, q));
    if (d < bd) { bd = d; best = c; }
  }
  return best;
}

/** Closest point on the whole surface: { p, f }. */
export function closestSurfacePoint(S, p) {
  let best = null, bd = Infinity, bf = -1;
  for (let f = 0; f < S.faces.length; f++) {
    const q = closestOnFace(S, f, p);
    const d = norm(sub(q, p));
    if (d < bd - 1e-15) { bd = d; best = q; bf = f; }
  }
  return { p: best, f: bf };
}

/** Radial (central) projection of direction dir onto the surface: { p, f }. Origin is inside. */
export function radialProject(S, dir) {
  let bt = Infinity, bf = -1;
  for (let f = 0; f < S.faces.length; f++) {
    const F = S.faces[f];
    const nd = dot(F.n, dir);
    if (nd <= 1e-15) continue;
    const t = F.d / nd;
    if (t < bt) { bt = t; bf = f; }
  }
  return { p: scale(dir, bt), f: bf };
}

/**
 * Where a surface point lies combinatorially: { type: 'vertex', v } | { type: 'edge', e } |
 * { type: 'face' }, with the list of faces that contain it.
 */
export function contact(S, p, f) {
  const F = S.faces[f];
  for (const v of F.verts) {
    if (norm(sub(S.V[v], p)) < EPS) {
      const fs = S.faces.map((G, g) => (G.verts.includes(v) ? g : -1)).filter((g) => g >= 0);
      return { type: 'vertex', v, faces: fs };
    }
  }
  for (const e of F.edges) {
    const [a, b] = S.mesh.edges[e].v;
    const c = closestOnSegment(p, S.V[a], S.V[b]);
    if (norm(sub(c, p)) < EPS) return { type: 'edge', e, faces: [f, S.across(e, f)] };
  }
  return { type: 'face', faces: [f] };
}

/** Solid angle subtended at the origin by triangle (a, b, c) (Van Oosterom–Strackee). */
export function solidAngle(a, b, c) {
  const la = norm(a), lb = norm(b), lc = norm(c);
  const num = dot(a, cross(b, c));
  const den = la * lb * lc + dot(a, b) * lc + dot(a, c) * lb + dot(b, c) * la;
  return 2 * Math.atan2(Math.abs(num), den);
}

/** Fine triangles that contain point p of face f (several if p is on a fine edge/vertex). */
export function fineTrianglesAt(S, f, p, tol = 1e-9) {
  const out = [];
  const n = S.faces[f].n;
  for (let t = S.faceTriStart[f]; t < S.faceTriStart[f + 1]; t++) {
    const [i, j, k] = S.ft[t];
    const a = S.fv[i].p, b = S.fv[j].p, c = S.fv[k].p;
    const A2 = dot(cross(sub(b, a), sub(c, a)), n);
    const l0 = dot(cross(sub(b, p), sub(c, p)), n) / A2;
    const l1 = dot(cross(sub(c, p), sub(a, p)), n) / A2;
    const l2 = 1 - l0 - l1;
    if (l0 >= -tol && l1 >= -tol && l2 >= -tol) out.push(t);
  }
  return out;
}
