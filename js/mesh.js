// Combinatorial + geometric model of a closed, oriented polyhedral surface.
//
//   vertices[v]   : [x, y, z]
//   faces[f]      : vertex indices, CCW seen from outside
//   edges[e]      : { v: [a, b] (a < b), f: [f0, f1], }   f0 traverses a->b, f1 traverses b->a
//   faceEdges[f]  : edge index of face side i (from faces[f][i] to faces[f][i+1])
//   vertexEdges[v]: incident edge indices
//   normals[f], centroids[f]
import { sub, newellNormal, normalize, centroid, norm, dot } from './geom.js';

export function buildMesh(vertices, faces) {
  const edgeMap = new Map();
  const edges = [];
  const faceEdges = faces.map(() => []);
  faces.forEach((face, fi) => {
    for (let i = 0; i < face.length; i++) {
      const a = face[i], b = face[(i + 1) % face.length];
      const key = a < b ? `${a},${b}` : `${b},${a}`;
      let ei = edgeMap.get(key);
      if (ei === undefined) {
        ei = edges.length;
        edgeMap.set(key, ei);
        edges.push({ v: [Math.min(a, b), Math.max(a, b)], f: [-1, -1] });
      }
      const e = edges[ei];
      const slot = a < b ? 0 : 1; // f0 traverses min->max
      if (e.f[slot] !== -1) throw new Error(`Mesh is not consistently oriented or not 2-manifold at edge ${key}`);
      e.f[slot] = fi;
      faceEdges[fi].push(ei);
    }
  });
  for (const e of edges) {
    if (e.f[0] < 0 || e.f[1] < 0) throw new Error(`Mesh is not closed: boundary edge ${e.v}`);
  }
  const vertexEdges = vertices.map(() => []);
  edges.forEach((e, ei) => { vertexEdges[e.v[0]].push(ei); vertexEdges[e.v[1]].push(ei); });

  const normals = faces.map((f) => normalize(newellNormal(f.map((i) => vertices[i]))));
  const centroids = faces.map((f) => centroid(f.map((i) => vertices[i])));

  // Fold type seen from outside: 'mountain' (convex edge), 'valley' (reflex) or 'flat' (coplanar faces).
  const scaleLen = Math.max(...vertices.map((p) => norm(p))) || 1;
  for (const e of edges) {
    const [f0, f1] = e.f;
    const w = faces[f1].find((x) => x !== e.v[0] && x !== e.v[1]);
    const s = dot(normals[f0], sub(vertices[w], vertices[e.v[0]])) / scaleLen;
    e.fold = s < -1e-9 ? 'mountain' : s > 1e-9 ? 'valley' : 'flat';
  }
  const mesh = { vertices, faces, edges, faceEdges, vertexEdges, normals, centroids };
  mesh.euler = vertices.length - edges.length + faces.length;
  return mesh;
}

/** Other face across edge ei from face fi. */
export function across(mesh, ei, fi) {
  const f = mesh.edges[ei].f;
  return f[0] === fi ? f[1] : f[0];
}

/** Other vertex of edge ei from vertex vi. */
export function otherVertex(mesh, ei, vi) {
  const v = mesh.edges[ei].v;
  return v[0] === vi ? v[1] : v[0];
}

export function meanEdgeLength(vertices, faces) {
  let s = 0, c = 0;
  for (const f of faces) for (let i = 0; i < f.length; i++) { s += norm(sub(vertices[f[i]], vertices[f[(i + 1) % f.length]])); c++; }
  return s / c;
}

/** Centre at the vertex centroid and scale to circumradius 1. */
export function normalizeSolid({ vertices, faces }) {
  const c = centroid(vertices);
  let r = 0;
  const vs = vertices.map((v) => { const p = sub(v, c); r = Math.max(r, norm(p)); return p; });
  return { vertices: vs.map((p) => p.map((x) => x / r)), faces };
}

/** Check whether every face is planar and strictly convex (needed by the overlap test). */
export function checkFaces(mesh, eps = 1e-6) {
  const problems = [];
  mesh.faces.forEach((f, fi) => {
    const n = mesh.normals[fi];
    const c = mesh.centroids[fi];
    for (const vi of f) if (Math.abs(dot(sub(mesh.vertices[vi], c), n)) > eps) { problems.push(`face ${fi} not planar`); break; }
    for (let i = 0; i < f.length; i++) {
      const a = mesh.vertices[f[i]], b = mesh.vertices[f[(i + 1) % f.length]], d = mesh.vertices[f[(i + 2) % f.length]];
      const t = sub(b, a), u = sub(d, b);
      const z = n[0] * (t[1] * u[2] - t[2] * u[1]) + n[1] * (t[2] * u[0] - t[0] * u[2]) + n[2] * (t[0] * u[1] - t[1] * u[0]);
      if (z <= eps * eps) { problems.push(`face ${fi} not strictly convex`); break; }
    }
  });
  return problems;
}
