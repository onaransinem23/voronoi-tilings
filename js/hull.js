// Convex hull of a point set, returned as polygonal faces (coplanar triangles merged).
//
// Brute force: a plane through three points is a facet plane iff no point lies
// strictly outside it. O(n^4) worst case but with early exit it is fast for the
// sizes used here (<= ~200 points), and it handles coplanar points exactly, which
// incremental hulls handle badly (all Archimedean solids have coplanar vertex sets).
import { sub, cross, dot, norm, scale, normalize, centroid } from './geom.js';

export function convexHull(points, eps = 1e-7) {
  const n = points.length;
  const faces = [];
  const seen = new Set();
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const pij = sub(points[j], points[i]);
      for (let k = j + 1; k < n; k++) {
        let nrm = cross(pij, sub(points[k], points[i]));
        const len = norm(nrm);
        if (len < eps) continue; // collinear
        nrm = scale(nrm, 1 / len);
        const d = dot(nrm, points[i]);
        let pos = false, neg = false;
        const on = [];
        for (let m = 0; m < n; m++) {
          const s = dot(nrm, points[m]) - d;
          if (s > eps) pos = true; else if (s < -eps) neg = true; else on.push(m);
          if (pos && neg) break;
        }
        if (pos && neg) continue;
        if (!pos && !neg) throw new Error('convexHull: points are coplanar');
        if (on[0] !== i || on.length < 3) continue; // smaller index will find it; dedupe
        const key = on.join(',');
        if (seen.has(key)) continue;
        seen.add(key);
        const outward = pos ? scale(nrm, -1) : nrm;
        faces.push(orderAroundNormal(points, on, outward));
      }
    }
  }
  return faces;
}

/** Order (planar, convex-position) vertex indices counter-clockwise seen from outside along `normal`. */
export function orderAroundNormal(points, idx, normal) {
  const c = centroid(idx.map((i) => points[i]));
  const ref = Math.abs(normal[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
  const u = normalize(cross(normal, ref));
  const v = cross(normal, u);
  return idx
    .map((i) => {
      const d = sub(points[i], c);
      return [Math.atan2(dot(d, v), dot(d, u)), i];
    })
    .sort((a, b) => a[0] - b[0])
    .map((x) => x[1]);
}
