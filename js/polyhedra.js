// Catalogue of polyhedra. Every entry produces { vertices, faces } where faces are
// vertex-index lists ordered counter-clockwise seen from outside.
// Convex solids are generated as convex hulls of their standard Cartesian
// coordinates (see Wikipedia articles for each solid); the hull merges coplanar
// triangles, so faces come out as the true polygons.
import { convexHull } from './hull.js';
import { makeRng, randomUnitVector } from './rng.js';
import { rotationAboutLine, compose, apply as applyAffine, normalize as normalizeVec } from './geom.js';

const PHI = (1 + Math.sqrt(5)) / 2;
const SQ2 = Math.SQRT2;
// Tribonacci constant (snub cube)
const TRIB = (1 + Math.cbrt(19 + 3 * Math.sqrt(33)) + Math.cbrt(19 - 3 * Math.sqrt(33))) / 3;

function dedupe(points, eps = 1e-9) {
  const out = [];
  for (const p of points) {
    if (!out.some((q) => Math.abs(p[0] - q[0]) < eps && Math.abs(p[1] - q[1]) < eps && Math.abs(p[2] - q[2]) < eps)) out.push(p);
  }
  return out;
}

/** All sign combinations (±x, ±y, ±z), deduplicated. `parity`: null | 'even' | 'odd' number of '+' choices. */
function signs(p, parity = null) {
  const out = [];
  for (let m = 0; m < 8; m++) {
    const q = p.map((x, i) => ((m >> i) & 1 ? -x : x));
    if (parity) {
      // parity of the number of '+' choices in (±x, ±y, ±z), not of the resulting signs
      const plus = [0, 1, 2].filter((i) => !((m >> i) & 1)).length;
      if ((parity === 'even') !== (plus % 2 === 0)) continue;
    }
    out.push(q);
  }
  return dedupe(out);
}
const cyclic = (p) => [[p[0], p[1], p[2]], [p[1], p[2], p[0]], [p[2], p[0], p[1]]];
const oddPerms = (p) => [[p[1], p[0], p[2]], [p[0], p[2], p[1]], [p[2], p[1], p[0]]];
const allPerms = (p) => [...cyclic(p), ...oddPerms(p)];

const evenPermsAllSigns = (...tuples) => dedupe(tuples.flatMap((t) => cyclic(t).flatMap((q) => signs(q))));
const allPermsAllSigns = (...tuples) => dedupe(tuples.flatMap((t) => allPerms(t).flatMap((q) => signs(q))));

function hullSolid(points) {
  const vertices = dedupe(points);
  return { vertices, faces: convexHull(vertices) };
}

/** Keep the vertices v with dot(v, axis) >= threshold-ish: the `levels` highest distinct levels. */
function cap(points, axis, levels) {
  const vals = [...new Set(points.map((p) => Math.round((p[0] * axis[0] + p[1] * axis[1] + p[2] * axis[2]) * 1e6)))].sort((a, b) => b - a);
  const thr = vals[levels - 1];
  return points.filter((p) => Math.round((p[0] * axis[0] + p[1] * axis[1] + p[2] * axis[2]) * 1e6) >= thr);
}

/** The 60 rotations of the icosahedron with vertices at cyclic permutations of (0, ±1, ±φ). */
function icosahedralRotations() {
  const gens = [
    rotationAboutLine([0, 0, 0], normalizeVec([0, 1, PHI]), (2 * Math.PI) / 5),
    rotationAboutLine([0, 0, 0], normalizeVec([PHI / 3, 0, (2 * PHI + 1) / 3]), (2 * Math.PI) / 3),
    rotationAboutLine([0, 0, 0], [0, 0, 1], Math.PI),
  ];
  const key = (M) => M.map((x) => Math.round(x * 1e6)).join(',');
  const G = [[1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]];
  const seen = new Set([key(G[0])]);
  for (let i = 0; i < G.length; i++) {
    for (const g of gens) {
      const M = compose(g, G[i]);
      if (!seen.has(key(M))) { seen.add(key(M)); G.push(M); }
    }
  }
  return G;
}

// ---- coordinate sets ------------------------------------------------------

const P = {
  tetrahedron: () => [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]],
  cube: () => signs([1, 1, 1]),
  octahedron: () => allPermsAllSigns([1, 0, 0]),
  dodecahedron: () => [...signs([1, 1, 1]), ...evenPermsAllSigns([0, 1 / PHI, PHI])],
  icosahedron: () => evenPermsAllSigns([0, 1, PHI]),

  truncatedTetrahedron: () => allPerms([3, 1, 1]).flatMap((q) => signs(q)).filter((q) => q.filter((x) => x < 0).length % 2 === 0),
  cuboctahedron: () => allPermsAllSigns([1, 1, 0]),
  truncatedCube: () => allPermsAllSigns([SQ2 - 1, 1, 1]),
  truncatedOctahedron: () => allPermsAllSigns([0, 1, 2]),
  rhombicuboctahedron: () => allPermsAllSigns([1, 1, 1 + SQ2]),
  truncatedCuboctahedron: () => allPermsAllSigns([1, 1 + SQ2, 1 + 2 * SQ2]),
  snubCube: () => dedupe([
    ...cyclic([1, 1 / TRIB, TRIB]).flatMap((q) => signs(q, 'even')),
    ...oddPerms([1, 1 / TRIB, TRIB]).flatMap((q) => signs(q, 'odd')),
  ]),
  icosidodecahedron: () => [...allPermsAllSigns([0, 0, PHI]), ...evenPermsAllSigns([0.5, PHI / 2, PHI * PHI / 2])],
  truncatedDodecahedron: () => evenPermsAllSigns([0, 1 / PHI, 2 + PHI], [1 / PHI, PHI, 2 * PHI], [PHI, 2, PHI + 1]),
  truncatedIcosahedron: () => evenPermsAllSigns([0, 1, 3 * PHI], [1, 2 + PHI, 2 * PHI], [PHI, 2, PHI ** 3]),
  rhombicosidodecahedron: () => evenPermsAllSigns([1, 1, PHI ** 3], [PHI ** 2, PHI, 2 * PHI], [2 + PHI, 0, PHI ** 2]),
  truncatedIcosidodecahedron: () => evenPermsAllSigns(
    [1 / PHI, 1 / PHI, 3 + PHI], [2 / PHI, PHI, 1 + 2 * PHI], [1 / PHI, PHI ** 2, -1 + 3 * PHI],
    [2 * PHI - 1, 2, 2 + PHI], [PHI, 3, 2 * PHI]),
  snubDodecahedron: () => {
    // Orbit of one point under the icosahedral rotation group (order 60). The point was
    // found numerically (tools: see PROJECT.md) so that the three edge types
    // |p - R5 p| = |p - R3 p| = |p - R2 p| are equal; tests check all 150 edges are equal.
    const G = icosahedralRotations();
    const p = [-0.15349999427117894, -0.1738636051313734, -0.9727328505655959];
    return G.map((g) => applyAffine(g, p));
  },
};

function prism(n) {
  const h = 2 * Math.sin(Math.PI / n); // unit circumradius ring => square sides
  const pts = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    pts.push([Math.cos(t), Math.sin(t), h / 2], [Math.cos(t), Math.sin(t), -h / 2]);
  }
  return pts;
}
function antiprism(n) {
  const s = 2 * Math.sin(Math.PI / n);
  const h = Math.sqrt(Math.max(1e-6, s * s - (2 * Math.sin(Math.PI / (2 * n))) ** 2));
  const pts = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    const t2 = t + Math.PI / n;
    pts.push([Math.cos(t), Math.sin(t), h / 2], [Math.cos(t2), Math.sin(t2), -h / 2]);
  }
  return pts;
}
function bipyramid(n) {
  const s = 2 * Math.sin(Math.PI / n);
  const h = Math.sqrt(Math.max(1e-6, s * s - 1));
  const pts = [[0, 0, h], [0, 0, -h]];
  for (let i = 0; i < n; i++) pts.push([Math.cos((2 * Math.PI * i) / n), Math.sin((2 * Math.PI * i) / n), 0]);
  return pts;
}

function randomSphere(count, seed) {
  const rng = makeRng(seed);
  const pts = [];
  for (let i = 0; i < count; i++) pts.push(randomUnitVector(rng));
  return pts;
}

// ---- catalogue ------------------------------------------------------------
// params: optional list of {key, label, min, max, step, default}
// spike: optional default spike setting {preset} (see spikes.js)

export const CATALOGUE = [
  { group: 'Platonic', id: 'tetrahedron', name: 'Tetrahedron', make: () => hullSolid(P.tetrahedron()) },
  { group: 'Platonic', id: 'cube', name: 'Cube', make: () => hullSolid(P.cube()) },
  { group: 'Platonic', id: 'octahedron', name: 'Octahedron', make: () => hullSolid(P.octahedron()) },
  { group: 'Platonic', id: 'dodecahedron', name: 'Dodecahedron', make: () => hullSolid(P.dodecahedron()) },
  { group: 'Platonic', id: 'icosahedron', name: 'Icosahedron', make: () => hullSolid(P.icosahedron()) },

  { group: 'Spiked (stellated)', id: 'smallStellatedDodecahedron', name: 'Small stellated dodecahedron', base: 'dodecahedron', spike: 'smallStellated' },
  { group: 'Spiked (stellated)', id: 'greatStellatedDodecahedron', name: 'Great stellated dodecahedron', base: 'icosahedron', spike: 'greatStellated' },
  { group: 'Spiked (stellated)', id: 'spikedIcosahedron', name: 'Spiked icosahedron', base: 'icosahedron', spike: 'custom', spikeHeight: 1.0 },
  { group: 'Spiked (stellated)', id: 'spikedCube', name: 'Spiked cube', base: 'cube', spike: 'custom', spikeHeight: 1.0 },
  { group: 'Spiked (stellated)', id: 'spikedOctahedron', name: 'Stella octangula (spiked octahedron)', base: 'octahedron', spike: 'smallStellated' },

  { group: 'Archimedean', id: 'truncatedTetrahedron', name: 'Truncated tetrahedron', make: () => hullSolid(P.truncatedTetrahedron()) },
  { group: 'Archimedean', id: 'cuboctahedron', name: 'Cuboctahedron', make: () => hullSolid(P.cuboctahedron()) },
  { group: 'Archimedean', id: 'truncatedCube', name: 'Truncated cube', make: () => hullSolid(P.truncatedCube()) },
  { group: 'Archimedean', id: 'truncatedOctahedron', name: 'Truncated octahedron', make: () => hullSolid(P.truncatedOctahedron()) },
  { group: 'Archimedean', id: 'rhombicuboctahedron', name: 'Rhombicuboctahedron', make: () => hullSolid(P.rhombicuboctahedron()) },
  { group: 'Archimedean', id: 'truncatedCuboctahedron', name: 'Truncated cuboctahedron', make: () => hullSolid(P.truncatedCuboctahedron()) },
  { group: 'Archimedean', id: 'snubCube', name: 'Snub cube', make: () => hullSolid(P.snubCube()) },
  { group: 'Archimedean', id: 'icosidodecahedron', name: 'Icosidodecahedron', make: () => hullSolid(P.icosidodecahedron()) },
  { group: 'Archimedean', id: 'truncatedDodecahedron', name: 'Truncated dodecahedron', make: () => hullSolid(P.truncatedDodecahedron()) },
  { group: 'Archimedean', id: 'truncatedIcosahedron', name: 'Truncated icosahedron', make: () => hullSolid(P.truncatedIcosahedron()) },
  { group: 'Archimedean', id: 'rhombicosidodecahedron', name: 'Rhombicosidodecahedron', make: () => hullSolid(P.rhombicosidodecahedron()) },
  { group: 'Archimedean', id: 'truncatedIcosidodecahedron', name: 'Truncated icosidodecahedron', make: () => hullSolid(P.truncatedIcosidodecahedron()) },
  { group: 'Archimedean', id: 'snubDodecahedron', name: 'Snub dodecahedron', make: () => hullSolid(P.snubDodecahedron()) },

  { group: 'Prisms & antiprisms', id: 'prism', name: 'n-gonal prism', params: [{ key: 'n', label: 'n', min: 3, max: 40, step: 1, default: 6 }], make: (p) => hullSolid(prism(p.n)) },
  { group: 'Prisms & antiprisms', id: 'antiprism', name: 'n-gonal antiprism', params: [{ key: 'n', label: 'n', min: 3, max: 40, step: 1, default: 6 }], make: (p) => hullSolid(antiprism(p.n)) },

  { group: 'Johnson', id: 'squarePyramid', name: 'Square pyramid (J1)', make: () => hullSolid([...signs([1, 1, 0]), [0, 0, SQ2]]) },
  { group: 'Johnson', id: 'pentagonalPyramid', name: 'Pentagonal pyramid (J2)', make: () => hullSolid(cap(P.icosahedron(), normalizeArr([0, 1, PHI]), 2)) },
  { group: 'Johnson', id: 'triangularCupola', name: 'Triangular cupola (J3)', make: () => hullSolid(cap(P.cuboctahedron(), normalizeArr([1, 1, 1]), 2)) },
  { group: 'Johnson', id: 'squareCupola', name: 'Square cupola (J4)', make: () => hullSolid(cap(P.rhombicuboctahedron(), [0, 0, 1], 2)) },
  { group: 'Johnson', id: 'pentagonalCupola', name: 'Pentagonal cupola (J5)', make: () => hullSolid(cap(P.rhombicosidodecahedron(), pentagonAxis(P.rhombicosidodecahedron()), 2)) },
  { group: 'Johnson', id: 'pentagonalRotunda', name: 'Pentagonal rotunda (J6)', make: () => { const p = P.icosidodecahedron(); const ax = pentagonAxis(p); return hullSolid(p.filter((v) => v[0] * ax[0] + v[1] * ax[1] + v[2] * ax[2] > -1e-9)); } },
  { group: 'Johnson', id: 'triangularBipyramid', name: 'Triangular bipyramid (J12)', make: () => hullSolid(bipyramid(3)) },
  { group: 'Johnson', id: 'pentagonalBipyramid', name: 'Pentagonal bipyramid (J13)', make: () => hullSolid(bipyramid(5)) },

  { group: 'Random', id: 'randomConvex', name: 'Random convex (points on sphere)', params: [
    { key: 'count', label: 'points', min: 4, max: 150, step: 1, default: 30 },
    { key: 'seed', label: 'shape seed', min: 1, max: 999999, step: 1, default: 1 },
  ], make: (p) => hullSolid(randomSphere(p.count, p.seed)) },
];

function normalizeArr(v) {
  const n = Math.hypot(...v);
  return v.map((x) => x / n);
}

/** Unit normal of one pentagonal face of the convex hull of `points`. */
function pentagonAxis(points) {
  const face = convexHull(points).find((f) => f.length === 5);
  const c = [0, 1, 2].map((k) => face.reduce((s, i) => s + points[i][k], 0) / 5);
  return normalizeArr(c);
}

export function findEntry(id) {
  return CATALOGUE.find((e) => e.id === id);
}
