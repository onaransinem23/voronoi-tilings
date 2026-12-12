// Seed (generator) placement on the surface. Every seed is { p: [x, y, z], f: face index }.
import { makeRng } from './rng.js';
import { sub, add, scale, normalize } from './geom.js';
import { closestSurfacePoint, radialProject, triArea } from './surface.js';

export const PLACEMENTS = [
  { id: 'random', name: 'Random (uniform by area)', counted: true },
  { id: 'fibonacci', name: 'Fibonacci spiral (projected)', counted: true },
  { id: 'faces', name: 'Face centres', counted: false },
  { id: 'vertices', name: 'Vertices', counted: false },
  { id: 'edges', name: 'Edge midpoints', counted: false },
];

const GOLDEN_ANGLE = Math.PI * (3 - Math.sqrt(5));

/**
 * opts: { placement, count, rngSeed, jitter }   jitter is in units of the mean edge length.
 */
export function makeSeeds(S, opts) {
  const rng = makeRng(opts.rngSeed);
  let seeds;
  switch (opts.placement) {
    case 'random': seeds = randomSeeds(S, opts.count, rng); break;
    case 'fibonacci': {
      seeds = [];
      const N = opts.count;
      for (let i = 0; i < N; i++) {
        const z = 1 - (2 * i + 1) / N, r = Math.sqrt(Math.max(0, 1 - z * z)), phi = i * GOLDEN_ANGLE;
        seeds.push(radialProject(S, [r * Math.cos(phi), r * Math.sin(phi), z]));
      }
      break;
    }
    case 'faces': seeds = S.faces.map((F, f) => ({ p: F.c.slice(), f })); break;
    case 'vertices': seeds = S.V.map((v, i) => ({ p: v.slice(), f: S.faces.findIndex((F) => F.verts.includes(i)) })); break;
    case 'edges': seeds = S.mesh.edges.map((e) => ({ p: scale(add(S.V[e.v[0]], S.V[e.v[1]]), 0.5), f: e.f[0] })); break;
    default: throw new Error(`unknown placement ${opts.placement}`);
  }
  if (opts.jitter > 0) {
    const amp = opts.jitter * S.meanEdge;
    seeds = seeds.map((s) => {
      // random direction, random length in [0, amp], then back onto the surface
      const d = normalize([rng() * 2 - 1, rng() * 2 - 1, rng() * 2 - 1]);
      return closestSurfacePoint(S, add(s.p, scale(d, amp * rng())));
    });
  }
  return seeds;
}

function randomSeeds(S, N, rng) {
  // all fan triangles with cumulative areas
  const tris = [];
  let total = 0;
  S.faces.forEach((F, f) => {
    const m = F.verts.length;
    for (let i = 0; i < m; i++) {
      const b = S.V[F.verts[i]], c = S.V[F.verts[(i + 1) % m]];
      total += triArea(F.c, b, c);
      tris.push({ a: F.c, b, c, f, cum: total });
    }
  });
  const out = [];
  for (let k = 0; k < N; k++) {
    const x = rng() * total;
    let lo = 0, hi = tris.length - 1;
    while (lo < hi) { const mid = (lo + hi) >> 1; if (tris[mid].cum < x) lo = mid + 1; else hi = mid; }
    const T = tris[lo];
    let r1 = rng(), r2 = rng();
    if (r1 + r2 > 1) { r1 = 1 - r1; r2 = 1 - r2; }
    out.push({ p: add(T.a, add(scale(sub(T.b, T.a), r1), scale(sub(T.c, T.a), r2))), f: T.f });
  }
  return out;
}

/** Number of seeds a placement produces (for display). */
export function seedCount(S, opts) {
  switch (opts.placement) {
    case 'faces': return S.faces.length;
    case 'vertices': return S.V.length;
    case 'edges': return S.mesh.edges.length;
    default: return opts.count;
  }
}
