// Seed (generator) placement on the surface. Every seed is { p: [x, y, z], f: face index }.
import { makeRng } from './rng.js';
import { sub, add, scale, normalize } from './geom.js';
import { closestSurfacePoint, radialProject, triArea, contact } from './surface.js';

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
    case 'random':
      seeds = opts.perFace
        ? [...S.faces.map((_, f) => randomInFace(S, f, rng)), ...randomSeeds(S, Math.max(0, opts.count - S.faces.length), rng)]
        : randomSeeds(S, opts.count, rng);
      break;
    case 'fibonacci': {
      seeds = [];
      const N = opts.count;
      const R = randomRotation(rng); // the random number turns the whole spiral
      for (let i = 0; i < N; i++) {
        const z = 1 - (2 * i + 1) / N, r = Math.sqrt(Math.max(0, 1 - z * z)), phi = i * GOLDEN_ANGLE;
        seeds.push(radialProject(S, R([r * Math.cos(phi), r * Math.sin(phi), z])));
      }
      break;
    }
    case 'faces': case 'vertices': case 'edges':
      seeds = (opts.level || 1) > 1 ? gridSeeds(S, opts.placement, opts.level) : baseSeeds(S, opts.placement);
      break;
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
  if (opts.perFace) {
    // every face must contain a seed in its interior (a seed on an edge or vertex does not count)
    const has = new Uint8Array(S.faces.length);
    for (const s of seeds) if (contact(S, s.p, s.f).type === 'face') has[s.f] = 1;
    S.faces.forEach((F, f) => { if (!has[f]) seeds.push(opts.placement === 'random' ? randomInFace(S, f, rng) : { p: F.c.slice(), f }); });
  }
  return seeds;
}

/** Uniform random point in the interior of face f. */
function randomInFace(S, f, rng) {
  const F = S.faces[f], m = F.verts.length;
  const areas = [];
  let tot = 0;
  for (let i = 0; i < m; i++) { tot += triArea(F.c, S.V[F.verts[i]], S.V[F.verts[(i + 1) % m]]); areas.push(tot); }
  const x = rng() * tot;
  const i = areas.findIndex((a) => a >= x);
  const B = S.V[F.verts[i]], C = S.V[F.verts[(i + 1) % m]];
  let r1 = rng(), r2 = rng();
  if (r1 + r2 > 1) { r1 = 1 - r1; r2 = 1 - r2; }
  // keep away from the boundary by a hair so the seed is strictly inside
  r1 *= 0.999; r2 *= 0.999;
  return { p: add(F.c, add(scale(sub(B, F.c), r1), scale(sub(C, F.c), r2))), f };
}

/** Uniformly random rotation (Shoemake's quaternion method) as a function on vectors. */
function randomRotation(rng) {
  const u1 = rng(), u2 = rng() * 2 * Math.PI, u3 = rng() * 2 * Math.PI;
  const a = Math.sqrt(1 - u1), b = Math.sqrt(u1);
  const [x, y, z, w] = [a * Math.sin(u2), a * Math.cos(u2), b * Math.sin(u3), b * Math.cos(u3)];
  return (v) => {
    // v' = q v q*
    const tx = 2 * (y * v[2] - z * v[1]), ty = 2 * (z * v[0] - x * v[2]), tz = 2 * (x * v[1] - y * v[0]);
    return [v[0] + w * tx + (y * tz - z * ty), v[1] + w * ty + (z * tx - x * tz), v[2] + w * tz + (x * ty - y * tx)];
  };
}

function baseSeeds(S, placement) {
  if (placement === 'faces') return S.faces.map((F, f) => ({ p: F.c.slice(), f }));
  if (placement === 'vertices') return S.V.map((v, i) => ({ p: v.slice(), f: S.faces.findIndex((F) => F.verts.includes(i)) }));
  return S.mesh.edges.map((e) => ({ p: scale(add(S.V[e.v[0]], S.V[e.v[1]]), 0.5), f: e.f[0] }));
}

/**
 * Denser symmetric seeds: fan every face from its centre and split each fan triangle into k²
 * triangles; seeds are the grid vertices ('vertices'), the small-triangle centres ('faces') or the
 * grid-edge midpoints ('edges'). Respects the full symmetry of the solid.
 */
function gridSeeds(S, placement, k) {
  const out = [], seen = new Set();
  const push = (p, f) => { const key = p.map((x) => Math.round(x * 1e7)).join(','); if (!seen.has(key)) { seen.add(key); out.push({ p, f }); } };
  S.faces.forEach((F, f) => {
    const m = F.verts.length;
    for (let s = 0; s < m; s++) {
      const A = F.c, B = S.V[F.verts[s]], C = S.V[F.verts[(s + 1) % m]];
      const P = (i, j) => add(A, add(scale(sub(B, A), i / k), scale(sub(C, A), j / k)));
      const mid = (a, b) => scale(add(a, b), 0.5);
      const tri = (a, b, c) => scale(add(add(a, b), c), 1 / 3);
      for (let i = 0; i <= k; i++) {
        for (let j = 0; i + j <= k; j++) {
          if (placement === 'vertices') push(P(i, j), f);
          if (i + j < k) {
            const a = P(i, j), b = P(i + 1, j), c = P(i, j + 1);
            if (placement === 'faces') { push(tri(a, b, c), f); if (i + j + 1 < k) push(tri(b, P(i + 1, j + 1), c), f); }
            if (placement === 'edges') { push(mid(a, b), f); push(mid(b, c), f); push(mid(c, a), f); }
          }
        }
      }
    }
  });
  return out;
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
    case 'faces': case 'vertices': case 'edges': return makeSeeds(S, { ...opts, jitter: 0 }).length;
    default: return opts.perFace ? Math.max(opts.count, S.faces.length) : opts.count;
  }
}
