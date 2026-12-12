# Voronoi Tilings of Polyhedra — project context

Living documentation for humans and AI agents. Read this first, then the source.
Last updated: 2026-12-12. Standalone project (own repository). It started inside the
`polyhedra-unfolding` repo; the solid catalogue and geometry helpers (`js/polyhedra.js`, `hull.js`,
`mesh.js`, `pipeline.js`, `spikes.js`, `geom.js`, `rng.js`) are copies of that project's modules.

## 1. Goals and requirements

A self-contained static web page (HTML/CSS/vanilla JS + Three.js, no build step needed to *use* it,
works from `file://` and on GitHub Pages) that visualises **Voronoi tilings of polyhedral surfaces**.

| Requirement (owner, 2026-12-12) | Status |
|---|---|
| Choose a polyhedron from a list: Platonic solids and truncated/Archimedean solids | done (5 Platonic + 13 Archimedean) |
| Choose between different tiling methods | done: 3 distances × 5 seed placements, Lloyd relaxation |
| 3D view that plays as an animation, with a draggable slider | done: timeline = Lloyd iterations, play/pause, speed, loop, smooth in-between frames |
| Trackball-style camera | done (`TrackballControls`) |
| Vanilla JS + WebGL/Three.js, self-contained, hosted on github.io | done (bundle `dist/app.js`, single file `dist/voronoi-tilings.html`) |
| Density control (owner, 2026-12-12) | done: "Density" = number of seeds (random/Fibonacci) or subdivision level k (face/vertex/edge placements: grid of each face fanned and split k×k) |
| "Mesh" control looked broken (owner) | removed: the helper-mesh resolution is now automatic (≈30 mesh triangles per cell, 3–20 subdivisions per edge); it never changed the result |
| Every face gets at least one cell (owner) | done: "At least one cell per face" (default on) adds a seed inside each face without one, and pins one seed per face during Lloyd (centroid clamped into its face) |
| Pastel colours (owner) | done: pastel cell / area / neighbour palettes, softer lighting and lines; gold seeds (owner request) |
| "Random seed" seemed to do nothing (owner) | fixed: renamed "Random #"; it now also rotates the Fibonacci spiral (uniform random rotation); hidden with a hint for face/vertex/edge seeds when Jitter = 0 (nothing random there) |
| Maintain this PROJECT.md | ongoing |

Defaults agreed with the owner (all proposed defaults accepted): seed placements random / Fibonacci /
face centres / vertices / edge midpoints with count + RNG seed (+ jitter); distances geodesic,
spherical projection, Euclidean-restricted; animation = Lloyd relaxation; overlays: cell colours,
seeds, Delaunay dual, polyhedron edges, stats panel; Reset-all; PNG export. The owner publishes it
as its own project (separate repo), not inside the unfolding repo. Owner preferences from the earlier app: page must work when opened from disk; a
"Reset all" that restores every setting; ask before pushing / merging / opening a PR.

## 2. Mathematics

**Surface.** Convex polyhedron P (circumradius 1, centred at the vertex centroid), faces planar and
convex, CCW from outside. Seeds s₁…s_N are points of ∂P. The Voronoi cell of sᵢ is
Vᵢ = {x ∈ ∂P : d(x, sᵢ) ≤ d(x, sⱼ) ∀j} for one of three distances:

1. **Geodesic** d_g: length of the shortest path on ∂P. On a convex polyhedron every vertex has
   positive curvature, so shortest paths never pass through a vertex; a shortest path is a
   straight segment in the unfolding of the faces it crosses (Mitchell–Mount–Papadimitriou 1987).
2. **Spherical projection** d_s(x, s) = ∠(x, s) seen from the centre, i.e. the spherical Voronoi
   diagram of the centrally projected seeds, pulled back to ∂P.
3. **Euclidean restricted** d_e(x, s) = |x − s| in ℝ³, restricted to ∂P (restricted Voronoi
   diagram, Edelsbrunner–Shah 1994).

**Key fact used everywhere: all cells are polygons on each face.** Each distance is the lower
envelope of "generator" functions whose pairwise differences are *affine* on a face:
- Euclidean: val = |x − s|², differences affine in ℝ³ (bisector planes).
- Spherical: val = −x·ŝ (ŝ = s/|s|); for fixed x this orders seeds by angle; bisectors are planes
  through the origin.
- Geodesic: one generator per *window image* I (the unfolded image of a seed in the plane of a face,
  valid inside a visibility cone); val = |x − I|², differences affine in the face plane.
So the diagram is computed **exactly** (up to floating point) by clipping with half-planes, at any
mesh resolution. The helper mesh only localises the computation (speed); its resolution is chosen
automatically from the seed count (`autoRes` in main.js) and does not change the result (tested: areas at mesh 5 vs 17 agree to 1e-9 for all three methods).

**Exact geodesics** (`js/geodesic.js`): continuous Dijkstra with windows (Chen–Han 1990 /
Xin–Wang ICH 2009 style) specialised to convex P (no pseudo-sources). A window = an interval [q₀,q₁]
of an edge, the face it enters, the seed's image I in that face's plane, and the rigid motion T from
the seed's chart to that plane. Propagation into the next face = rotation about the shared edge
(`hingeRotation`); the visible part of each further edge is the intersection with the cone
(I; q₀, q₁). All seeds propagate together in order of min distance. **Pruning**: per polyhedron
vertex an upper bound ub(v) of the nearest-seed distance (from every window that sees v); a window is
dropped if its minimum distance exceeds max_{p∈window} min(ub(a)+|a−p|, ub(b)+|b−p|) (sound by the
triangle inequality; the max of this concave function is computed in closed form). Every window that
enters a face is kept as a generator of that face; seeds lying on an edge/vertex start in every face
containing them.

**Cells** (`js/voronoi.js`, `computeVoronoi`): faces are fanned from their centroid and each fan
triangle split into `res²` triangles. For each fine triangle T (centroid c, circumradius r):
- *Candidates* are generators that can be nearest somewhere in T, via necessary conditions:
  Euclidean |c−s| ≤ min_h|c−h| + 2r; spherical c·ŝ ≥ max_h c·ĥ − 2r; geodesic: cone meets T and
  |c−I| − r ≤ d_g(c) + r (d_g is 1-Lipschitz). Then candidates *dominated* by a candidate valid on all
  of T (no worse at the 3 corners ⇒ no worse on T, by affinity) are dropped.
- Geodesic only, and only if candidates belong to ≥ 2 seeds: T is split along the candidates' cone
  boundary lines, so each part has a fixed set of valid generators.
- Each part is clipped (Sutherland–Hodgman) to {val_g − val_h ≤ 0} for every pair → convex pieces.
  Clip edges between different seeds are cell boundaries. Boundaries that coincide with mesh edges
  (symmetric configurations) are found by matching piece edges on both sides.

**Lloyd relaxation** (`lloydStep`), seeds → centroids of their cells, energy E = Σᵢ ∫_{Vᵢ} d(x,sᵢ)² dA:
- Euclidean: constrained CVT (Du–Gunzburger–Ju 2003): 3D centroid, then the closest point of ∂P.
  Energy is guaranteed non-increasing. Note: symmetric vertex / edge-midpoint seeds are *not* fixed
  points (the closest surface point to the 3D centroid is not the vertex) — correct behaviour.
- Spherical: spherical centroid of the projected cell (Σ Ω·ĉ over pieces, Ω = solid angle,
  Van Oosterom–Strackee), projected back centrally. Energy shown = chordal ∫|x̂ − ŝ|² dΩ on the unit
  sphere (what this Lloyd step decreases).
- Geodesic: centroid in the seed's **exponential-map chart**: every piece is mapped back by T⁻¹ into
  the plane of the seed's face (the cell "unfolded around its seed", the source unfolding, which does
  not overlap). For a seed on a vertex with angle sum Θ < 2π the polar angle is rescaled by 2π/Θ.
  The planar centroid is mapped back along the straight ray from the seed (exact geodesic). This is
  our choice of intrinsic centroid (an approximation of the Riemannian/Karcher centroid); energy has
  been non-increasing in all tests.
**One cell per face** (option, default on): random placement draws one uniform point inside every
face first, other placements add the face centre to faces without an interior seed (seeds on edges or
vertices do not count). `pinSeeds` marks the first interior seed of each face; `lloydStep(S, D,
pinned)` clamps a pinned seed's new position to the closest point of its face, nudged 1e-6 towards
the face centre. This is a constrained Lloyd iteration (energy may decrease less).
**Delaunay dual**: for neighbouring cells i, j the point m of their common boundary nearest to the
seeds; geodesic: the two paths seed→m are true shortest paths (straight in the chart), others: the 3D
chord projected onto ∂P.

## 3. Architecture and code organisation

```
index.html          UI; loads dist/app.js (classic script, works from file://)
css/style.css
js/surface.js       buildSurface(id, res): faces (plane, 2D frame), fine mesh, closest point,
                    radial projection, contact (face/edge/vertex), solid angle
js/seeds.js         PLACEMENTS, makeSeeds (random by area, Fibonacci, faces, vertices, edges, jitter)
js/geodesic.js      window propagation: geodesicGenerators, seedChart, nearestGenerator, inCone
js/voronoi.js       METHODS, computeVoronoi, lloydStep, interpolateSeed, dualEdges, pathFromSeed
js/view3d.js        Three.js scene: cells, boundary/edge ribbons, seed spheres, dual tubes, PNG
js/main.js          state + DEFAULTS, timeline (frames cache), stats, energy chart, URL hash, wiring
js/polyhedra.js     CATALOGUE of solids (convex hulls of standard coordinates; only the Platonic
                    and Archimedean groups are offered); hull.js, mesh.js, pipeline.js, spikes.js,
                    geom.js, rng.js support it (copied from the polyhedra-unfolding project)
vendor/three/       Three.js r187 + TrackballControls (MIT)
tools/build.mjs     esbuild bundle -> dist/app.js and dist/voronoi-tilings.html (single file)
tests/run-tests.mjs Node test suite (math core)
dist/               built files, committed
```
Non-obvious choices:
- Browsers block ES modules on `file://`, so the page loads a bundle. **Run `npm run build`
  after every change in `js/`, `css/` or `index.html`** and commit `dist/` (the test suite fails if the bundle is older than the sources).
- All math modules are DOM-free and run in Node.
- Timeline: `frames[k]` = seeds + diagram after k Lloyd steps, computed lazily and cached until a
  seed/method/solid/mesh setting changes. Fractional t with "smooth" on: seeds are interpolated
  (lerp + projection back to ∂P) and the diagram is recomputed for that frame (not cached).
- Lines are flat ribbons in the face planes (WebGL ignores line width); polyhedron edges are
  half-ribbons inside each face; dual edges are instanced cylinders.
- State is mirrored in the URL hash (only non-default values). Reset all restores `DEFAULTS`,
  stops playback, resets the camera.

## 4. Testing and correctness criteria

`npm test` (= `node tests/run-tests.mjs`). Currently **1018/1018 pass**:
- fine mesh area = surface area; all seed placements, radial and closest-point projections lie on ∂P;
- geodesics: cube top→bottom centre = 2 edge lengths; vertex chart angle 3π/2 on the cube;
  symmetry d(p,q) = d(q,p) to 1e-12 (incl. seeds on vertices/edges); d(p,p) = 0; d_g ≥ |p−q|;
  same face ⇒ straight segment; adjacent faces ⇒ never longer than the best path through the common
  edge (and equal for most pairs);
- all 18 solids × 3 methods: cells partition ∂P (Σ area = area to 1e-9), no empty cells, coverage;
  geodesic cells agree with brute-force per-seed nearest distance (misfiled area < 1e-9·area);
- exactness: cell areas identical at mesh 5 and 17 (all methods);
- Platonic solids with face / vertex / edge-midpoint seeds: all cells equal area and have the right
  number of neighbours (face degree / vertex degree / 4); face and vertex seeds are Lloyd fixed
  points (geodesic, spherical);
- Lloyd: seeds stay on ∂P; energy non-increasing and reduced > 20 % in 12 steps (all methods, tested
  solids);
- dual paths lie on ∂P and are shortest paths (distance from the seed grows linearly along them);
- denser symmetric placements (levels 2, 3) give distinct seeds on ∂P; "one cell per face" covers
  every face and is kept through 15 Lloyd steps (all methods);
- bundle newer than sources.
Browser smoke test: headless Chromium (Playwright, `--use-angle=swiftshader`) on `file://…/index.html`
and on `dist/voronoi-tilings.html`: no console errors, stats populated, screenshots checked.

## 5. Running and deploying

- Use: open `index.html` or `dist/voronoi-tilings.html` directly; no server needed.
- Develop: `npm install`, edit, `npm run build`, reload; `npm test`.
- Deploy: push to a GitHub repo, Settings → Pages → deploy from `main` / root (`.nojekyll` present;
  on a free plan the repo must be public). The app is at `https://<user>.github.io/<repo>/`.

## 6. Known limitations / open questions

- Only convex polyhedra (geodesic code assumes no shortest path passes through a vertex). The copied
  catalogue also contains spiked solids, prisms, Johnson and random solids; only Platonic and
  Archimedean are offered (the convex ones would work; spiked ones would not).
- Geodesic Lloyd uses the exponential-map-chart centroid, not the exact Karcher mean; for very few
  seeds (cells wrapping around, cut locus inside a cell) the chart centroid can fall outside the
  unfolded cell and is then clamped to the nearest point of the cell.
- When all candidates in a mesh triangle belong to one seed, cone lines are not split (only
  matters for which window image a piece is attributed to near a seed's own cut locus; cell shapes
  are unaffected).
- Spherical/Euclidean candidate search is O(triangles × N); fine up to ~1000 seeds.
- Energy is not comparable across methods (different distances / measures).

## 7. Development plan

Done: everything in §1, test suite, headless browser checks.
Ideas: other relaxations (e.g. centroidal power diagrams, blue-noise), seed picking by clicking,
exporting cells as SVG nets (combine with the unfolding app), cut-locus overlay, Johnson solids.
