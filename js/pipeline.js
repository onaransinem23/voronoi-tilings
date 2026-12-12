// Glue: catalogue entry + parameters + spike height -> validated mesh.
import { findEntry } from './polyhedra.js';
import { normalizeSolid, buildMesh } from './mesh.js';
import { kleetope, presetHeight } from './spikes.js';

export function baseSolid(id, params = {}) {
  const entry = findEntry(id);
  if (!entry) throw new Error(`unknown polyhedron ${id}`);
  const base = entry.base ? findEntry(entry.base) : entry;
  const p = {};
  for (const d of base.params || []) p[d.key] = params[d.key] ?? d.default;
  return normalizeSolid(base.make(p));
}

/** Default spike height for an entry (0 for unspiked entries). */
export function defaultSpikeHeight(id) {
  const entry = findEntry(id);
  if (!entry.spike) return 0;
  if (entry.spike === 'custom') return entry.spikeHeight;
  return presetHeight(baseSolid(id), entry.spike);
}

export function buildSolidMesh(id, params = {}, spikeHeight = 0) {
  let solid = baseSolid(id, params);
  if (spikeHeight !== 0) solid = kleetope(solid, spikeHeight);
  const mesh = buildMesh(solid.vertices, solid.faces);
  // colouring metadata: which original face each face belongs to, and that face's side count
  mesh.faceGroup = solid.faceGroup || solid.faces.map((_, i) => i);
  mesh.groupSides = solid.baseSides || solid.faces.map((f) => f.length);
  if (mesh.euler !== 2) throw new Error(`Euler characteristic ${mesh.euler} != 2`);
  return mesh;
}
