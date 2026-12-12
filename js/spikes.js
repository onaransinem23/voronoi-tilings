// "Spiked" polyhedra: raise a pyramid over every face (the Kleetope construction).
// The apex of the pyramid over face F is  c_F + h * n_F  (c_F = vertex centroid,
// n_F = outward unit normal), and F is replaced by one triangle per side of F.
// h is given in units of the mean edge length of the base solid.
//
// Stellation presets choose h so that the result is a classical stellation:
//  - 'smallStellated': each spike triangle over edge e of F lies in the plane of the
//     face G adjacent to F across e. Dodecahedron -> small stellated dodecahedron,
//     octahedron -> stella octangula.
//  - 'greatStellated': each spike triangle over edge e of F lies in the plane
//     perpendicular to the vertex v opposite e in the neighbouring face G and
//     passing through v's neighbours. Icosahedron -> great stellated dodecahedron.
import { add, scale, dot, normalize } from './geom.js';
import { buildMesh, meanEdgeLength } from './mesh.js';

export function kleetope({ vertices, faces }, hRel) {
  const mesh = buildMesh(vertices, faces);
  const h = hRel * meanEdgeLength(vertices, faces);
  const vs = vertices.slice();
  const fs = [];
  const faceGroup = []; // base face each new triangle came from (used for colouring)
  faces.forEach((f, fi) => {
    const apex = vs.length;
    vs.push(add(mesh.centroids[fi], scale(mesh.normals[fi], h)));
    for (let i = 0; i < f.length; i++) { fs.push([f[i], f[(i + 1) % f.length], apex]); faceGroup.push(fi); }
  });
  return { vertices: vs, faces: fs, faceGroup, baseSides: faces.map((f) => f.length) };
}

/** Spike height (in mean-edge-length units) realising a stellation preset, computed on face 0. */
export function presetHeight({ vertices, faces }, preset) {
  const mesh = buildMesh(vertices, faces);
  const F = 0;
  const e = mesh.faceEdges[F][0];
  const G = mesh.edges[e].f[0] === F ? mesh.edges[e].f[1] : mesh.edges[e].f[0];
  const cF = mesh.centroids[F], nF = mesh.normals[F];
  const a = vertices[mesh.edges[e].v[0]];
  let h;
  if (preset === 'smallStellated') {
    const nG = mesh.normals[G];
    h = (dot(nG, a) - dot(nG, cF)) / dot(nG, nF);
  } else if (preset === 'greatStellated') {
    const [p, q] = mesh.edges[e].v;
    const v = faces[G].find((x) => x !== p && x !== q);
    const vhat = normalize(vertices[v]);
    h = (dot(a, vhat) - dot(cF, vhat)) / dot(nF, vhat);
  } else {
    throw new Error(`unknown preset ${preset}`);
  }
  return h / meanEdgeLength(vertices, faces);
}
