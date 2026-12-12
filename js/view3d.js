// Three.js view: coloured Voronoi cells on the polyhedron, cell boundaries and polyhedron
// edges as thin ribbons lying on the faces, seeds as spheres, optional Delaunay dual.
// Trackball camera (TrackballControls).
import * as THREE from 'three';
import { TrackballControls } from 'three/addons/controls/TrackballControls.js';
import { sub, add, scale, cross, normalize } from './geom.js';
import { pathFromSeed, dualEdges } from './voronoi.js';

const LIFT = 4e-4; // offset of overlays along the face normal (circumradius = 1)

export class View3D {
  constructor(container) {
    this.container = container;
    this.renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
    this.renderer.setPixelRatio(window.devicePixelRatio);
    this.renderer.setClearColor(0xeef0f3, 1);
    container.appendChild(this.renderer.domElement);
    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(35, 1, 0.01, 100);
    this.scene.add(this.camera);
    this.scene.add(new THREE.HemisphereLight(0xffffff, 0xd8d8d8, 2.3));
    const key = new THREE.DirectionalLight(0xffffff, 0.9);
    key.position.set(1, 2, 3);
    this.camera.add(key);

    this.controls = new TrackballControls(this.camera, this.renderer.domElement);
    this.controls.rotateSpeed = 3.0;
    this.controls.zoomSpeed = 1.2;
    this.controls.panSpeed = 0.8;
    this.controls.staticMoving = true;
    this.controls.minDistance = 1.2;
    this.controls.maxDistance = 20;
    this.resetCamera();

    this.cellMat = new THREE.MeshLambertMaterial({ vertexColors: true, polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 });
    this.boundaryMat = new THREE.MeshBasicMaterial({ color: 0x5a5a66, side: THREE.DoubleSide });
    this.edgeMat = new THREE.MeshBasicMaterial({ color: 0x9aa0ad, side: THREE.DoubleSide, transparent: true, opacity: 0.6 });
    this.seedMat = new THREE.MeshPhongMaterial({ color: 0xf0c03a, emissive: 0x4a3400, specular: 0xfff2b0, shininess: 60 });
    this.seedRingMat = new THREE.MeshBasicMaterial({ color: 0x8a6a10, side: THREE.BackSide });
    this.dualMat = new THREE.MeshLambertMaterial({ color: 0xd62828 });
    this.objects = {};

    new ResizeObserver(() => this.resize()).observe(container);
    this.resize();
    const loop = () => { this.controls.update(); this.renderer.render(this.scene, this.camera); requestAnimationFrame(loop); };
    loop();
  }

  resetCamera() {
    this.camera.position.set(2.2, 1.6, 3.0);
    this.camera.up.set(0, 1, 0);
    this.controls.target.set(0, 0, 0);
    this.camera.lookAt(0, 0, 0);
  }

  resize() {
    const w = this.container.clientWidth || 1, h = this.container.clientHeight || 1;
    this.renderer.setSize(w, h);
    this.camera.aspect = w / h;
    this.camera.updateProjectionMatrix();
    this.controls.handleResize();
  }

  replace(name, obj) {
    const old = this.objects[name];
    if (old) { this.scene.remove(old); old.geometry?.dispose(); }
    this.objects[name] = obj;
    if (obj) this.scene.add(obj);
  }

  /**
   * S: surface, D: diagram, colors: array of THREE.Color per seed,
   * opt: { showSeeds, showBoundaries, showEdges, showDual, lineWidth, seedSize }
   */
  draw(S, D, colors, opt) {
    // cells
    const pos = [], col = [], nrm = [];
    for (const pc of D.pieces) {
      const P = pc.poly, c = colors[pc.seed], n = S.faces[pc.f].n;
      for (let i = 1; i + 1 < P.length; i++) {
        for (const p of [P[0], P[i], P[i + 1]]) { pos.push(p[0], p[1], p[2]); col.push(c.r, c.g, c.b); nrm.push(n[0], n[1], n[2]); }
      }
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
    g.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
    g.setAttribute('normal', new THREE.Float32BufferAttribute(nrm, 3));
    this.replace('cells', new THREE.Mesh(g, this.cellMat));

    const w = 0.006 * opt.lineWidth;
    this.replace('boundaries', opt.showBoundaries ? new THREE.Mesh(ribbons(D.boundaries.map((b) => [b.a, b.b, S.faces[b.f].n]), w, 2 * LIFT), this.boundaryMat) : null);

    if (opt.showEdges) {
      const segs = [];
      S.faces.forEach((F) => {
        const m = F.verts.length;
        for (let i = 0; i < m; i++) {
          const a = S.V[F.verts[i]], b = S.V[F.verts[(i + 1) % m]];
          // half-ribbon on the inside of this face
          const inward = normalize(cross(F.n, sub(b, a)));
          const hw = 0.5 * w;
          segs.push([add(a, scale(inward, hw)), add(b, scale(inward, hw)), F.n]);
        }
      });
      this.replace('edges', new THREE.Mesh(ribbons(segs, w, LIFT), this.edgeMat));
    } else this.replace('edges', null);

    // seeds
    if (opt.showSeeds) {
      const r = 0.016 * opt.seedSize;
      const geo = new THREE.SphereGeometry(r, 14, 10);
      const mesh = new THREE.InstancedMesh(geo, this.seedMat, D.seeds.length);
      const M = new THREE.Matrix4();
      D.seeds.forEach((s, i) => { M.makeTranslation(s.p[0], s.p[1], s.p[2]); mesh.setMatrixAt(i, M); });
      mesh.instanceMatrix.needsUpdate = true;
      this.replace('seeds', mesh);
      const ring = new THREE.InstancedMesh(new THREE.SphereGeometry(r * 1.35, 14, 10), this.seedRingMat, D.seeds.length);
      D.seeds.forEach((s, i) => { M.makeTranslation(s.p[0], s.p[1], s.p[2]); ring.setMatrixAt(i, M); });
      ring.instanceMatrix.needsUpdate = true;
      this.replace('seedRings', ring);
    } else { this.replace('seeds', null); this.replace('seedRings', null); }

    // Delaunay dual: seed -> midpoint of the shared boundary -> other seed, along the surface
    if (opt.showDual) {
      const segs = [];
      for (const e of dualEdges(D)) {
        for (const i of [e.i, e.j]) {
          const path = pathFromSeed(S, D, i, e.m, 10);
          for (let k = 0; k + 1 < path.length; k++) {
            const n = S.faces[path[k].f].n;
            segs.push([add(path[k].p, scale(n, 3 * LIFT)), add(path[k + 1].p, scale(n, 3 * LIFT))]);
          }
        }
      }
      this.replace('dual', tubes(segs, 0.0045 * opt.lineWidth, this.dualMat));
    } else this.replace('dual', null);
  }

  pngBlob() {
    this.renderer.render(this.scene, this.camera);
    return new Promise((res) => this.renderer.domElement.toBlob(res, 'image/png'));
  }
}

/** Flat quads of width w centred on each segment [a, b] in the plane with normal n, lifted by `lift`. */
function ribbons(segs, w, lift) {
  const pos = [];
  for (const [a, b, n] of segs) {
    const d = sub(b, a);
    const L = Math.hypot(d[0], d[1], d[2]);
    if (L < 1e-12) continue;
    const t = scale(d, 1 / L);
    const side = scale(normalize(cross(n, d)), w / 2);
    const up = scale(n, lift);
    // extend by w/2 so consecutive segments join without gaps
    const a2 = add(add(a, scale(t, -w / 2)), up), b2 = add(add(b, scale(t, w / 2)), up);
    const p = [add(a2, side), add(b2, side), add(b2, scale(side, -1)), add(a2, scale(side, -1))];
    for (const q of [p[0], p[1], p[2], p[0], p[2], p[3]]) pos.push(q[0], q[1], q[2]);
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3));
  return g;
}

/** Instanced thin cylinders for 3D segments. */
function tubes(segs, r, mat) {
  const geo = new THREE.CylinderGeometry(r, r, 1, 6, 1, false);
  geo.translate(0, 0.5, 0);
  const mesh = new THREE.InstancedMesh(geo, mat, Math.max(1, segs.length));
  const M = new THREE.Matrix4(), Q = new THREE.Quaternion(), Y = new THREE.Vector3(0, 1, 0), D = new THREE.Vector3();
  segs.forEach(([a, b], i) => {
    D.set(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    const L = D.length() || 1e-9;
    Q.setFromUnitVectors(Y, D.normalize());
    M.compose(new THREE.Vector3(a[0], a[1], a[2]), Q, new THREE.Vector3(1, L, 1));
    mesh.setMatrixAt(i, M);
  });
  mesh.count = segs.length;
  mesh.instanceMatrix.needsUpdate = true;
  return mesh;
}
