// Small dependency-free vector / affine-transform helpers (pure functions,
// usable from Node tests). Vectors are plain [x, y, z] arrays.
// Affine transforms are 3x4 row-major arrays [r00,r01,r02,t0, r10,..,t1, r20,..,t2].

export const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
export const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
export const scale = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const cross = (a, b) => [
  a[1] * b[2] - a[2] * b[1],
  a[2] * b[0] - a[0] * b[2],
  a[0] * b[1] - a[1] * b[0],
];
export const norm = (a) => Math.hypot(a[0], a[1], a[2]);
export const normalize = (a) => {
  const n = norm(a);
  return n > 0 ? [a[0] / n, a[1] / n, a[2] / n] : [0, 0, 0];
};
export const dist = (a, b) => norm(sub(a, b));

export function centroid(points) {
  const c = [0, 0, 0];
  for (const p of points) { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; }
  return scale(c, 1 / points.length);
}

/** Newell's method: robust (unnormalised) normal of a planar polygon. */
export function newellNormal(points) {
  const n = [0, 0, 0];
  for (let i = 0; i < points.length; i++) {
    const p = points[i], q = points[(i + 1) % points.length];
    n[0] += (p[1] - q[1]) * (p[2] + q[2]);
    n[1] += (p[2] - q[2]) * (p[0] + q[0]);
    n[2] += (p[0] - q[0]) * (p[1] + q[1]);
  }
  return n;
}

export const IDENTITY = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0];

/** Compose affine transforms: (A ∘ B)(p) = A(B(p)). */
export function compose(A, B) {
  const R = new Array(12);
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 4; j++) {
      let s = 0;
      for (let k = 0; k < 3; k++) s += A[i * 4 + k] * B[k * 4 + j];
      if (j === 3) s += A[i * 4 + 3];
      R[i * 4 + j] = s;
    }
  }
  return R;
}

export function apply(M, p) {
  return [
    M[0] * p[0] + M[1] * p[1] + M[2] * p[2] + M[3],
    M[4] * p[0] + M[5] * p[1] + M[6] * p[2] + M[7],
    M[8] * p[0] + M[9] * p[1] + M[10] * p[2] + M[11],
  ];
}

/** Apply only the linear part (for directions / normals of rigid motions). */
export function applyLinear(M, v) {
  return [
    M[0] * v[0] + M[1] * v[1] + M[2] * v[2],
    M[4] * v[0] + M[5] * v[1] + M[6] * v[2],
    M[8] * v[0] + M[9] * v[1] + M[10] * v[2],
  ];
}

/** Rotation by angle theta (right-hand rule) about the line through point a with unit direction u. */
export function rotationAboutLine(a, u, theta) {
  const c = Math.cos(theta), s = Math.sin(theta), C = 1 - c;
  const [x, y, z] = u;
  const r = [
    c + x * x * C, x * y * C - z * s, x * z * C + y * s,
    y * x * C + z * s, c + y * y * C, y * z * C - x * s,
    z * x * C - y * s, z * y * C + x * s, c + z * z * C,
  ];
  // p' = R (p - a) + a  =>  t = a - R a
  const t = [
    a[0] - (r[0] * a[0] + r[1] * a[1] + r[2] * a[2]),
    a[1] - (r[3] * a[0] + r[4] * a[1] + r[5] * a[2]),
    a[2] - (r[6] * a[0] + r[7] * a[1] + r[8] * a[2]),
  ];
  return [r[0], r[1], r[2], t[0], r[3], r[4], r[5], t[1], r[6], r[7], r[8], t[2]];
}

/** Rotation (about the origin) that maps unit vector a onto unit vector b. */
export function rotationBetween(a, b) {
  const v = cross(a, b);
  const s = norm(v), c = dot(a, b);
  if (s < 1e-12) {
    if (c > 0) return IDENTITY.slice();
    // 180°: rotate about any axis perpendicular to a
    const p = Math.abs(a[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
    return rotationAboutLine([0, 0, 0], normalize(cross(a, p)), Math.PI);
  }
  return rotationAboutLine([0, 0, 0], scale(v, 1 / s), Math.atan2(s, c));
}

// ---- 2D helpers -----------------------------------------------------------

export function signedArea2(poly) {
  let a = 0;
  for (let i = 0; i < poly.length; i++) {
    const p = poly[i], q = poly[(i + 1) % poly.length];
    a += p[0] * q[1] - q[0] * p[1];
  }
  return a / 2;
}
