import test from 'node:test';
import assert from 'node:assert/strict';
import {
  SCENES,
  applySO4Step,
  cameraFrame,
  composeCurrentFrame,
  embeddingMatrix,
  getSceneObjects,
  identity4,
  isAnimatedScene,
  planeRotation4,
  traceRay4D,
} from '../docs/optics.js';

function det4(m) {
  // Column-major 4x4 determinant via cofactor expansion along row 0
  const at = (r, c) => m[c * 4 + r];
  const det3 = (a, b, c, d, e, f, g, h, i) =>
    a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
  let sum = 0;
  for (let c = 0; c < 4; c++) {
    const cols = [0, 1, 2, 3].filter((k) => k !== c);
    const minor = det3(
      at(1, cols[0]), at(1, cols[1]), at(1, cols[2]),
      at(2, cols[0]), at(2, cols[1]), at(2, cols[2]),
      at(3, cols[0]), at(3, cols[1]), at(3, cols[2]),
    );
    sum += (c % 2 === 0 ? 1 : -1) * at(0, c) * minor;
  }
  return sum;
}

function assertSO4(m, msg) {
  for (let i = 0; i < 4; i++) {
    for (let j = 0; j < 4; j++) {
      let dot = 0;
      for (let r = 0; r < 4; r++) dot += m[i * 4 + r] * m[j * 4 + r];
      assert.ok(Math.abs(dot - (i === j ? 1 : 0)) < 1e-5, `${msg}: col ${i}·${j} = ${dot}`);
    }
  }
  assert.ok(Math.abs(det4(m) - 1) < 1e-5, `${msg}: det = ${det4(m)}`);
}

test('embeddingMatrix matches original single-plane formula when frame is null', () => {
  const tilt = Math.PI / 10;
  const cz = Math.cos(tilt), sz = Math.sin(tilt);
  const angle = 0.63;
  const c = Math.cos(angle), s = Math.sin(angle);
  const got = embeddingMatrix({ plane: 'xw', angle, frame: null });
  for (let i = 0; i < 4; i++) {
    const p = [Number(i === 0), Number(i === 1), Number(i === 2), Number(i === 3)];
    const b = [p[0], p[1], cz * p[2] - sz * p[3], sz * p[2] + cz * p[3]];
    const a = b[0], w = b[3];
    b[0] = c * a - s * w;
    b[3] = s * a + c * w;
    for (let r = 0; r < 4; r++) {
      assert.equal(got[4 * i + r], Math.fround(b[r]));
    }
  }
  assertSO4(got, 'baseline embedding');
});

test('composeCurrentFrame and applySO4Step stay in SO(4)', () => {
  let f = identity4();
  f = composeCurrentFrame({ frame: f, plane: 'xw', angle: 0.7 });
  assertSO4(f, 'after XW');
  f = composeCurrentFrame({ frame: f, plane: 'yw', angle: -0.5 });
  assertSO4(f, 'after YW');
  f = applySO4Step(f, 'zw', Math.PI / 3);
  assertSO4(f, 'after ZW step');
  const B = embeddingMatrix({ frame: f, plane: 'xw', angle: 0.25 });
  assertSO4(B, 'composed embedding');
  const R = planeRotation4('zw', Math.PI / 2);
  assertSO4(R, 'planeRotation4');
});

test('Z↔W swap (ZW = +90°) in Mirror brings the hidden orange emitter directly into the primary-ray hyperplane', () => {
  const transform = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 4.9, 1]);
  const state = { scene: 'mirror', w: 0, plane: 'zw', angle: Math.PI / 2, frame: null };
  const emitter = SCENES.mirror.find((o) => o.witness);
  const { origin, right, up, back } = cameraFrame(transform, state);
  const d = emitter.center.map((v, k) => v - origin[k]);
  const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);
  const distToH2 = dot(d, d) - [right, up, back].reduce((s, ax) => s + dot(d, ax) ** 2, 0);
  assert.ok(distToH2 < emitter.radius ** 2, `Expected emitter inside primary-ray 3-flat, got dist^2=${distToH2} >= R^2=${emitter.radius ** 2}`);
});

test('uEyeW shifts eye strictly along the 4th column (hyperplane normal b_3)', () => {
  const state = { scene: 'mirror', w: 0.25, plane: 'xw', angle: 0.4, frame: null };
  const B = embeddingMatrix(state);
  const eye3 = [0.1, 0.2, 4.9];
  const eyeW = 0.08;
  const ro = [0, 1, 2, 3].map(
    (r) => B[0 * 4 + r] * eye3[0] + B[1 * 4 + r] * eye3[1] + B[2 * 4 + r] * eye3[2] + B[3 * 4 + r] * eyeW + (r === 3 ? state.w : 0),
  );
  const ro0 = [0, 1, 2, 3].map(
    (r) => B[0 * 4 + r] * eye3[0] + B[1 * 4 + r] * eye3[1] + B[2 * 4 + r] * eye3[2] + (r === 3 ? state.w : 0),
  );
  const diff = ro.map((v, i) => v - ro0[i]);
  for (let col = 0; col < 3; col++) {
    const dot = diff.reduce((s, v, r) => s + v * B[col * 4 + r], 0);
    assert.ok(Math.abs(dot) < 1e-6, `Expected diff orthogonal to camera basis col ${col}, got ${dot}`);
  }
  const nDot = diff.reduce((s, v, r) => s + v * B[3 * 4 + r], 0);
  assert.ok(Math.abs(nDot - eyeW) < 1e-6, `Expected normal projection = ${eyeW}, got ${nDot}`);
});

test('committing angle before applySO4Step after Z↔W rotates world XW instead of XZ', () => {
  const st = { plane: 'zw', angle: Math.PI / 2, frame: null };
  // Commit active ZW=90° into frame, reset angle, then step XW by delta.
  const delta = 0.25;
  st.frame = composeCurrentFrame(st);
  st.angle = 0;
  st.frame = applySO4Step(st.frame, 'xw', delta);
  const B0 = embeddingMatrix({ plane: 'zw', angle: Math.PI / 2, frame: null });
  const B1 = embeddingMatrix(st);
  // World-space action B1 * B0^T must be R_xw(delta): leaves y and z fixed, rotates (x, w).
  const apply = (M, v) => [0, 1, 2, 3].map((r) => [0, 1, 2, 3].reduce((s, c) => s + M[c * 4 + r] * v[c], 0));
  const B0T = new Float32Array(16);
  for (let r = 0; r < 4; r++) for (let c = 0; c < 4; c++) B0T[c * 4 + r] = B0[r * 4 + c];
  const worldXW = [0, 1, 2, 3].map((col) => {
    const colVec = [B0T[col * 4], B0T[col * 4 + 1], B0T[col * 4 + 2], B0T[col * 4 + 3]];
    return apply(B1, colVec);
  });
  // e_x (col 0) maps to (cos d, 0, 0, sin d); e_z (col 2) stays (0, 0, 1, 0)
  assert.ok(Math.abs(worldXW[0][0] - Math.cos(delta)) < 1e-6);
  assert.ok(Math.abs(worldXW[0][3] - Math.sin(delta)) < 1e-6);
  assert.ok(Math.abs(worldXW[2][2] - 1) < 1e-6);
  assert.ok(Math.abs(worldXW[2][0]) < 1e-6 && Math.abs(worldXW[2][3]) < 1e-6);
});

test('animated scenes update coordinates over time and orbit witness starts outside H', () => {
  assert.equal(isAnimatedScene('orbit'), true);
  assert.equal(isAnimatedScene('clifford'), true);
  assert.equal(isAnimatedScene('mirror'), false);

  const o0 = getSceneObjects('orbit', 0);
  const o1 = getSceneObjects('orbit', 2.0);
  const w0 = o0.find((o) => o.witness);
  const w1 = o1.find((o) => o.witness);
  const distMove = Math.hypot(...w0.center.map((v, i) => v - w1.center[i]));
  assert.ok(distMove > 1.0, `Expected amber orb to move along 4D orbit, moved only ${distMove}`);

  const transform = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 4.9, 1]);
  const { origin, right, up, back } = cameraFrame(transform, { plane: 'xw', angle: 0, w: 0, frame: null });
  const d = w0.center.map((v, k) => v - origin[k]);
  const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);
  const distToH2 = dot(d, d) - [right, up, back].reduce((s, ax) => s + dot(d, ax) ** 2, 0);
  assert.ok(distToH2 > w0.radius ** 2, `Expected orbit witness outside H at t=0, got dist^2=${distToH2}`);

  const c0 = getSceneObjects('clifford', 0).find((o) => o.witness);
  const c1 = getSceneObjects('clifford', 1.5).find((o) => o.witness);
  assert.ok(Math.hypot(...c0.center.map((v, i) => v - c1.center[i])) > 0.5);
});

test('traceRay4D matches optical bounce counts for mirror, glass, relay, and orbit', () => {
  const transform = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 4.9, 1]);
  const state = { plane: 'xw', angle: 0, w: 0, frame: null };
  const { origin, back } = cameraFrame(transform, state);
  const fwd = back.map((v) => -v);

  assert.equal(traceRay4D(origin, fwd, SCENES.mirror, 0).hitWitness, false);
  assert.equal(traceRay4D(origin, fwd, SCENES.mirror, 1).hitWitness, true);
  assert.equal(traceRay4D(origin, fwd, SCENES.glass, 1).hitWitness, false);
  assert.equal(traceRay4D(origin, fwd, SCENES.glass, 2).hitWitness, true);
  assert.equal(traceRay4D(origin, fwd, SCENES.relay, 1).hitWitness, false);
  assert.equal(traceRay4D(origin, fwd, SCENES.relay, 2).hitWitness, true);

  // Orbit at t=0: ray aimed from eye inside H toward the left (+W) mirror port hits the hidden amber orb.
  const orbitObjs = getSceneObjects('orbit', 0);
  const { right, up } = cameraFrame(transform, state);
  const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);
  const port = [-1.05, -0.05, 0, 0];
  const d = port.map((v, k) => v - origin[k]);
  const dx = dot(d, right), dy = dot(d, up), df = dot(d, fwd);
  const probe = [0, 1, 2, 3].map((k) => right[k] * dx + up[k] * dy + fwd[k] * df);
  assert.equal(traceRay4D(origin, probe, orbitObjs, 0).hitWitness, false);
  assert.equal(traceRay4D(origin, probe, orbitObjs, 1).hitWitness, true);
});

test('traceRay4D ignores interior backfaces of non-glass spheres (prevents floor/wall blackout)', () => {
  const floor = SCENES.mirror.find((o) => o.name === 'Reflecting floor');
  const insideFloor = [floor.center[0], floor.center[1] + floor.radius - 0.1, floor.center[2], floor.center[3]];
  const upDir = [0, 1, 0, 0];
  const res = traceRay4D(insideFloor, upDir, [floor], 2);
  assert.equal(res.segments[0].event, 'miss');
});

test('clifford beads lie on the exact Clifford torus with isoclinic constant radius and no mirror overlap', () => {
  const rMirror = getSceneObjects('clifford', 0).find((o) => o.name === 'Rear W-mirror');
  const core = getSceneObjects('clifford', 0).find((o) => o.name === 'Core glass');
  const expectedNorm = Math.hypot(1.38, 1.38);
  let minMirrorClearance = Infinity;
  let minCoreClearance = Infinity;
  for (let t = 0; t <= 12; t += 0.1) {
    const objs = getSceneObjects('clifford', t);
    for (const o of objs) {
      if (!o.dynamic) continue;
      const norm = Math.hypot(...o.center);
      assert.ok(Math.abs(norm - expectedNorm) < 1e-5, `Expected constant radius ${expectedNorm}, got ${norm}`);
      const dMirror = Math.hypot(...o.center.map((v, i) => v - rMirror.center[i])) - (o.radius + rMirror.radius);
      const dCore = Math.hypot(...o.center.map((v, i) => v - core.center[i])) - (o.radius + core.radius);
      if (dMirror < minMirrorClearance) minMirrorClearance = dMirror;
      if (dCore < minCoreClearance) minCoreClearance = dCore;
    }
  }
  assert.ok(minMirrorClearance > 0.2, `Expected rear mirror clearance > 0.2, got ${minMirrorClearance}`);
  assert.ok(minCoreClearance > 0.5, `Expected core glass clearance > 0.5, got ${minCoreClearance}`);
});

test('traceRay4D preserves glass interior backface hits and handles TIR vs transmission', () => {
  const transform = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 4.9, 1]);
  const f0 = cameraFrame(transform, { plane: 'xw', angle: 0, w: 0, frame: null });
  const rTir = traceRay4D(f0.origin, f0.back.map((v) => -v), SCENES.tir, 1);
  assert.equal(rTir.segments[0].event, 'tir');
  assert.equal(rTir.hitWitness, true);

  const f1 = cameraFrame(transform, { plane: 'xw', angle: 0, w: -0.30, frame: null });
  const rTrans = traceRay4D(f1.origin, f1.back.map((v) => -v), SCENES.tir, 1);
  assert.equal(rTrans.segments[0].event, 'refract');
  assert.equal(rTrans.hitWitness, false);
});
