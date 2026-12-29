// B embeds the tracked 3D world isometrically into R4. Apply it to the
// initial exhibit as well, so the witness experiment has an exact solution.
const tilt = Math.PI / 10;
const cz = Math.cos(tilt), sz = Math.sin(tilt);
function baseline([x, y, z, w]) {
  return [x, y, cz*z - sz*w, sz*z + cz*w];
}
function ball(name, point, radius, material, color, emission = [0, 0, 0], witness = false) {
  return {name, center: baseline(point), radius, material, color, emission, witness};
}
const silver = [.89, .92, .99];
const transparent = [.96, .984, .997];
const black = [0, 0, 0];
function lamp(point, radius) {
  return ball('Off-axis emitter', point, radius, 'diffuse', black, [5.0, 1.16, .16], true);
}
const floor = ball('Reflecting floor', [0, -41.28, 0, 0], 40, 'mirror', [.40, .43, .52]);
const s = Math.SQRT1_2;

function dynamicBall(name, point, radius, material, color, emission = [0, 0, 0], witness = false) {
  return {...ball(name, point, radius, material, color, emission, witness), dynamic: true};
}

function buildOrbitDynamic(time = 0) {
  const theta = time * 0.65 + Math.PI / 2;
  const theta2 = theta + Math.PI / 2;
  const orbitPoint = t => [
    0.14 * Math.sin(2 * t),
    0.08 + 0.48 * Math.cos(t),
    0.25,
    2.08 * Math.sin(t),
  ];
  return [
    dynamicBall('Amber orb', orbitPoint(theta), 0.42, 'diffuse', black, [5.4, 1.45, 0.20], true),
    dynamicBall('Cyan orb', orbitPoint(theta2), 0.37, 'diffuse', black, [0.22, 3.1, 4.3]),
  ];
}

function buildCliffordDynamic(time = 0) {
  // True isoclinic rotation on the equal-radius Clifford torus S¹(r) × S¹(r) ⊂ S³(√2·r).
  const r = 1.38;
  const omega = 0.55;
  const beads = [];
  for (let k = 0; k < 8; k++) {
    const a = (2 * Math.PI * k) / 8;
    const th = a + time * omega;
    const ph = 2 * a + time * omega;
    const point = [
      r * Math.cos(th),
      r * Math.sin(th),
      r * Math.cos(ph),
      r * Math.sin(ph),
    ];
    if (k === 0 || k === 4) {
      beads.push(dynamicBall('Amber bead', point, 0.26, 'diffuse', black, [4.8, 1.35, 0.22], true));
    } else if (k === 2 || k === 6) {
      beads.push(dynamicBall('Cyan bead', point, 0.26, 'diffuse', black, [0.25, 2.8, 3.4]));
    } else if (k === 1 || k === 5) {
      beads.push(dynamicBall('Violet bead', point, 0.26, 'diffuse', black, [2.4, 0.45, 2.9]));
    } else {
      beads.push(dynamicBall('Mirror bead', point, 0.26, 'mirror', silver));
    }
  }
  return beads;
}

// The D4 roots are the 24 vertices of a regular 24-cell. Tilt and translate
// the entire crystal rigidly to arrange an optical path between two vertices.
function build24Cell() {
  const a = .95, radius = .46;
  const sin = s * radius / (2 * a);
  const cos = Math.sqrt(1 - sin * sin);
  const shiftW = a * (sin + cos) - s * radius;
  const roll = Math.PI / 8;
  const objects = [];
  for (let i = 0; i < 4; i++) {
    for (let j = i + 1; j < 4; j++) {
      for (const signI of [-1, 1]) {
        for (const signJ of [-1, 1]) {
          const v = [0, 0, 0, 0];
          v[i] = a * signI;
          v[j] = a * signJ;
          const [x, y, z, w] = v;
          const point = [x*Math.cos(roll) - y*Math.sin(roll),
            x*Math.sin(roll) + y*Math.cos(roll), cos*z + sin*w, cos*w - sin*z + shiftW];
          if (z > 0 && w > 0) {
            objects.push(lamp(point, radius));
          } else if (z > 0 && w < 0) {
            objects.push(ball('Axial mirror vertex', point, radius, 'mirror', silver));
          } else if (y > 0 && (w !== 0 || z < 0)) {
            objects.push(ball('Glass vertex', point, radius, 'glass', transparent));
          } else if (x > 0 && y > 0) {
            objects.push(ball('Reference vertex', point, radius, 'diffuse', black, [.18, .55, .64]));
          } else {
            const color = x < 0 ? [.32, .85, .84] : y < 0 ? [.79, .52, .93] : silver;
            objects.push(ball('Mirror vertex', point, radius, 'mirror', color));
          }
        }
      }
    }
  }
  return objects;
}

export const SCENES = {
  orbit: [
    ball('Plus-W mirror', [-1.499, -0.086, -0.736, -0.599], 1.05, 'mirror', [.96, .91, .86]),
    ball('Minus-W mirror', [1.499, -0.086, -0.736, 0.599], 1.05, 'mirror', [.86, .93, .98]),
    ball('Center glass lens', [0, -0.62, -1.15, 0], 0.46, 'glass', transparent),
    ball('Plus-W beacon', [0.46, -0.46, 0.15, 2.02], 0.19, 'diffuse', black, [2.6, 0.48, 1.35]),
    ball('Minus-W beacon', [-0.46, -0.46, 0.15, -2.02], 0.19, 'diffuse', black, [0.35, 1.85, 1.45]),
    ...buildOrbitDynamic(0),
    floor,
  ],
  clifford: [
    ball('Core glass', [0, 0, 0, 0], 0.78, 'glass', transparent),
    ball('Rear W-mirror', [0, 0, -2.05, -1.05], 0.85, 'mirror', silver),
    ...buildCliffordDynamic(0),
  ],
  mirror: [
    ball('Witness mirror', [0, 0, -s, -s], 1, 'mirror', silver),
    lamp([0, 0, 0, 2], .58),
    ball('Turquoise mirror', [-1.11, -.48, -.03, .15], .51, 'mirror', [.21, .85, .81]),
    ball('Pearl mirror', [.90, -.54, .26, -.10], .47, 'mirror', [.82, .54, .96]),
    ball('Distant chrome', [1.41, .27, -.96, .09], .28, 'mirror', [.61, .76, .95]),
    ball('Distant glass', [-1.15, .53, -1.38, .12], .31, 'glass', transparent),
    floor,
  ],
  glass: [
    ball('Glass lens', [0, 0, -.25, -.62], 1.12, 'glass', transparent),
    // The center ray exits the second interface in direction
    // (0, 0, -.91418, -.40532), hitting this lamp two units later.
    lamp([0, 0, -3.18234, -1.24190], .51),
    ball('Jade mirror', [-1.18, -.57, -.96, -.14], .52, 'mirror', [.20, .86, .74]),
    ball('Violet mirror', [1.14, -.58, -.60, .11], .54, 'mirror', [.72, .46, .91]),
    ball('Blue marker', [.54, .35, -2.3, -.38], .32, 'diffuse', black, [.18, .49, .82]),
    floor,
  ],
  room: [
    ball('Left wall', [-42.50, 0, 0, 0], 40, 'mirror', [.70, .28, .36]),
    ball('Right wall', [42.50, 0, 0, 0], 40, 'mirror', [.22, .53, .70]),
    ball('Back wall', [0, 0, -43.40, 0], 40, 'diffuse', [.45, .47, .54], [.03, .038, .065]),
    ball('Ceiling', [0, 42.05, 0, 0], 40, 'diffuse', [.12, .13, .15], [.56, .64, .86]),
    floor,
    ball('W− wall', [0, 0, 0, -42.35], 40, 'mirror', [.48, .38, .60]),
    ball('W+ wall', [0, 0, 0, 42.55], 40, 'mirror', [.40, .52, .54]),
    ball('Chrome', [-.74, -.40, -.71, -.30], .81, 'mirror', silver),
    ball('Glass', [.78, -.53, -.09, .31], .72, 'glass', transparent),
    ball('Matte', [.16, -.71, -1.87, .11], .43, 'diffuse', [.55, .72, .67]),
    lamp([-.64, .59, -.43, 1.30], .66),
  ],
  relay: [
    // Hit the first port at the origin and the second at W=1.30. Their
    // 45-degree normals turn −Z into +W, then +W into +X.
    ball('Entrance mirror', [0, 0, -1.22*s, -1.22*s], 1.22, 'mirror', silver),
    ball('Turning mirror', [-s, 0, 0, 1.30+s], 1, 'mirror', [.75, .91, .94]),
    lamp([1.15, 0, 0, 1.30], .42),
    ...Array.from({length: 6}, (_, i) => {
      const a = (i + .5) * Math.PI / 3;
      const p = [1.15*Math.cos(a), 1.05*Math.sin(a), -.54, -.04];
      return ball('Entrance fiducial', p, .13, 'mirror', [.48, .74, .83], [.02, .07, .09]);
    }),
    ball('Upper exit fiducial', [1.15, .57, 0, 1.30], .12, 'mirror', silver, [.08, .18, .20]),
    ball('Lower exit fiducial', [1.15, -.57, 0, 1.30], .12, 'mirror', silver, [.08, .18, .20]),
    floor,
  ],
  cell24: build24Cell(),
  tir: [
    // At home the eye is inside the glass. The parallel center ray's impact
    // parameter is 2.4, so sin(theta)=2.4/3.4 > 1/1.5 at the exit boundary.
    ball('Interior glass boundary', [0, 0, 3.10, -2.40], 3.4, 'glass', transparent,
      [.002, .003, .007]),
    lamp([0, 0, .69652537, -1.39999162], .43),
    ball('Turquoise beacon', [-.89, .31, .72, -1.42], .32, 'mirror',
      [.75, .91, .94], [.085, .41, .47]),
    ball('Violet beacon', [.84, -.28, .61, -1.35], .36, 'mirror',
      [.85, .71, .94], [.29, .14, .48]),
    ball('Blue beacon', [.58, .70, .68, -1.55], .21, 'mirror',
      [.72, .79, .94], [.12, .21, .40]),
    ball('Lower reference', [-.39, -.73, .82, -1.21], .17, 'mirror',
      silver, [.26, .32, .37]),
    ball('Exterior mirror', [-.80, -.17, -1.75, .15], .51, 'mirror', silver),
    ball('Exterior glass', [.78, .26, -1.82, .35], .37, 'glass', transparent),
  ],
};
export const SCENE_TITLES = {
  orbit: '4D Orbit', clifford: 'Clifford Ring',
  mirror: 'Off-Axis Mirror', glass: 'Glass Lens', room: 'Four-Dimensional Room',
  relay: 'Two-Mirror Relay', cell24: '24-Cell Constellation', tir: 'Critical Angle',
};

export function isAnimatedScene(sceneId) {
  return sceneId === 'orbit' || sceneId === 'clifford';
}

export function getSceneObjects(sceneId, time = 0) {
  const base = SCENES[sceneId];
  if (!base) return [];
  if (!isAnimatedScene(sceneId)) return base;
  const dynamic = sceneId === 'orbit' ? buildOrbitDynamic(time) : buildCliffordDynamic(time);
  let di = 0;
  return base.map(obj => (obj.dynamic ? dynamic[di++] : obj));
}

export function sceneDefaultCamera(sceneId) {
  return { distance: sceneId === 'room' ? 3.8 : 4.9, pitch: 0 };
}

function dot4(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
}

function normalize4(v) {
  const len = Math.hypot(v[0], v[1], v[2], v[3]) || 1;
  return [v[0] / len, v[1] / len, v[2] / len, v[3] / len];
}

// Deterministic 4D ray tracer for the interactive 2D (d_f, d_w) optical diagram.
// Matches renderer.js intersection, front-face-only non-glass culling, mirror
// reflection, and Snell refraction (eta = 1/1.5 entering, 1.5 exiting).
export function traceRay4D(origin, dir, objects, maxBounces = 2) {
  const EPS = 0.00015;
  const FAR = 10000;
  const MISS_LEN = 12;
  let ro = [origin[0], origin[1], origin[2], origin[3]];
  let rd = normalize4(dir);
  const segments = [];
  let hitWitness = false;

  for (let bounce = 0; bounce <= maxBounces; bounce++) {
    let bestT = FAR;
    let bestObj = null;
    for (const obj of objects) {
      const c = obj.center;
      const dx = c[0] - ro[0];
      const dy = c[1] - ro[1];
      const dz = c[2] - ro[2];
      const dw = c[3] - ro[3];
      const b = dx * rd[0] + dy * rd[1] + dz * rd[2] + dw * rd[3];
      const px = dx - b * rd[0];
      const py = dy - b * rd[1];
      const pz = dz - b * rd[2];
      const pw = dw - b * rd[3];
      const disc = obj.radius * obj.radius - (px * px + py * py + pz * pz + pw * pw);
      if (disc <= 0) continue;
      const root = Math.sqrt(disc);
      let t = b - root;
      if (t <= EPS) {
        if (obj.material !== 'glass') continue;
        t = b + root;
      }
      if (t > EPS && t < bestT) {
        bestT = t;
        bestObj = obj;
      }
    }

    if (!bestObj) {
      const to = [
        ro[0] + MISS_LEN * rd[0],
        ro[1] + MISS_LEN * rd[1],
        ro[2] + MISS_LEN * rd[2],
        ro[3] + MISS_LEN * rd[3],
      ];
      segments.push({ from: ro, to, normal: null, hitObject: null, event: 'miss', bounce });
      break;
    }

    const hit = [
      ro[0] + bestT * rd[0],
      ro[1] + bestT * rd[1],
      ro[2] + bestT * rd[2],
      ro[3] + bestT * rd[3],
    ];
    const normal = normalize4([
      hit[0] - bestObj.center[0],
      hit[1] - bestObj.center[1],
      hit[2] - bestObj.center[2],
      hit[3] - bestObj.center[3],
    ]);
    const isEmissive = bestObj.emission && (bestObj.emission[0] > 0 || bestObj.emission[1] > 0 || bestObj.emission[2] > 0);

    if (bestObj.material === 'diffuse') {
      const event = isEmissive ? 'emit' : 'diffuse';
      if (bestObj.witness) hitWitness = true;
      segments.push({ from: ro, to: hit, normal, hitObject: bestObj, event, bounce });
      break;
    }

    if (bounce === maxBounces) {
      segments.push({ from: ro, to: hit, normal, hitObject: bestObj, event: 'limit', bounce });
      break;
    }

    if (bestObj.material === 'mirror') {
      const dn = dot4(rd, normal);
      const reflected = normalize4([
        rd[0] - 2 * dn * normal[0],
        rd[1] - 2 * dn * normal[1],
        rd[2] - 2 * dn * normal[2],
        rd[3] - 2 * dn * normal[3],
      ]);
      segments.push({ from: ro, to: hit, normal, hitObject: bestObj, event: 'reflect', bounce });
      ro = hit;
      rd = reflected;
    } else {
      const entering = dot4(normal, rd) < 0;
      const nl = entering ? normal : [-normal[0], -normal[1], -normal[2], -normal[3]];
      const eta = entering ? 1 / 1.5 : 1.5;
      const cosIn = Math.max(0, Math.min(1, -dot4(rd, nl)));
      const cosOut2 = 1 - eta * eta * (1 - cosIn * cosIn);
      if (cosOut2 <= 0) {
        const dn = dot4(rd, normal);
        const reflected = normalize4([
          rd[0] - 2 * dn * normal[0],
          rd[1] - 2 * dn * normal[1],
          rd[2] - 2 * dn * normal[2],
          rd[3] - 2 * dn * normal[3],
        ]);
        segments.push({ from: ro, to: hit, normal, hitObject: bestObj, event: 'tir', bounce });
        ro = hit;
        rd = reflected;
      } else {
        const k = eta * cosIn - Math.sqrt(cosOut2);
        const transmitted = normalize4([
          eta * rd[0] + k * nl[0],
          eta * rd[1] + k * nl[1],
          eta * rd[2] + k * nl[2],
          eta * rd[3] + k * nl[3],
        ]);
        segments.push({ from: ro, to: hit, normal, hitObject: bestObj, event: 'refract', bounce });
        ro = hit;
        rd = transmitted;
      }
    }
  }

  return { segments, hitWitness };
}

// Column-major 4×4 matrix multiplication: out = A * B.
function mulMat4(A, B) {
  const out = new Float32Array(16);
  for (let c = 0; c < 4; c++) {
    for (let r = 0; r < 4; r++) {
      let s = 0;
      for (let k = 0; k < 4; k++) s += A[k * 4 + r] * B[c * 4 + k];
      out[c * 4 + r] = s;
    }
  }
  return out;
}

// Column-major identity matrix.
export function identity4() {
  return new Float32Array([1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1]);
}

// Column-major SO(4) rotation in the plane spanned by (axis, w).
export function planeRotation4(plane, angle) {
  const axis = 'xyz'.indexOf(plane[0]);
  const c = Math.cos(angle), s = Math.sin(angle);
  const R = identity4();
  if (axis < 0) return R;
  R[axis * 4 + axis] = c;
  R[axis * 4 + 3] = s;
  R[3 * 4 + axis] = -s;
  R[3 * 4 + 3] = c;
  return R;
}

// Column Gram–Schmidt re-orthonormalization preserving det = +1.
export function orthonormalize4(m) {
  const out = new Float32Array(m);
  for (let j = 0; j < 4; j++) {
    for (let k = 0; k < j; k++) {
      let d = 0;
      for (let r = 0; r < 4; r++) d += out[j * 4 + r] * out[k * 4 + r];
      for (let r = 0; r < 4; r++) out[j * 4 + r] -= d * out[k * 4 + r];
    }
    let n = 0;
    for (let r = 0; r < 4; r++) n += out[j * 4 + r] * out[j * 4 + r];
    n = Math.sqrt(n) || 1;
    for (let r = 0; r < 4; r++) out[j * 4 + r] /= n;
  }
  return out;
}

// Commit the current active plane rotation onto `state.frame` (returning a fresh SO(4) matrix).
export function composeCurrentFrame(state) {
  const base = state.frame || identity4();
  const R = planeRotation4(state.plane, state.angle);
  return orthonormalize4(mulMat4(R, base));
}

// Pre-multiply an incremental plane rotation onto `frame` (used by Gamepad 4D sticks).
export function applySO4Step(frame, plane, deltaAngle) {
  const base = frame || identity4();
  return orthonormalize4(mulMat4(planeRotation4(plane, deltaAngle), base));
}

// Column-major isometry: camera-space origin and film axes are transformed
// together under the user's 4D orbit. W travel is in fixed world coordinates.
// When `state.frame` is absent, executes the original single-plane path bit-identically.
export function embeddingMatrix(state) {
  const axis = 'xyz'.indexOf(state.plane[0]);
  const c = Math.cos(state.angle), s = Math.sin(state.angle);
  const result = new Float32Array(16);
  for (let i = 0; i < 4; i++) {
    const p = baseline([Number(i===0), Number(i===1), Number(i===2), Number(i===3)]);
    if (!state.frame) {
      const a = p[axis], w = p[3];
      p[axis] = c*a - s*w;
      p[3] = s*a + c*w;
    }
    result.set(p, 4*i);
  }
  if (!state.frame) return result;
  return mulMat4(mulMat4(planeRotation4(state.plane, state.angle), state.frame), result);
}

export function cameraFrame(transform, state) {
  const basis = embeddingMatrix(state);
  function column(j) {
    return Array.from({length: 4}, (_, k) => basis[k]*transform[j] +
      basis[4+k]*transform[j+1] + basis[8+k]*transform[j+2]);
  }
  const origin = column(12);
  origin[3] += state.w;
  return {origin, right: column(0), up: column(4), back: column(8)};
}
