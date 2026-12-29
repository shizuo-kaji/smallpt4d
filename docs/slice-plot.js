import { embeddingMatrix, getSceneObjects, traceRay4D } from './optics.js';
import { translate } from './i18n.js';

const DEFAULT_TRANSFORM = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 4.9, 1]);

function dot4(a, b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
}

function mulMat4Vec4(m, x, y, z, w, out) {
  out[0] = m[0] * x + m[4] * y + m[8] * z + m[12] * w;
  out[1] = m[1] * x + m[5] * y + m[9] * z + m[13] * w;
  out[2] = m[2] * x + m[6] * y + m[10] * z + m[14] * w;
  out[3] = m[3] * x + m[7] * y + m[11] * z + m[15] * w;
  return out;
}

function normalize4(v) {
  const len = Math.hypot(v[0], v[1], v[2], v[3]) || 1;
  return [v[0] / len, v[1] / len, v[2] / len, v[3] / len];
}

export function computeSliceSnapshot(state, transform = DEFAULT_TRANSFORM) {
  const b32 = embeddingMatrix(state);
  const basis = new Float64Array(b32);
  const ex = new Float64Array(4);
  const ey = new Float64Array(4);
  const ef = new Float64Array(4);
  const ew = new Float64Array(4);
  const origin = new Float64Array(4);
  const delta = new Float64Array(4);

  mulMat4Vec4(basis, transform[0], transform[1], transform[2], 0, ex);
  mulMat4Vec4(basis, transform[4], transform[5], transform[6], 0, ey);
  mulMat4Vec4(basis, -transform[8], -transform[9], -transform[10], 0, ef);
  mulMat4Vec4(basis, 0, 0, 0, 1, ew);
  mulMat4Vec4(basis, transform[12], transform[13], transform[14], 0, origin);
  origin[3] += state.w;

  const objects = getSceneObjects(state.scene, state.time || 0);
  const spheres = [];
  let slicedCount = 0;
  let offFlatCount = 0;
  let witnessInfo = null;

  for (const obj of objects) {
    delta[0] = obj.center[0] - origin[0];
    delta[1] = obj.center[1] - origin[1];
    delta[2] = obj.center[2] - origin[2];
    delta[3] = obj.center[3] - origin[3];

    const dx = dot4(delta, ex);
    const dy = dot4(delta, ey);
    const df = dot4(delta, ef);
    const dw = dot4(delta, ew);
    const absW = Math.abs(dw);
    const r = obj.radius;
    const sliced = absW < r;
    const sliceRadius = sliced ? Math.sqrt(r * r - dw * dw) : 0;
    const transverse2 = dx * dx + dy * dy;
    const onPlane = transverse2 < r * r;
    const planeRadius = onPlane ? Math.sqrt(r * r - transverse2) : 0;
    const isWall = r > 10;

    if (!isWall) {
      if (sliced) slicedCount++;
      else offFlatCount++;
    }
    const entry = {
      name: obj.name,
      material: obj.material,
      emission: obj.emission,
      witness: Boolean(obj.witness),
      dynamic: Boolean(obj.dynamic),
      isWall,
      radius: r,
      dx,
      dy,
      df,
      dw,
      absW,
      sliced,
      sliceRadius,
      onPlane,
      planeRadius
    };
    if (entry.witness && (!witnessInfo || absW < witnessInfo.absW)) witnessInfo = entry;
    spheres.push(entry);
  }

  return { spheres, slicedCount, offFlatCount, witnessInfo, objects, origin, ex, ey, ef, ew };
}

function formatSigned(value) {
  const rounded = Math.abs(value) < 0.005 ? 0 : value;
  const text = rounded.toFixed(2).replace('-', '−');
  return rounded > 0 ? '+' + text : text;
}

function drawArrow(ctx, x1, y1, x2, y2, color, headLen = 7, lineWidth = 2) {
  const angle = Math.atan2(y2 - y1, x2 - x1);
  ctx.save();
  ctx.strokeStyle = color;
  ctx.fillStyle = color;
  ctx.lineWidth = lineWidth;
  ctx.beginPath();
  ctx.moveTo(x1, y1);
  ctx.lineTo(x2, y2);
  ctx.stroke();
  ctx.beginPath();
  ctx.moveTo(x2, y2);
  ctx.lineTo(x2 - headLen * Math.cos(angle - 0.42), y2 - headLen * Math.sin(angle - 0.42));
  ctx.lineTo(x2 - headLen * Math.cos(angle + 0.42), y2 - headLen * Math.sin(angle + 0.42));
  ctx.closePath();
  ctx.fill();
  ctx.restore();
}

function computeProbeRays(snapshot, sceneId) {
  const { ex, ey, ef, spheres, origin } = snapshot;
  const rays = [{ label: 'center', dir: [ef[0], ef[1], ef[2], ef[3]] }];
  if (sceneId === 'orbit') {
    const tilt = Math.PI / 10;
    const cz = Math.cos(tilt), sz = Math.sin(tilt);
    for (const [label, xPort] of [['Plus-W mirror', -1.05], ['Minus-W mirror', 1.05]]) {
      const m = spheres.find(s => s.name === label);
      if (!m || !m.sliced) continue;
      // Aim inside H toward the mirror's optical port P_L/P_R = (±1.05, -0.05, 0, 0).
      const target = [xPort, -0.05, 0 * cz - 0 * sz, 0];
      const delta = [
        target[0] - origin[0],
        target[1] - origin[1],
        target[2] - origin[2],
        target[3] - origin[3],
      ];
      const dx = dot4(delta, ex), dy = dot4(delta, ey), df = dot4(delta, ef);
      if (df <= 0.2) continue;
      const dir = normalize4([
        ef[0] * df + ex[0] * dx + ey[0] * dy,
        ef[1] * df + ex[1] * dx + ey[1] * dy,
        ef[2] * df + ex[2] * dx + ey[2] * dy,
        ef[3] * df + ex[3] * dx + ey[3] * dy,
      ]);
      rays.push({ label, dir });
    }
  }
  return rays;
}

const lastScaleByCanvas = new WeakMap();

export function attachSliceInteraction(canvas, { onDragW, getW }) {
  if (!canvas) return;
  let dragging = false;
  let startY = 0;
  let startW = 0;
  let startScale = 40;
  canvas.style.touchAction = 'none';
  canvas.style.cursor = 'ns-resize';

  canvas.addEventListener('pointerdown', event => {
    if (event.button !== 0) return;
    dragging = true;
    startY = event.clientY;
    startW = getW();
    startScale = lastScaleByCanvas.get(canvas) || 40;
    canvas.setPointerCapture(event.pointerId);
  });
  canvas.addEventListener('pointermove', event => {
    if (!dragging) return;
    const deltaPx = event.clientY - startY;
    // Dragging down lowers ΔW (camera moves along −W, objects appear to rise along +d_w),
    // so dragging upward shifts the spheres upward visually under the pointer.
    const nextW = Math.max(-1.5, Math.min(1.5, startW + deltaPx / startScale));
    onDragW?.(nextW);
  });
  const end = () => { dragging = false; };
  for (const type of ['pointerup', 'pointercancel', 'lostpointercapture']) {
    canvas.addEventListener(type, end);
  }
}

export function renderSliceCanvas(canvas, state, transform, readoutNode) {
  if (!canvas) return;
  const rect = canvas.getBoundingClientRect();
  if (!rect.width || !rect.height) return;
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const width = Math.max(1, Math.round(rect.width * dpr));
  const height = Math.max(1, Math.round(rect.height * dpr));
  if (canvas.width !== width || canvas.height !== height) {
    canvas.width = width;
    canvas.height = height;
  }

  const ctx = canvas.getContext('2d');
  if (!ctx) return;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  const w = rect.width;
  const h = rect.height;

  const snapshot = computeSliceSnapshot(state, transform);
  const { spheres, slicedCount, offFlatCount, witnessInfo, objects, origin, ef, ew } = snapshot;
  const lang = state.language || 'ja';
  const t = (key, values) => translate(lang, key, values);

  // Background
  ctx.fillStyle = '#0d1018';
  ctx.fillRect(0, 0, w, h);

  // Equal-aspect coordinate mapping: horizontal df (forward), vertical dw (out-of-hyperplane)
  const padL = 38;
  const padR = 16;
  const padT = 18;
  const padB = 26;
  const plotW = Math.max(40, w - padL - padR);
  const plotH = Math.max(40, h - padT - padB);

  const isWide = state.scene === 'tir';
  let dfMin = isWide ? -2.2 : -0.6;
  let dfMax = isWide ? 8.6 : 9.4;
  let dwHalf = isWide ? 3.9 : 3.0;
  for (const s of spheres) {
    if (s.isWall) continue;
    const pad = s.radius + 0.55;
    if (s.witness || (s.df > -4 && s.df < 18)) {
      dfMin = Math.min(dfMin, s.df - pad);
      dfMax = Math.max(dfMax, s.df + pad);
      dwHalf = Math.max(dwHalf, Math.abs(s.dw) + pad);
    }
  }
  const scale = Math.min(plotW / (dfMax - dfMin), plotH / (2 * dwHalf));
  lastScaleByCanvas.set(canvas, scale);
  const originX = padL + (plotW - (dfMax - dfMin) * scale) * 0.5 - dfMin * scale;
  const originY = padT + plotH * 0.5;
  const toX = df => originX + df * scale;
  const toY = dw => originY - dw * scale;
  const projectPoint = p => {
    const dx = p[0] - origin[0];
    const dy = p[1] - origin[1];
    const dz = p[2] - origin[2];
    const dw = p[3] - origin[3];
    return [
      dx * ef[0] + dy * ef[1] + dz * ef[2] + dw * ef[3],
      dx * ew[0] + dy * ew[1] + dz * ew[2] + dw * ew[3]
    ];
  };

  ctx.save();
  ctx.beginPath();
  ctx.rect(padL, padT, plotW, plotH);
  ctx.clip();

  // Subtle coordinate grid
  ctx.strokeStyle = 'rgba(130, 144, 178, 0.13)';
  ctx.lineWidth = 1;
  const dfStart = Math.floor((padL - originX) / scale);
  const dfEnd = Math.ceil((padL + plotW - originX) / scale);
  for (let gx = dfStart; gx <= dfEnd; gx++) {
    const x = Math.round(toX(gx)) + 0.5;
    ctx.beginPath();
    ctx.moveTo(x, padT);
    ctx.lineTo(x, padT + plotH);
    ctx.stroke();
  }
  const dwStart = Math.floor((originY - (padT + plotH)) / scale);
  const dwEnd = Math.ceil((originY - padT) / scale);
  for (let gy = dwStart; gy <= dwEnd; gy++) {
    if (gy === 0) continue;
    const y = Math.round(toY(gy)) + 0.5;
    ctx.beginPath();
    ctx.moveTo(padL, y);
    ctx.lineTo(padL + plotW, y);
    ctx.stroke();
  }

  // Camera hyperplane H: w_cam = 0 (all primary rays lie strictly on this line in (d_f, d_w))
  ctx.strokeStyle = 'rgba(113, 227, 210, 0.55)';
  ctx.lineWidth = 1.4;
  ctx.beginPath();
  ctx.moveTo(padL, toY(0));
  ctx.lineTo(padL + plotW, toY(0));
  ctx.stroke();

  // Draw enclosing large W± walls using their exact cross-section in the (d_f, d_w) plane
  for (const s of spheres) {
    if (!s.isWall || !s.onPlane) continue;
    if (s.name !== 'W− wall' && s.name !== 'W+ wall') continue;
    ctx.save();
    ctx.strokeStyle = 'rgba(174, 156, 232, 0.42)';
    ctx.lineWidth = 1.3;
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.arc(toX(s.df), toY(s.dw), s.planeRadius * scale, 0, Math.PI * 2);
    ctx.stroke();
    ctx.restore();
  }

  // Draw hero hyperspheres projected onto (df, dw), highlighting slice chords on H
  for (const s of spheres) {
    if (s.isWall) continue;
    const cx = toX(s.df);
    const cy = toY(s.dw);
    const pxR = s.radius * scale;
    const isEmitter = s.witness;
    const isOtherLight = !isEmitter && s.material === 'diffuse' && s.emission && (s.emission[0] > 0.5 || s.emission[1] > 0.5 || s.emission[2] > 0.5);

    let fill = 'rgba(191, 173, 253, 0.14)';
    let stroke = 'rgba(191, 173, 253, 0.72)';
    if (isEmitter) {
      fill = state.lightOn ? 'rgba(255, 184, 98, 0.24)' : 'rgba(160, 148, 138, 0.14)';
      stroke = state.lightOn ? '#ffc676' : '#8d8680';
    } else if (isOtherLight) {
      const cyanDominant = s.emission[2] > s.emission[0] && s.emission[1] > s.emission[0];
      const amberDominant = s.emission[0] > s.emission[1] && s.emission[1] > s.emission[2];
      fill = cyanDominant ? 'rgba(72, 224, 240, 0.20)' : amberDominant ? 'rgba(255, 184, 98, 0.22)' : 'rgba(218, 128, 244, 0.18)';
      stroke = cyanDominant ? '#58e3f2' : amberDominant ? '#ffc676' : '#d890f5';
    } else if (s.material === 'glass') {
      fill = 'rgba(128, 224, 214, 0.13)';
      stroke = 'rgba(132, 234, 219, 0.78)';
    } else if (!s.sliced) {
      fill = 'rgba(148, 144, 176, 0.08)';
      stroke = 'rgba(155, 149, 184, 0.42)';
    }

    ctx.save();
    ctx.fillStyle = fill;
    ctx.strokeStyle = stroke;
    ctx.lineWidth = isEmitter ? 1.8 : 1.25;
    if (!s.sliced) ctx.setLineDash([3, 3]);
    ctx.beginPath();
    ctx.arc(cx, cy, pxR, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();
    ctx.restore();

    if (s.onPlane && s.planeRadius < s.radius - 0.01) {
      ctx.save();
      ctx.strokeStyle = isEmitter ? 'rgba(255, 224, 170, 0.50)' : 'rgba(235, 230, 255, 0.34)';
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.arc(cx, cy, s.planeRadius * scale, 0, Math.PI * 2);
      ctx.stroke();
      ctx.restore();
    }

    // Exact 3D slice chord on H: w_cam = 0 (half-length r = sqrt(R^2 - dw^2))
    if (s.sliced) {
      const halfChord = s.sliceRadius * scale;
      ctx.strokeStyle = isEmitter && state.lightOn ? '#ffd89a' : '#8ef0e2';
      ctx.lineWidth = isEmitter ? 2.8 : 2.0;
      ctx.beginPath();
      ctx.moveTo(cx - halfChord, toY(0));
      ctx.lineTo(cx + halfChord, toY(0));
      ctx.stroke();
    }

    if (isEmitter) {
      ctx.save();
      ctx.strokeStyle = state.lightOn ? 'rgba(255, 200, 120, 0.55)' : 'rgba(155, 148, 140, 0.35)';
      ctx.lineWidth = 1;
      ctx.setLineDash([2, 2]);
      ctx.beginPath();
      ctx.moveTo(cx, cy);
      ctx.lineTo(cx, toY(0));
      ctx.stroke();
      ctx.restore();

      ctx.fillStyle = state.lightOn ? '#ffd185' : '#9c9690';
      ctx.beginPath();
      ctx.arc(cx, cy, 3.0, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  // Trace real 4D ray paths and render them onto the (d_f, d_w) plane.
  const probeRays = computeProbeRays(snapshot, state.scene);
  let anyHitWitness = false;
  let anyGlassHit = false;
  let witnessBounce = -1;
  let normalDrawn = false;

  for (const ray of probeRays) {
    const traced = traceRay4D(origin, ray.dir, objects, state.bounces);
    if (traced.segments.some(seg => seg.event === 'refract' || seg.event === 'tir')) anyGlassHit = true;
    const activeHit = state.lightOn && traced.hitWitness;
    if (activeHit) {
      anyHitWitness = true;
      const last = traced.segments[traced.segments.length - 1];
      if (witnessBounce < 0 || last.bounce < witnessBounce) witnessBounce = last.bounce;
    }

    for (const seg of traced.segments) {
      const [f0, w0] = projectPoint(seg.from);
      const [f1, w1] = projectPoint(seg.to);
      const x0 = toX(f0), y0 = toY(w0);
      const x1 = toX(f1), y1 = toY(w1);

      const isPrimary = seg.bounce === 0;
      const isSecondaryHit = !isPrimary && activeHit;
      const color = isPrimary
        ? '#71e3d2'
        : isSecondaryHit
          ? '#ffc676'
          : 'rgba(206, 192, 255, 0.85)';

      ctx.save();
      if (seg.event === 'miss') ctx.setLineDash([5, 4]);
      if (!isPrimary && ray.label !== 'center' && !activeHit) ctx.globalAlpha = 0.65;
      ctx.strokeStyle = color;
      ctx.lineWidth = isPrimary ? 2.2 : isSecondaryHit ? 2.4 : 1.75;
      ctx.beginPath();
      ctx.moveTo(x0, y0);
      ctx.lineTo(x1, y1);
      ctx.stroke();
      ctx.restore();

      // Draw directional arrow midpoint for clear optical flow
      const segLen = Math.hypot(x1 - x0, y1 - y0);
      if (segLen > 32) {
        const mx = x0 + (x1 - x0) * 0.62;
        const my = y0 + (y1 - y0) * 0.62;
        const dx = (x1 - x0) / segLen;
        const dy = (y1 - y0) / segLen;
        drawArrow(ctx, mx - dx * 6, my - dy * 6, mx + dx * 4, my + dy * 4, color, 6, 1.5);
      }

      // Draw the projected 4D surface normal vector at the first optical bounce.
      if (!normalDrawn && seg.normal && (seg.event === 'reflect' || seg.event === 'refract' || seg.event === 'tir')) {
        normalDrawn = true;
        const nf = dot4(seg.normal, ef);
        const nw = dot4(seg.normal, ew);
        const nLen = Math.hypot(nf, nw);
        if (nLen > 0.08) {
          const arrowScale = Math.min(1.15, 0.95 / Math.max(0.5, nLen));
          const nx = toX(f1 + nf * arrowScale);
          const ny = toY(w1 + nw * arrowScale);
          drawArrow(ctx, x1, y1, nx, ny, '#d4bfff', 6.5, 1.6);
          ctx.font = 'italic 600 11px "Instrument Serif", Georgia, serif';
          ctx.fillStyle = '#e4d8ff';
          ctx.textAlign = 'left';
          ctx.textBaseline = 'middle';
          ctx.fillText('n', nx + 4, ny + (ny < y1 ? -3 : 3));
        }
      }

      // Vertex dot & bounce number
      if (seg.event !== 'miss') {
        const isLit = seg.event === 'emit' && seg.hitObject?.witness && state.lightOn;
        ctx.fillStyle = isLit ? '#ffd488' : isPrimary ? '#9ef5e8' : '#dfd4ff';
        ctx.strokeStyle = '#0d1018';
        ctx.lineWidth = 1.4;
        ctx.beginPath();
        ctx.arc(x1, y1, isLit ? 4.4 : 3.2, 0, Math.PI * 2);
        ctx.fill();
        ctx.stroke();

        if (seg.bounce <= 3 && (seg.event === 'reflect' || seg.event === 'refract' || seg.event === 'tir')) {
          ctx.font = '600 9.5px "IBM Plex Mono", ui-monospace, monospace';
          ctx.fillStyle = '#e9e5f8';
          ctx.textAlign = 'center';
          ctx.textBaseline = 'bottom';
          ctx.fillText(String(seg.bounce + 1), x1, y1 - 6);
        }
      }
    }
  }

  // Eye point at (df=0, dw=0)
  const eyeX = toX(0);
  const eyeY = toY(0);
  ctx.fillStyle = '#71e3d2';
  ctx.strokeStyle = '#eafffc';
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.arc(eyeX, eyeY, 4.5, 0, Math.PI * 2);
  ctx.fill();
  ctx.stroke();

  ctx.restore();

  // Plot frame & axis labels
  ctx.strokeStyle = '#2d3345';
  ctx.lineWidth = 1;
  ctx.strokeRect(padL + 0.5, padT + 0.5, plotW - 1, plotH - 1);

  ctx.font = '10.5px "IBM Plex Mono", ui-monospace, SFMono-Regular, Consolas, monospace';
  ctx.fillStyle = '#9ea9c2';
  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';
  ctx.fillText('0', padL - 6, toY(0));
  const dwStep = dwHalf > 4.2 ? 2 : 1;
  for (let tick = dwStep; tick < dwHalf; tick += dwStep) {
    for (const signed of [-tick, tick]) {
      const ty = toY(signed);
      if (ty > padT + 8 && ty < padT + plotH - 8) {
        ctx.fillText(signed > 0 ? `+${signed}` : `−${Math.abs(signed)}`, padL - 6, ty);
      }
    }
  }

  ctx.textAlign = 'center';
  ctx.textBaseline = 'top';
  const dfStep = (dfMax - dfMin) > 12 ? 3 : 2;
  for (let tick = Math.ceil(dfMin / dfStep) * dfStep; tick <= dfMax; tick += dfStep) {
    const tx = toX(tick);
    if (tx > padL + 12 && tx < padL + plotW - 12) {
      ctx.fillText(tick < 0 ? `−${Math.abs(tick)}` : String(tick), tx, padT + plotH + 6);
    }
  }

  ctx.fillStyle = '#8ef0e2';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'top';
  ctx.fillText('H : w_cam = 0', padL + 8, toY(0) + 6);

  ctx.fillStyle = '#c5b8f5';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'top';
  ctx.fillText('d_w', padL + 6, padT + 5);

  ctx.fillStyle = '#9ea9c2';
  ctx.textAlign = 'right';
  ctx.textBaseline = 'bottom';
  ctx.fillText('d_f', padL + plotW - 6, padT + plotH - 5);

  // Compact optical status badge in top-right corner
  const badgeText = anyHitWitness
    ? (witnessBounce === 0
        ? t('sliceBadgeDirect')
        : t('sliceBadgeHit', { count: witnessBounce }))
    : (!state.lightOn
        ? t('sliceBadgeLightOff')
        : (state.bounces === 0 ? t('sliceBadgeNoBounce') : (anyGlassHit ? t('sliceBadgeMissGlass') : t('sliceBadgeMiss'))));
  ctx.font = '600 10.5px "IBM Plex Mono", ui-monospace, "Hiragino Sans", "Noto Sans JP", sans-serif';
  const bw = ctx.measureText(badgeText).width + 16;
  const bh = 21;
  const bx = padL + plotW - bw - 8;
  const by = padT + 8;
  ctx.fillStyle = anyHitWitness ? 'rgba(62, 46, 20, 0.86)' : 'rgba(26, 29, 44, 0.86)';
  ctx.strokeStyle = anyHitWitness ? 'rgba(255, 198, 118, 0.72)' : 'rgba(130, 140, 175, 0.42)';
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.roundRect ? ctx.roundRect(bx, by, bw, bh, 5) : ctx.rect(bx, by, bw, bh);
  ctx.fill();
  ctx.stroke();
  ctx.fillStyle = anyHitWitness ? '#ffd996' : '#c6c9da';
  ctx.textAlign = 'left';
  ctx.textBaseline = 'middle';
  ctx.fillText(badgeText, bx + 8, by + bh * 0.5 + 0.5);

  if (readoutNode) {
    if (witnessInfo) {
      const status = witnessInfo.sliced
        ? t('sliceEmitterIn', { r: witnessInfo.sliceRadius.toFixed(2) })
        : t('sliceEmitterOut');
      readoutNode.textContent = t('sliceSummary', {
        sliced: slicedCount,
        outside: offFlatCount,
        dw: formatSigned(witnessInfo.dw),
        radius: witnessInfo.radius.toFixed(2),
        status
      });
    } else {
      readoutNode.textContent = t('sliceSummaryNoEmitter', {
        sliced: slicedCount,
        outside: offFlatCount
      });
    }
  }
}
