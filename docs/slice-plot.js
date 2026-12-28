import { SCENES, embeddingMatrix } from './optics.js';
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

  const objects = SCENES[state.scene];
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
      witness: Boolean(obj.witness),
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
    if (entry.witness) witnessInfo = entry;
    spheres.push(entry);
  }

  return { spheres, slicedCount, offFlatCount, witnessInfo };
}

function formatSigned(value) {
  const rounded = Math.abs(value) < 0.005 ? 0 : value;
  const text = rounded.toFixed(2).replace('-', '−');
  return rounded > 0 ? '+' + text : text;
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

  const { spheres, slicedCount, offFlatCount, witnessInfo } = computeSliceSnapshot(state, transform);
  const lang = state.language || 'ja';
  const t = (key, values) => translate(lang, key, values);

  // Background
  ctx.fillStyle = '#0e1119';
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
  let dwHalf = isWide ? 3.9 : 2.9;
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
  const originX = padL + (plotW - (dfMax - dfMin) * scale) * 0.5 - dfMin * scale;
  const originY = padT + plotH * 0.5;
  const toX = df => originX + df * scale;
  const toY = dw => originY - dw * scale;

  ctx.save();
  ctx.beginPath();
  ctx.rect(padL, padT, plotW, plotH);
  ctx.clip();

  // Subtle coordinate grid
  ctx.strokeStyle = 'rgba(130, 144, 178, 0.14)';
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
  ctx.strokeStyle = '#71e3d2';
  ctx.lineWidth = 1.6;
  ctx.beginPath();
  ctx.moveTo(padL, toY(0));
  ctx.lineTo(padL + plotW, toY(0));
  ctx.stroke();

  // Forward ray direction marker along +d_f inside H
  const arrowTipX = Math.min(padL + plotW - 14, toX(1.35));
  if (arrowTipX > toX(0) + 18) {
    ctx.strokeStyle = '#9ef5e8';
    ctx.fillStyle = '#9ef5e8';
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(toX(0), toY(0));
    ctx.lineTo(arrowTipX, toY(0));
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(arrowTipX, toY(0));
    ctx.lineTo(arrowTipX - 7, toY(0) - 3.5);
    ctx.lineTo(arrowTipX - 7, toY(0) + 3.5);
    ctx.closePath();
    ctx.fill();
  }

  // Draw enclosing large W± walls using their exact cross-section in the (d_f, d_w) plane
  for (const s of spheres) {
    if (!s.isWall || !s.onPlane) continue;
    if (s.name !== 'W− wall' && s.name !== 'W+ wall') continue;
    ctx.save();
    ctx.strokeStyle = 'rgba(174, 156, 232, 0.45)';
    ctx.lineWidth = 1.4;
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

    let fill = 'rgba(191, 173, 253, 0.16)';
    let stroke = 'rgba(191, 173, 253, 0.78)';
    if (isEmitter) {
      fill = state.lightOn ? 'rgba(255, 184, 98, 0.24)' : 'rgba(160, 148, 138, 0.14)';
      stroke = state.lightOn ? '#ffc676' : '#8d8680';
    } else if (s.material === 'glass') {
      fill = 'rgba(128, 224, 214, 0.14)';
      stroke = 'rgba(132, 234, 219, 0.80)';
    } else if (!s.sliced) {
      fill = 'rgba(148, 144, 176, 0.08)';
      stroke = 'rgba(155, 149, 184, 0.42)';
    }

    // Projected silhouette circle (radius R)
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

    // Inner cross-section circle when the (df, dw) plane intersects the sphere (dx^2+dy^2 < R^2)
    if (s.onPlane && s.planeRadius < s.radius - 0.01) {
      ctx.save();
      ctx.strokeStyle = isEmitter ? 'rgba(255, 224, 170, 0.55)' : 'rgba(235, 230, 255, 0.38)';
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
      ctx.lineWidth = isEmitter ? 3 : 2.2;
      ctx.beginPath();
      ctx.moveTo(cx - halfChord, toY(0));
      ctx.lineTo(cx + halfChord, toY(0));
      ctx.stroke();
    }

    // Witness emitter center dot + perpendicular d_w guide line to H
    if (isEmitter) {
      ctx.save();
      ctx.strokeStyle = state.lightOn ? 'rgba(255, 200, 120, 0.65)' : 'rgba(155, 148, 140, 0.4)';
      ctx.lineWidth = 1;
      ctx.setLineDash([2, 2]);
      ctx.beginPath();
      ctx.moveTo(cx, cy);
      ctx.lineTo(cx, toY(0));
      ctx.stroke();
      ctx.restore();

      ctx.fillStyle = state.lightOn ? '#ffd185' : '#9c9690';
      ctx.beginPath();
      ctx.arc(cx, cy, 3.2, 0, Math.PI * 2);
      ctx.fill();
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
  const dwStep = dwHalf > 4.2 ? 2 : dwHalf > 2.2 ? 2 : 1;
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
