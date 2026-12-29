import { createRenderer } from './renderer.js';
import { applySO4Step, composeCurrentFrame } from './optics.js';
import { initialLanguage, localizePage, saveLanguage, translate } from './i18n.js';
import { sceneCopy } from './scene-copy.js';
import { createViewer } from './viewer.js';
import { renderSliceCanvas } from './slice-plot.js';
import './diagrams.js';

const byId = id => document.getElementById(id);
const presets = [...document.querySelectorAll('[data-scene]')];
const planes = [...document.querySelectorAll('[data-plane]')];
const anglePresets = [...document.querySelectorAll('[data-angle]')];
const state = { scene: 'mirror', w: 0, angle: 0, plane: 'xw', bounces: 5, lightOn: true, frame: null, compose: false, eyeW: 0, language: initialLanguage() };
const canvas = byId('scene-canvas');
const sliceCanvas = byId('slice-canvas');
const sliceReadout = byId('slice-readout');
const wInput = byId('w'), angleInput = byId('angle'), bounceInput = byId('bounces'), eyeWInput = byId('eye-w');
const sweepWBtn = byId('sweep-w'), sweepAngleBtn = byId('sweep-angle');
const swapZWBtn = byId('swap-zw'), composeBtn = byId('compose-so4');
const dialog = byId('guide-dialog');
let xrStatus = 'checking', noticeKey = '', viewer;
let sweepMode = null, sweepRaf = 0, sweepLastTime = null, sweepPhase = 0, sweepAmp = 1.2, sweepLastW = null;
const languageButtons = [...document.querySelectorAll('[data-language]')];
const t = (key, values) => translate(state.language, key, values);

function formatAngle(degrees) {
  const snapped = Math.round(degrees * 2) / 2;
  const normalized = Object.is(snapped, -0) ? 0 : snapped;
  const text = Number.isInteger(normalized) ? String(normalized) : normalized.toFixed(1);
  return text.replace('-', '−') + '°';
}

function updateSweepButtons() {
  const wActive = sweepMode === 'w';
  const aActive = sweepMode === 'angle';
  sweepWBtn.setAttribute('aria-pressed', String(wActive));
  sweepWBtn.textContent = t(wActive ? 'sweepWStop' : 'sweepWStart');
  sweepAngleBtn.setAttribute('aria-pressed', String(aActive));
  sweepAngleBtn.textContent = t(aActive ? 'sweepAngleStop' : 'sweepAngleStart');
}

function stopSweep() {
  sweepMode = null;
  sweepLastTime = null;
  if (sweepRaf) {
    window.cancelAnimationFrame(sweepRaf);
    sweepRaf = 0;
  }
  updateSweepButtons();
}

function tickSweep(now) {
  sweepRaf = 0;
  if (!sweepMode || xrStatus === 'active' || document.hidden) {
    stopSweep();
    return;
  }
  const dt = sweepLastTime === null ? 0 : Math.min(0.05, Math.max(0, (now - sweepLastTime) / 1000));
  sweepLastTime = now;
  if (sweepMode === 'w') {
    sweepPhase += dt * (2 * Math.PI / 10);
    state.w = sweepAmp * Math.sin(sweepPhase);
    sweepLastW = state.w;
  } else if (sweepMode === 'angle') {
    const turn = 2 * Math.PI;
    state.angle = ((state.angle + dt * (24 * Math.PI / 180) + Math.PI) % turn + turn) % turn - Math.PI;
  }
  updateControls();
  if (sweepMode) sweepRaf = window.requestAnimationFrame(tickSweep);
}

function toggleSweep(mode) {
  if (xrStatus === 'active') return;
  if (sweepMode === mode) {
    stopSweep();
    return;
  }
  sweepMode = mode;
  sweepLastTime = null;
  if (mode === 'w') {
    if (sweepLastW === null || Math.abs(state.w - sweepLastW) > 1e-6) {
      sweepAmp = Math.max(1.2, Math.abs(state.w));
      sweepPhase = Math.asin(Math.max(-1, Math.min(1, state.w / sweepAmp)));
    }
    sweepLastW = state.w;
  }
  updateSweepButtons();
  if (!sweepRaf) sweepRaf = window.requestAnimationFrame(tickSweep);
}

function drawSlice() {
  renderSliceCanvas(sliceCanvas, state, viewer?.getTransform(), sliceReadout);
}

function updateRange(input, value) {
  input.value = value;
  const fraction = (input.valueAsNumber - Number(input.min)) / (Number(input.max) - Number(input.min));
  input.style.setProperty('--fill', (fraction * 100) + '%');
}

function updateControls() {
  if (xrStatus === 'active') return;
  updateRange(wInput, state.w.toFixed(2));
  const w = wInput.valueAsNumber;
  const label = (w > 0 ? '+' : '') + w.toFixed(2).replace('-', '−');
  byId('w-value').value = label;
  byId('viewport-w').textContent = 'ΔW = ' + label;
  updateRange(angleInput, (Math.round((state.angle * 180 / Math.PI) * 2) / 2).toFixed(1));
  const angleLabel = formatAngle(angleInput.valueAsNumber);
  byId('angle-value').value = state.frame ? angleLabel + ' · SO(4)' : angleLabel;
  updateRange(bounceInput, state.bounces);
  byId('bounce-value').value = state.bounces;
  byId('depth-readout').textContent = t('depthReadout', {count: state.bounces});
  byId('light').checked = state.lightOn;
  byId('compare-light').textContent = t(state.lightOn ? 'lightOffAction' : 'lightOnAction');
  const scene = sceneCopy(state.language, state.scene);
  byId('scene-title').textContent = scene.title;
  byId('experiment-title').textContent = scene.heading;
  byId('experiment-detail').textContent = scene.detail;
  for (const button of presets) button.setAttribute('aria-pressed', button.dataset.scene === state.scene);
  for (const button of planes) button.setAttribute('aria-pressed', button.dataset.plane === state.plane);
  const currentDeg = Math.round(angleInput.valueAsNumber * 2) / 2;
  for (const button of anglePresets) button.setAttribute('aria-pressed', String(!state.frame && currentDeg === Number(button.dataset.angle)));
  if (swapZWBtn) {
    const disabled = state.scene === 'room';
    swapZWBtn.disabled = disabled;
    swapZWBtn.title = disabled ? t('swapZWDisabledRoom') : t('swapZWTip');
    const swapped = !state.frame && state.plane === 'zw' && Math.abs(Math.abs(state.angle) - Math.PI / 2) < 0.02;
    swapZWBtn.setAttribute('aria-pressed', String(swapped));
  }
  if (composeBtn) {
    composeBtn.setAttribute('aria-pressed', String(state.compose));
    composeBtn.textContent = t(state.compose ? 'composeSO4On' : 'composeSO4Off');
  }
  if (eyeWInput) {
    updateRange(eyeWInput, (state.eyeW || 0).toFixed(2));
    byId('eye-w-value').value = (state.eyeW || 0).toFixed(2);
  }
  drawSlice();
  viewer?.requestRender();
}

function resetCamera() {
  stopSweep();
  state.angle = state.w = 0;
  state.plane = 'xw';
  state.frame = null;
  if (xrStatus !== 'active') viewer?.resetView();
  updateControls();
}

function swapZW() {
  if (state.scene === 'room') return;
  stopSweep();
  const isAt90 = !state.frame && state.plane === 'zw' && Math.abs(state.angle - Math.PI / 2) < 0.02;
  state.frame = null;
  state.plane = 'zw';
  state.angle = isAt90 ? 0 : Math.PI / 2;
  updateControls();
}

function changeScene(scene) {
  state.scene = scene;
  resetCamera();
}

function setW(value) {
  state.w = Math.min(1.5, Math.max(-1.5, value));
  updateControls();
}

function toggleLight() {
  state.lightOn = !state.lightOn;
  updateControls();
}

function showGuide(key = '') {
  noticeKey = key;
  byId('xr-notice').textContent = key ? t(key) : '';
  byId('xr-notice').hidden = !key;
  if (!dialog.open) dialog.showModal();
}

function updateVRButton() {
  const keys = { checking: 'vrChecking', starting: 'vrStarting', active: 'vrExit' };
  byId('vr').disabled = xrStatus === 'checking' || xrStatus === 'starting';
  byId('vr-label').textContent = t(keys[xrStatus] || 'vrEnter');
}

function updateXR(status) {
  xrStatus = status;
  if (status === 'active') stopSweep();
  updateVRButton();
  updateControls();
}

function updateLanguage(language) {
  state.language = language;
  localizePage(language);
  for (const button of languageButtons) button.setAttribute('aria-pressed', button.dataset.language === language);
  for (const button of presets) {
    const scene = sceneCopy(language, button.dataset.scene);
    button.querySelector('span').textContent = scene.label;
    button.title = scene.title;
  }
  if (noticeKey) byId('xr-notice').textContent = t(noticeKey);
  if (!byId('render-error').hidden) byId('render-error').textContent = t('webglUnavailable');
  updateSweepButtons();
  updateVRButton();
  updateControls();
}

for (const button of languageButtons) button.addEventListener('click', () => {
  const language = button.dataset.language;
  saveLanguage(language);
  updateLanguage(language);
});
byId('help').addEventListener('click', () => showGuide());
byId('dialog-close').addEventListener('click', () => dialog.close());
dialog.addEventListener('click', event => {
  if (event.target !== dialog) return;
  const r = dialog.getBoundingClientRect();
  if (event.clientX < r.left || event.clientX > r.right || event.clientY < r.top || event.clientY > r.bottom) dialog.close();
});
byId('vr').addEventListener('click', () => {
  if (xrStatus === 'available' || xrStatus === 'active') viewer.enterVR();
  else if (xrStatus === 'insecure') showGuide('vrInsecure');
  else if (!viewer) showGuide('vrNoWebGL');
  else showGuide('vrUnsupported');
});
for (const button of presets) button.addEventListener('click', () => changeScene(button.dataset.scene));
for (const button of planes) button.addEventListener('click', () => {
  if (state.compose && button.dataset.plane !== state.plane) {
    state.frame = composeCurrentFrame(state);
    state.angle = 0;
  }
  state.plane = button.dataset.plane;
  updateControls();
});
swapZWBtn?.addEventListener('click', swapZW);
composeBtn?.addEventListener('click', () => {
  state.compose = !state.compose;
  if (!state.compose) state.frame = null;
  updateControls();
});
eyeWInput?.addEventListener('input', () => {
  state.eyeW = Math.min(0.2, Math.max(0, eyeWInput.valueAsNumber));
  updateControls();
});
wInput.addEventListener('input', () => {
  if (sweepMode === 'w') stopSweep();
  setW(wInput.valueAsNumber);
});
sweepWBtn.addEventListener('click', () => toggleSweep('w'));
byId('reset-w').addEventListener('click', () => {
  if (sweepMode === 'w') stopSweep();
  setW(0);
});
angleInput.addEventListener('input', () => {
  if (sweepMode === 'angle') stopSweep();
  state.angle = angleInput.valueAsNumber * Math.PI / 180;
  updateControls();
});
sweepAngleBtn.addEventListener('click', () => toggleSweep('angle'));
for (const button of anglePresets) button.addEventListener('click', () => {
  if (sweepMode === 'angle') stopSweep();
  const deg = Number(button.dataset.angle);
  if (deg === 0) state.frame = null;
  state.angle = deg * Math.PI / 180;
  updateControls();
});
document.addEventListener('visibilitychange', () => {
  if (document.hidden && sweepMode) stopSweep();
});
if (sliceCanvas) new ResizeObserver(drawSlice).observe(sliceCanvas);
bounceInput.addEventListener('input', () => {
  state.bounces = bounceInput.valueAsNumber;
  updateControls();
});
byId('compare-light').addEventListener('click', toggleLight);
byId('light').addEventListener('change', event => {
  state.lightOn = event.currentTarget.checked;
  updateControls();
});
byId('zoom-in').addEventListener('click', () => viewer?.zoomBy(.85));
byId('zoom-out').addEventListener('click', () => viewer?.zoomBy(1/.85));
byId('camera-reset').addEventListener('click', resetCamera);
canvas.addEventListener('keydown', event => {
  if (event.key === 'ArrowRight' || event.key === 'ArrowLeft') {
    event.preventDefault();
    if (sweepMode === 'w') stopSweep();
    setW(state.w + (event.key === 'ArrowRight' ? .05 : -.05));
  } else if (event.key === ' ' && viewer) {
    event.preventDefault();
    if (!event.repeat) toggleLight();
  } else if (event.key === ',' || event.key === 'z' || event.key === 'Z') {
    event.preventDefault();
    if (!event.repeat) swapZW();
  }
});

updateLanguage(state.language);
try {
  const renderer = createRenderer(canvas);
  viewer = createViewer(canvas, renderer, {
    getState: () => state,
    onXRStatus: updateXR,
    onXRSelect: toggleLight,
    onXRAxis: (axis, dt) => {
      if (sweepMode === 'w') stopSweep();
      setW(state.w + axis * dt * .8);
    },
    onXRRotate: (axis, dt) => {
      const turn = 2 * Math.PI;
      state.angle = ((state.angle + axis * dt + Math.PI) % turn + turn) % turn - Math.PI;
    },
    onXRSqueeze: handedness => {
      if (handedness === 'left') {
        const next = (planes.findIndex(button => button.dataset.plane === state.plane) + 1) % planes.length;
        if (state.compose) {
          state.frame = composeCurrentFrame(state);
          state.angle = 0;
        }
        state.plane = planes[next].dataset.plane;
      } else {
        const next = (presets.findIndex(button => button.dataset.scene === state.scene) + 1) % presets.length;
        changeScene(presets[next].dataset.scene);
      }
    },
    onGamepad4D: (dx, dy, dt) => {
      // Commit any active single-plane angle first so XW/YW steps act in the displayed world frame.
      if (sweepMode === 'angle') stopSweep();
      state.compose = true;
      if (state.angle !== 0) {
        state.frame = composeCurrentFrame(state);
        state.angle = 0;
      }
      if (Math.abs(dx) > 0) state.frame = applySO4Step(state.frame, 'xw', dx * dt * 1.1);
      if (Math.abs(dy) > 0) state.frame = applySO4Step(state.frame, 'yw', dy * dt * 1.1);
      updateControls();
    },
    onGamepadAction: action => {
      if (action === 'swapZW') swapZW();
      else if (action === 'reset') resetCamera();
      else if (action === 'prevScene' || action === 'nextScene') {
        const delta = action === 'nextScene' ? 1 : -1;
        const idx = presets.findIndex(button => button.dataset.scene === state.scene);
        changeScene(presets[(idx + delta + presets.length) % presets.length].dataset.scene);
      }
    },
    onError: showGuide,
    onViewChange: drawSlice
  });
  drawSlice();
} catch (error) {
  console.error(error);
  byId('render-error').textContent = t('webglUnavailable');
  byId('render-error').hidden = false;
  updateXR('unsupported');
  for (const button of document.querySelectorAll('.controls button, .controls input, .camera-tools button, #compare-light')) button.disabled = true;
}
