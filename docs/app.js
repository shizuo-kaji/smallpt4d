import { createRenderer } from './renderer.js';
import { applySO4Step, composeCurrentFrame, isAnimatedScene } from './optics.js';
import { initialLanguage, localizePage, saveLanguage, translate } from './i18n.js';
import { sceneCopy } from './scene-copy.js';
import { createViewer } from './viewer.js';
import { attachSliceInteraction, renderSliceCanvas } from './slice-plot.js';
import './diagrams.js';

const byId = id => document.getElementById(id);
const appMain = byId('app-main');
const modeButtons = [...document.querySelectorAll('[data-mode-btn]')];
const stepButtons = [...document.querySelectorAll('[data-step]')];
const presets = [...document.querySelectorAll('[data-scene]')];
const explainSceneButtons = [...document.querySelectorAll('[data-explain-scene]')];
const explainBounceButtons = [...document.querySelectorAll('[data-explain-bounces]')];
const planes = [...document.querySelectorAll('[data-plane]')];
const anglePresets = [...document.querySelectorAll('[data-angle]')];
const languageButtons = [...document.querySelectorAll('[data-language]')];

const prefersReducedMotion = typeof window !== 'undefined' && window.matchMedia?.('(prefers-reduced-motion: reduce)').matches;
const state = {
  mode: 'explore',
  explainStep: 1,
  scene: 'orbit',
  w: 0,
  angle: 0,
  plane: 'xw',
  bounces: 5,
  lightOn: true,
  playing: !prefersReducedMotion,
  time: 0,
  frame: null,
  compose: false,
  eyeW: 0,
  language: initialLanguage()
};

const EXPLAIN_STEPS = {
  1: { scene: 'mirror', bounces: 0, w: 0, plane: 'zw', angle: 0, lightOn: true, titleKey: 'step1Title', bodyKey: 'step1Body' },
  2: { scene: 'mirror', bounces: 1, w: 0, plane: 'zw', angle: 0, lightOn: true, titleKey: 'step2Title', bodyKey: 'step2Body' },
  3: { scene: 'glass', bounces: 2, w: 0, plane: 'zw', angle: 0, lightOn: true, titleKey: 'step3Title', bodyKey: 'step3Body' },
  4: { scene: 'mirror', bounces: 1, w: 0, plane: 'zw', angle: Math.PI / 2, lightOn: true, titleKey: 'step4Title', bodyKey: 'step4Body' }
};

const canvas = byId('scene-canvas');
const sliceCanvas = byId('slice-canvas');
const sliceReadout = byId('slice-readout');
const wInput = byId('w');
const angleInput = byId('angle');
const bounceInput = byId('bounces');
const eyeWInput = byId('eye-w');
const explainWInput = byId('explain-w');
const explainAngleInput = byId('explain-angle');
const explainLightInput = byId('explain-light');
const sweepWBtn = byId('sweep-w');
const sweepAngleBtn = byId('sweep-angle');
const swapZWBtn = byId('swap-zw');
const composeBtn = byId('compose-so4');
const togglePlayBtn = byId('toggle-play');
const playSep = byId('play-sep');
const sceneActionBtn = byId('scene-action');
const dialog = byId('guide-dialog');

let xrStatus = 'checking';
let noticeKey = '';
let viewer;
let explainInitialized = false;
let sweepMode = null;
let animRaf = 0;
let animLastTime = null;
let sweepPhase = 0;
let sweepAmp = 1.2;
let sweepLastW = null;

const t = (key, values) => translate(state.language, key, values);

function formatAngle(degrees) {
  const snapped = Math.round(degrees * 2) / 2;
  const normalized = Object.is(snapped, -0) ? 0 : snapped;
  const text = Number.isInteger(normalized) ? String(normalized) : normalized.toFixed(1);
  return text.replace('-', '−') + '°';
}

function updateRange(input, value) {
  if (!input) return;
  input.value = value;
  const fraction = (input.valueAsNumber - Number(input.min)) / (Number(input.max) - Number(input.min));
  input.style.setProperty('--fill', (fraction * 100) + '%');
}

function drawSlice() {
  if (state.mode !== 'explain') return;
  renderSliceCanvas(sliceCanvas, state, viewer?.getTransform(), sliceReadout);
}

function updateSweepButtons() {
  const wActive = sweepMode === 'w';
  const aActive = sweepMode === 'angle';
  sweepWBtn.textContent = t(wActive ? 'sweepWStop' : 'sweepWStart');
  sweepAngleBtn.textContent = t(aActive ? 'sweepAngleStop' : 'sweepAngleStart');
}

function needsAnimLoop() {
  return xrStatus !== 'active' && !document.hidden && (sweepMode !== null || (state.playing && isAnimatedScene(state.scene)));
}

function syncAnimLoop() {
  if (needsAnimLoop()) {
    if (!animRaf) {
      animLastTime = null;
      animRaf = window.requestAnimationFrame(tickAnim);
    }
  } else if (animRaf) {
    window.cancelAnimationFrame(animRaf);
    animRaf = 0;
    animLastTime = null;
  }
}

function stopSweep() {
  sweepMode = null;
  sweepLastTimeReset();
  updateSweepButtons();
  syncAnimLoop();
}

function sweepLastTimeReset() {
  if (!state.playing || !isAnimatedScene(state.scene)) animLastTime = null;
}

function tickAnim(now) {
  animRaf = 0;
  if (!needsAnimLoop()) {
    animLastTime = null;
    return;
  }
  const dt = animLastTime === null ? 0 : Math.min(0.05, Math.max(0, (now - animLastTime) / 1000));
  animLastTime = now;

  let changedControl = false;
  if (state.playing && isAnimatedScene(state.scene)) {
    state.time += dt;
  }
  if (sweepMode === 'w') {
    sweepPhase += dt * (2 * Math.PI / 10);
    state.w = sweepAmp * Math.sin(sweepPhase);
    sweepLastW = state.w;
    changedControl = true;
  } else if (sweepMode === 'angle') {
    const turn = 2 * Math.PI;
    state.angle = ((state.angle + dt * (24 * Math.PI / 180) + Math.PI) % turn + turn) % turn - Math.PI;
    changedControl = true;
  }

  if (changedControl) {
    updateControls();
  } else {
    drawSlice();
    viewer?.requestRender();
  }
  syncAnimLoop();
}

function toggleSweep(mode) {
  if (xrStatus === 'active') return;
  if (sweepMode === mode) {
    stopSweep();
    return;
  }
  sweepMode = mode;
  if (mode === 'w') {
    if (sweepLastW === null || Math.abs(state.w - sweepLastW) > 1e-6) {
      sweepAmp = Math.max(1.2, Math.abs(state.w));
      sweepPhase = Math.asin(Math.max(-1, Math.min(1, state.w / sweepAmp)));
    }
    sweepLastW = state.w;
  }
  updateSweepButtons();
  syncAnimLoop();
}

function updateSceneActionButton() {
  const sc = sceneCopy(state.language, state.scene);
  let active = false;
  if (state.scene === 'orbit' || state.scene === 'clifford') active = state.bounces === 0;
  else if (state.scene === 'mirror') active = state.bounces === 0;
  else if (state.scene === 'glass' || state.scene === 'relay') active = state.bounces < 2;
  else if (state.scene === 'room') active = sweepMode === 'w';
  else if (state.scene === 'cell24') active = !state.frame && state.plane === 'zw' && Math.abs(state.angle - Math.PI / 4) < 0.04;
  else if (state.scene === 'tir') active = state.w < -0.15;
  const inverted = state.scene === 'room' || state.scene === 'cell24' || state.scene === 'tir';
  sceneActionBtn.querySelector('span').textContent = (active !== inverted) ? sc.actionOn : sc.actionOff;
}

function triggerSceneAction() {
  if (state.scene === 'orbit' || state.scene === 'clifford') {
    state.bounces = state.bounces === 0 ? 5 : 0;
    updateControls();
  } else if (state.scene === 'mirror') {
    state.lightOn = true;
    state.bounces = state.bounces === 0 ? 1 : 0;
    updateControls();
  } else if (state.scene === 'glass' || state.scene === 'relay') {
    state.lightOn = true;
    state.bounces = state.bounces < 2 ? 2 : 1;
    updateControls();
  } else if (state.scene === 'room') {
    toggleSweep('w');
    updateSceneActionButton();
  } else if (state.scene === 'cell24') {
    stopSweep();
    const at45 = !state.frame && state.plane === 'zw' && Math.abs(state.angle - Math.PI / 4) < 0.04;
    state.frame = null;
    state.plane = 'zw';
    state.angle = at45 ? 0 : Math.PI / 4;
    state.bounces = at45 ? 1 : 0;
    state.lightOn = true;
    updateControls();
  } else if (state.scene === 'tir') {
    stopSweep();
    state.w = state.w < -0.15 ? 0 : -0.30;
    state.lightOn = true;
    state.bounces = 1;
    updateControls();
  }
}

function updatePlayButton() {
  const animated = isAnimatedScene(state.scene);
  togglePlayBtn.hidden = !animated;
  playSep.hidden = !animated;
  if (!animated) return;
  const label = t(state.playing ? 'pauseAnim' : 'playAnim');
  togglePlayBtn.setAttribute('aria-label', label);
  togglePlayBtn.title = label;
  const icon = togglePlayBtn.querySelector('ui-icon');
  if (icon) icon.setAttribute('name', state.playing ? 'pause' : 'play');
}

function matchesExplainStep(stepNum) {
  const step = EXPLAIN_STEPS[stepNum];
  if (!step) return false;
  return !state.frame
    && state.scene === step.scene
    && state.bounces === step.bounces
    && state.plane === step.plane
    && state.lightOn === step.lightOn
    && Math.abs(state.w - step.w) < 0.015
    && Math.abs(state.angle - step.angle) < 0.015;
}

function updateControls() {
  if (xrStatus === 'active') return;
  const wVal = state.w.toFixed(2);
  const wNum = Number(wVal);
  const wLabel = (wNum > 0 ? '+' : '') + wVal.replace('-', '−');
  updateRange(wInput, wVal);
  updateRange(explainWInput, wVal);
  byId('w-value').value = wLabel;
  byId('explain-w-value').value = wLabel;
  byId('viewport-w').textContent = 'ΔW = ' + wLabel;

  const deg = Math.round((state.angle * 180 / Math.PI) * 2) / 2;
  const degStr = deg.toFixed(1);
  const angleLabel = formatAngle(deg);
  updateRange(angleInput, degStr);
  updateRange(explainAngleInput, degStr);
  byId('angle-value').value = state.frame ? angleLabel + ' · SO(4)' : angleLabel;
  byId('explain-angle-value').value = angleLabel;

  updateRange(bounceInput, state.bounces);
  byId('bounce-value').value = state.bounces;
  byId('depth-readout').textContent = t('depthReadout', { count: state.bounces });

  byId('light').checked = state.lightOn;
  explainLightInput.checked = state.lightOn;

  const scene = sceneCopy(state.language, state.scene);
  byId('scene-title').textContent = scene.title;
  byId('experiment-title').textContent = scene.heading;
  byId('experiment-detail').textContent = scene.detail;

  for (const button of presets) button.setAttribute('aria-pressed', String(button.dataset.scene === state.scene));
  for (const button of explainSceneButtons) {
    button.setAttribute('aria-pressed', String(button.dataset.explainScene === state.scene));
    button.textContent = sceneCopy(state.language, button.dataset.explainScene).label;
  }
  for (const button of explainBounceButtons) {
    button.setAttribute('aria-pressed', String(Number(button.dataset.explainBounces) === state.bounces));
  }
  for (const button of planes) button.setAttribute('aria-pressed', String(button.dataset.plane === state.plane));
  for (const button of anglePresets) button.setAttribute('aria-pressed', String(!state.frame && deg === Number(button.dataset.angle)));
  for (const button of modeButtons) button.setAttribute('aria-pressed', String(button.dataset.modeBtn === state.mode));

  if (state.explainStep !== null && !matchesExplainStep(state.explainStep)) {
    state.explainStep = null;
  }
  for (const button of stepButtons) button.setAttribute('aria-pressed', String(Number(button.dataset.step) === state.explainStep));
  const stepMeta = state.explainStep ? EXPLAIN_STEPS[state.explainStep] : null;
  byId('step-title').textContent = t(stepMeta ? stepMeta.titleKey : 'stepCustomTitle');
  byId('step-body').textContent = t(stepMeta ? stepMeta.bodyKey : 'stepCustomBody');

  const explainAngleLabel = byId('explain-angle-label');
  if (explainAngleLabel) {
    explainAngleLabel.textContent = state.plane === 'zw' && !state.frame
      ? t('workbenchZW')
      : t('workbenchPlaneAngle', { plane: state.frame ? 'SO(4)' : state.plane.toUpperCase() });
  }
  const dragHintEl = document.querySelector('.slice-drag-hint');
  if (dragHintEl) {
    const tiltedZW = !state.frame && state.plane === 'zw' && Math.abs(Math.sin(state.angle)) > 0.35;
    dragHintEl.textContent = t(tiltedZW ? 'sliceDragHintTilted' : 'sliceDragHint');
  }

  if (swapZWBtn) {
    swapZWBtn.disabled = false;
    swapZWBtn.title = t('swapZWTip');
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

  updatePlayButton();
  updateSceneActionButton();
  drawSlice();
  viewer?.requestRender();
}

function applyExplainStep(stepNum) {
  const step = EXPLAIN_STEPS[stepNum];
  if (!step) return;
  stopSweep();
  state.explainStep = stepNum;
  state.scene = step.scene;
  state.bounces = step.bounces;
  state.w = step.w;
  state.plane = step.plane;
  state.angle = step.angle;
  state.lightOn = step.lightOn;
  state.frame = null;
  if (xrStatus !== 'active') viewer?.resetView(step.scene);
  updateControls();
  syncAnimLoop();
}

function setMode(mode, forceResetStep = false) {
  stopSweep();
  state.mode = mode;
  appMain.dataset.mode = mode;
  if (mode === 'explain' && (!explainInitialized || forceResetStep)) {
    explainInitialized = true;
    applyExplainStep(1);
    return;
  }
  updateControls();
  window.requestAnimationFrame(() => {
    drawSlice();
    viewer?.requestRender();
  });
}

function resetCamera() {
  stopSweep();
  state.angle = state.w = 0;
  state.plane = 'xw';
  state.frame = null;
  if (xrStatus !== 'active') viewer?.resetView(state.scene);
  updateControls();
}

function swapZW() {
  stopSweep();
  const isAt90 = !state.frame && state.plane === 'zw' && Math.abs(state.angle - Math.PI / 2) < 0.02;
  state.frame = null;
  state.plane = 'zw';
  state.angle = isAt90 ? 0 : Math.PI / 2;
  updateControls();
}

function changeScene(scene) {
  state.scene = scene;
  if (isAnimatedScene(scene)) {
    state.time = 0;
    state.playing = true;
  }
  resetCamera();
  syncAnimLoop();
}

function setW(value) {
  state.w = Math.min(1.5, Math.max(-1.5, value));
  updateControls();
}

function toggleLight() {
  state.lightOn = !state.lightOn;
  updateControls();
}

function togglePlay() {
  if (!isAnimatedScene(state.scene)) return;
  state.playing = !state.playing;
  updatePlayButton();
  syncAnimLoop();
  viewer?.requestRender();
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
  updateVRButton();
  syncAnimLoop();
  updateControls();
}

function updateLanguage(language) {
  state.language = language;
  localizePage(language);
  for (const button of languageButtons) button.setAttribute('aria-pressed', String(button.dataset.language === language));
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

// Event bindings
for (const button of modeButtons) {
  button.addEventListener('click', () => setMode(button.dataset.modeBtn));
}
byId('open-explain').addEventListener('click', () => setMode('explain', true));
for (const button of stepButtons) {
  button.addEventListener('click', () => applyExplainStep(Number(button.dataset.step)));
}
for (const button of explainSceneButtons) {
  button.addEventListener('click', () => changeScene(button.dataset.explainScene));
}
for (const button of explainBounceButtons) {
  button.addEventListener('click', () => {
    state.bounces = Number(button.dataset.explainBounces);
    updateControls();
  });
}
for (const button of languageButtons) {
  button.addEventListener('click', () => {
    const language = button.dataset.language;
    saveLanguage(language);
    updateLanguage(language);
  });
}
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
explainWInput.addEventListener('input', () => {
  if (sweepMode === 'w') stopSweep();
  setW(explainWInput.valueAsNumber);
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
explainAngleInput.addEventListener('input', () => {
  if (sweepMode === 'angle') stopSweep();
  state.angle = explainAngleInput.valueAsNumber * Math.PI / 180;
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
bounceInput.addEventListener('input', () => {
  state.bounces = bounceInput.valueAsNumber;
  updateControls();
});
byId('light').addEventListener('change', event => {
  state.lightOn = event.currentTarget.checked;
  updateControls();
});
explainLightInput.addEventListener('change', event => {
  state.lightOn = event.currentTarget.checked;
  updateControls();
});
togglePlayBtn.addEventListener('click', togglePlay);
sceneActionBtn.addEventListener('click', triggerSceneAction);
byId('zoom-in').addEventListener('click', () => viewer?.zoomBy(.85));
byId('zoom-out').addEventListener('click', () => viewer?.zoomBy(1 / .85));
byId('camera-reset').addEventListener('click', resetCamera);

canvas.addEventListener('keydown', event => {
  if (event.ctrlKey || event.metaKey || event.altKey) return;
  if (event.key === 'ArrowRight' || event.key === 'ArrowLeft') {
    event.preventDefault();
    if (sweepMode === 'w') stopSweep();
    setW(state.w + (event.key === 'ArrowRight' ? .05 : -.05));
  } else if (event.key === ' ' && viewer) {
    event.preventDefault();
    if (!event.repeat) toggleLight();
  } else if (event.key === 'p' || event.key === 'P') {
    event.preventDefault();
    if (!event.repeat) togglePlay();
  } else if (event.key === ',' || event.key === 'z' || event.key === 'Z') {
    event.preventDefault();
    if (!event.repeat) swapZW();
  }
});

document.addEventListener('visibilitychange', () => syncAnimLoop());
attachSliceInteraction(sliceCanvas, {
  getW: () => state.w,
  onDragW: nextW => {
    if (sweepMode === 'w') stopSweep();
    setW(nextW);
  }
});
if (sliceCanvas) new ResizeObserver(drawSlice).observe(sliceCanvas);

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
    onXRAnimate: dt => {
      if (state.playing && isAnimatedScene(state.scene)) state.time += dt;
    },
    onGamepad4D: (dx, dy, dt) => {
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
  syncAnimLoop();
} catch (error) {
  console.error(error);
  byId('render-error').textContent = t('webglUnavailable');
  byId('render-error').hidden = false;
  updateXR('unsupported');
  for (const el of document.querySelectorAll('.controls button, .controls input, .camera-tools button, #scene-action, .workbench-controls button, .workbench-controls input')) {
    el.disabled = true;
  }
}
