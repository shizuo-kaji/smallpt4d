const messages = {
  ja: {
    pageTitle: '4D レイトレーサー · smallpt4D',
    description: '4次元空間を進む光の反射・屈折・散乱を両眼で観察する WebXR パストレーサー。',
    navigation: 'ナビゲーション',
    language: '表示言語',
    help: '操作ガイド',
    heading: '4D レイトレーサー',
    introduction: '鏡とガラスを通して、4次元空間を進む光を観察する。',
    canvasLabel: '4次元パストレーシングの映像。ドラッグで視点を回転。左右の矢印キーでカメラを W 方向に移動。',
    pathTracing: '4次元パストレーシング',
    viewControls: '視点の操作',
    zoomIn: '拡大',
    zoomOut: '縮小',
    resetView: '基準視点に戻す',
    dragHint: 'ドラッグで視点を回転',
    swipeHint: 'スワイプで視点を回転',
    secondaryRays: '二次光線',
    depthReadout: '最大 {count} 回',
    controls: 'シーンとカメラの操作',
    scenes: 'シーン',
    chooseScene: 'シーンを選択',
    bounces: '二次光線の追跡回数',
    orangeLight: '橙色の光源',
    cameraW: 'カメラの W 移動量',
    rotation: 'カメラの4次元回転',
    rotationPlane: '4次元の回転平面',
    rotationAngle: '4次元の回転角度',
    close: '閉じる',
    opticsHeading: '鏡に映る4次元目',
    opticsExplanation: '各眼から出た一次光線は、視点と2次元の撮像面が張る3次元空間を進みます。超球面で反射・屈折・散乱した光線は、この空間の外にある光源にも届きます。',
    opticalExperiment: '「鏡面」の基準視点で、橙色の光源を点灯して「二次光線の追跡回数」を 0 にします。次に 1 に上げると、1回の反射で光源に届き、鏡に橙色の像が現れます。',
    browserControls: 'ブラウザーでの操作',
    orbitZoom: '視点を回す・拡大する',
    orbitZoomHow: 'ドラッグ・ホイール／ピンチ',
    homeHow: '映像内の照準ボタン',
    keyboard: '描画領域を選択中',
    keyboardW: '← → でカメラを W 方向へ移動',
    keyboardLight: 'スペースで光源を点灯・消灯',
    xrControls: 'VR コントローラー',
    sticks: 'スティック左右／上下',
    stickHow: 'カメラの W 移動／4次元回転',
    trigger: 'トリガー',
    triggerHow: '光源の点灯・消灯',
    grips: '左／右グリップ',
    gripsHow: '回転平面／シーンの切り替え',
    lightOffAction: '光源を消す',
    lightOnAction: '光源を点ける',
    vrEnter: 'VR で見る',
    vrChecking: 'VR を確認中',
    vrStarting: 'VR を起動中',
    vrExit: 'VR を終了',
    vrInsecure: 'VR を利用するには、ヘッドセットのブラウザーで HTTPS のページを開いてください。',
    vrNoWebGL: 'VR 表示には WebGL と WebXR に対応したブラウザーが必要です。',
    vrUnsupported: 'このブラウザーでは VR ヘッドセットを利用できません。WebXR 対応のヘッドセットで同じページを開くと、シーンを立体視できます。',
    webglUnavailable: 'WebGL を開始できませんでした。ブラウザーのグラフィック設定をご確認ください。',
    vrExitFailed: 'VR を終了できませんでした。ヘッドセットのシステムメニューから終了してください。',
    vrPermissionDenied: 'VR の利用が許可されませんでした。もう一度「VR で見る」を選び、利用を許可してください。',
    vrStartFailed: 'VR を開始できませんでした。ヘッドセットの接続を確認して、もう一度お試しください。',
    graphicsInterrupted: '描画が中断されました。シーンが再表示されたら、もう一度「VR で見る」を選んでください。',
    graphicsRestoreFailed: '描画を再開できませんでした。ページを再読み込みしてください。',
    hudLightOn: '橙色の光源　点灯',
    hudLightOff: '橙色の光源　消灯',
    hudCamera: 'カメラ ΔW　{w}',
    hudRotation: '{plane} 回転　{angle}°',
    hudStick: 'スティック　左右で W 移動・上下で 4D 回転',
    hudTrigger: 'トリガー　光源の点灯／消灯',
    hudLeftGrip: '左グリップ　回転平面',
    hudRightGrip: '右グリップ　シーン切替',
    sweepWStart: 'W を往復',
    sweepWStop: '停止',
    sweepAngleStart: '回転再生',
    sweepAngleStop: '停止',
    resetZero: '0 に戻す',
    resetAngle: '0°',
    anglePreset45: '45°',
    anglePreset90: '90°',
    sliceSectionHeading: '断面と数理モデル',
    sliceSectionIntro: 'カメラの3次元超平面 H と各超球の (d_f, d_w) 平面への直交射影を示します。内側の細い実円が平面上の厳密な断面です（壁・床を除く）。',
    sliceCanvasLabel: 'カメラ超平面 H と各超球の (d_f, d_w) 平面への直交射影図。',
    sliceLegendChord: 'H 上の断面半径 r = √(R² − d_w²)',
    sliceLegendEmitter: '橙色の光源（破線は H の外）',
    sliceLegendMiss: '|d_w| ≥ R（一次光線から不可視）',
    sliceSummary: '壁・床を除く交差 {sliced} 個 · H 外 {outside} 個 · 光源 d_w = {dw}, R = {radius}（{status}）',
    sliceSummaryNoEmitter: '壁・床を除く交差 {sliced} 個 · H 外 {outside} 個',
    sliceEmitterIn: '交差 r = {r}',
    sliceEmitterOut: 'H の外',
    schemeCaption: '4次元レイトレーシングにおけるレイと超球の交差、超平面断面 H ∩ S³、および WebGL/WebXR ビューアでの SO(4) 埋め込みと投影の模式図。',
    schemeAlt: '4次元空間でのレイと超球の交差、カメラ超平面 H による2次元球面 S² 断面、および WebGL/WebXR ビューアの埋め込み・投影処理を示す3パネルの模式図。',
    mathHeading: '4次元レイ交差と光学の定式化',
    mathRayTitle: '1. レイと超球の交差',
    mathRayNote: 'r(t) = o + t d（‖d‖ = 1）と中心 c・半径 R の超球 S³(c, R) の交差は、2次元の (d, δ) 平面に閉じているため3次元と同一の式で解けます。WebGL では数値安定な垂直成分 p を使い、ε より大きい最小の正の t を採用します。',
    mathSliceTitle: '2. 超平面断面とカメラ埋め込み',
    mathSliceNote: '既定の ZW 傾き π/10 と選択した回転平面（XW / YW / ZW）の回転を合成した B ∈ SO(4) が、3次元カメラ座標を ℝ⁴ へ等長に埋め込みます。ΔW はワールド W 座標の平行移動です。超球 S³(c, R) が H と半径 r > 0 の2次元球面 S² で交わる条件は |d_w| < R です（|d_w| = R は1点接触）。',
    mathPlaneTitle: '3. 一般の4次元超平面との交差',
    mathPlaneNote: '単位法線 n_Π と通過点 p₀ で定まる超平面 Π との交点は、n_Π·d ≠ 0 のとき1つの内積比で求まります（参考式）。Web ビューアの囲い壁は R = 40（C++ では R = 10⁵）の巨大な超球で近似し、交点の接超平面 TₓS³ 上で反射・屈折・散乱を計算します。',
    mathOpticsTitle: '4. 反射・屈折・S³ 上の拡散散乱',
    mathOpticsNote: 'ガラスは入射時 η = 1/1.5、出射時 η = 1.5 を用い、出射時の臨界角は θ_c = arcsin(1/1.5) ≈ 41.8° です。n_ℓ はレイ d と逆向き（d·n_ℓ < 0）に揃えた法線です。フレネル反射率は Schlick 近似（R₀ = 0.04）を入射時は入射角、出射時は透過角で評価します。拡散光線は単位3次元球面 S³ 上に一様抽出し、必要なら反転して入射側（d_new·n_ℓ ≥ 0 の半球）へ揃えます。',
    footerAttribution: 'smallpt4D — Shizuo Kaji（Kevin Beason の smallpt に基づく）。交差・反射・屈折・拡散散乱の法則は C++・OpenCL・WebGL/WebXR で共通です。'
  },
  en: {
    pageTitle: '4D Ray Tracer · smallpt4D',
    description: 'A WebXR path tracer for exploring how light reflects, refracts and scatters in four dimensions.',
    navigation: 'Navigation',
    language: 'Display language',
    help: 'Guide',
    heading: '4D Ray Tracer',
    introduction: 'Explore how light travels in four dimensions through mirrors and glass.',
    canvasLabel: 'Four-dimensional path-traced view. Drag to orbit. Use the left and right arrow keys to move the camera along W.',
    pathTracing: '4D PATH TRACING',
    viewControls: 'View controls',
    zoomIn: 'Zoom in',
    zoomOut: 'Zoom out',
    resetView: 'Restore home view',
    dragHint: 'Drag to orbit',
    swipeHint: 'Swipe to orbit',
    secondaryRays: 'Secondary rays',
    depthReadout: 'Up to {count}',
    controls: 'Scene and camera controls',
    scenes: 'Scenes',
    chooseScene: 'Choose a scene',
    bounces: 'Bounce limit per path',
    orangeLight: 'Orange emitter',
    cameraW: 'Camera offset along W',
    rotation: '4D camera rotation',
    rotationPlane: '4D rotation plane',
    rotationAngle: '4D rotation angle',
    close: 'Close',
    opticsHeading: 'The fourth dimension in a mirror',
    opticsExplanation: 'Primary rays travel through the three-dimensional space spanned by the eye and its two-dimensional image plane. When a ray reflects, refracts or scatters at a hypersphere, it can reach an emitter outside this space.',
    opticalExperiment: 'In the Mirror scene, restore the home view and turn on the orange emitter. Set the bounce limit to 0, then raise it to 1. A single reflection reaches the emitter and its orange image appears in the mirror.',
    browserControls: 'Browser controls',
    orbitZoom: 'Orbit and zoom',
    orbitZoomHow: 'Drag to orbit. Scroll or pinch to zoom.',
    homeHow: 'Select the crosshair in the viewport.',
    keyboard: 'With the viewport focused',
    keyboardW: '← → to move along W',
    keyboardLight: 'Space to toggle the emitter',
    xrControls: 'VR controllers',
    sticks: 'Thumbstick',
    stickHow: 'Left/right moves along W. Up/down rotates in 4D.',
    trigger: 'Trigger',
    triggerHow: 'Toggle the emitter',
    grips: 'Left / right grip',
    gripsHow: 'Cycle the rotation plane / scene',
    lightOffAction: 'Turn emitter off',
    lightOnAction: 'Turn emitter on',
    vrEnter: 'Enter VR',
    vrChecking: 'Checking VR',
    vrStarting: 'Starting VR',
    vrExit: 'Exit VR',
    vrInsecure: 'Open the HTTPS version of this page in your headset browser to enter VR.',
    vrNoWebGL: 'VR requires a browser with WebGL and WebXR support.',
    vrUnsupported: 'VR is unavailable in this browser. Open this page in a WebXR-compatible headset to view the scene in stereo.',
    webglUnavailable: 'WebGL could not start. Check your browser’s graphics settings.',
    vrExitFailed: 'Use the headset’s system menu to end this VR session.',
    vrPermissionDenied: 'VR permission was declined. Select “Enter VR” again and allow headset access.',
    vrStartFailed: 'VR could not start. Check your headset connection and try again.',
    graphicsInterrupted: 'Rendering was interrupted. When the scene reappears, select “Enter VR” again.',
    graphicsRestoreFailed: 'Rendering could not resume. Reload the page to try again.',
    hudLightOn: 'Orange emitter on',
    hudLightOff: 'Orange emitter off',
    hudCamera: 'Camera ΔW  {w}',
    hudRotation: '{plane} angle  {angle}°',
    hudStick: 'Stick   ← → move W   ↑ ↓ rotate in 4D',
    hudTrigger: 'Trigger   toggle emitter',
    hudLeftGrip: 'Left grip   rotation plane',
    hudRightGrip: 'Right grip   next scene',
    sweepWStart: 'Sweep W',
    sweepWStop: 'Pause',
    sweepAngleStart: 'Rotate',
    sweepAngleStop: 'Pause',
    resetZero: 'Zero',
    resetAngle: '0°',
    anglePreset45: '45°',
    anglePreset90: '90°',
    sliceSectionHeading: 'Cross-section & Mathematical Notes',
    sliceSectionIntro: 'Orthogonal projection of the scene hyperspheres onto the (d_f, d_w) plane relative to the camera 3-flat H; inner solid circles show the exact plane section (walls and floor excluded).',
    sliceCanvasLabel: 'Orthogonal projection of scene hyperspheres and the camera hyperplane H onto the (d_f, d_w) plane.',
    sliceLegendChord: 'Slice chord on H: r = √(R² − d_w²)',
    sliceLegendEmitter: 'Orange emitter (dashed when outside H)',
    sliceLegendMiss: '|d_w| ≥ R (outside primary rays)',
    sliceSummary: '{sliced} sliced · {outside} outside H (excl. walls/floor) · emitter d_w = {dw}, R = {radius} ({status})',
    sliceSummaryNoEmitter: '{sliced} sliced · {outside} outside H (excl. walls/floor)',
    sliceEmitterIn: 'sliced, r = {r}',
    sliceEmitterOut: 'outside H',
    schemeCaption: 'Geometry of 4D ray–hypersphere intersection, the hyperplane cross-section H ∩ S³, and the WebGL/WebXR viewer’s SO(4) embedding and projection pipeline.',
    schemeAlt: 'Three-panel diagram illustrating 4D ray–hypersphere intersection, hyperplane slicing H intersect S3 into a 2-sphere S2, and the WebGL/WebXR viewer embedding and projection pipeline.',
    mathHeading: 'Mathematical Formulation',
    mathRayTitle: '1. Ray–Hypersphere Intersection',
    mathRayNote: 'The ray r(t) = o + t d (‖d‖ = 1) and the hypersphere center c span a 2D affine plane, so intersection in ℝ⁴ matches the 3D quadratic. The WebGL shader forms the perpendicular offset p for better floating-point stability and takes the least t > ε.',
    mathSliceTitle: '2. Hyperplane Slice & Camera Embedding',
    mathSliceNote: 'An orthogonal matrix B ∈ SO(4) composes the baseline ZW tilt π/10 with the active plane rotation (XW, YW, or ZW), embedding the 3D camera frame isometrically into ℝ⁴. ΔW shifts the eye along world W. A hypersphere S³(c, R) intersects H in a 2-sphere S² of radius r > 0 iff |d_w| < R (tangency at |d_w| = R).',
    mathPlaneTitle: '3. General 4D Hyperplane Intersection',
    mathPlaneNote: 'For a hyperplane Π with unit normal n_Π through p₀, a ray hits Π when n_Π·d ≠ 0 and t > ε (reference formula). The web viewer approximates flat enclosing walls with large hyperspheres (R = 40; C++ uses R = 10⁵), while local shading acts across the tangent hyperplane TₓS³.',
    mathOpticsTitle: '4. Reflection, Refraction & S³ Scattering',
    mathOpticsNote: 'Glass uses η = 1/1.5 when entering and η = 1.5 when exiting, giving critical angle θ_c = arcsin(1/1.5) ≈ 41.8° on exit. Here n_ℓ is the normal oriented against d (d·n_ℓ < 0). Reflectance follows Schlick’s approximation with R₀ = 0.04, evaluated with the incident cosine when entering and the transmitted cosine when exiting. Diffuse rays sample S³ uniformly and are negated if needed to lie on the incident side (d_new·n_ℓ ≥ 0).',
    footerAttribution: 'smallpt4D by Shizuo Kaji, based on Kevin Beason’s smallpt. The intersection, reflection, refraction, and diffuse scattering laws match across C++, OpenCL, and WebGL/WebXR.'
  }
};

const preferenceKey = 'smallpt4d.language';

export function initialLanguage() {
  try {
    const saved = localStorage.getItem(preferenceKey);
    if (saved === 'ja' || saved === 'en') return saved;
  } catch { /* Storage can be unavailable in a private browsing session. */ }
  for (const tag of navigator.languages || [navigator.language]) {
    const language = tag.toLowerCase().split('-')[0];
    if (language === 'ja' || language === 'en') return language;
  }
  return 'ja';
}

export function saveLanguage(language) {
  try {
    localStorage.setItem(preferenceKey, language);
  } catch { /* The chosen language still applies to this session. */ }
}

export function translate(language, key, values = {}) {
  const message = messages[language][key];
  return message.replace(/\{(\w+)\}/g, (_, name) => values[name]);
}

export function localizePage(language) {
  document.documentElement.lang = language;
  for (const node of document.querySelectorAll('[data-i18n]')) {
    node.textContent = translate(language, node.dataset.i18n);
  }
  for (const node of document.querySelectorAll('[data-i18n-label]')) {
    node.setAttribute('aria-label', translate(language, node.dataset.i18nLabel));
  }
  for (const node of document.querySelectorAll('[data-i18n-tooltip]')) {
    const label = translate(language, node.dataset.i18nTooltip);
    node.setAttribute('aria-label', label);
    node.title = label;
  }
  for (const node of document.querySelectorAll('[data-i18n-alt]')) {
    node.setAttribute('alt', translate(language, node.dataset.i18nAlt));
  }
  document.querySelector('meta[name="description"]').content = translate(language, 'description');
}
