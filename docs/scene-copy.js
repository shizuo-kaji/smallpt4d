import { SCENE_TITLES } from './optics.js';

// Short button labels keep the selector crisp on both desktop and phones.
const copy = {
    orbit: {
    ja: {
      label: '4D 軌道',
      title: '4次元の死角鏡',
      heading: '3次元から消えた球が、鏡に映り続ける',
      detail: '橙色と水色の球が W 軸を往復し、正面から消えます。左右の鏡の中心が H から W 方向にずれているため、隠れた軌道も映り続けます。',
      actionOff: '反射を切って比べる',
      actionOn: '反射を戻す（5回）'
    },
    en: {
      label: '4D Orbit',
      title: SCENE_TITLES.orbit,
      heading: 'Orbs vanish in 3D, stay visible in mirrors',
      detail: 'Amber and cyan orbs swing along W out of direct view. The left (+W) and right (−W) mirrors are offset in W so reflections steer rays onto the hidden orbit.',
      actionOff: 'Compare with 0 bounces',
      actionOn: 'Restore mirrors (5)'
    }
  },
  clifford: {
    ja: {
      label: '4D リング',
      title: 'クリフォード回転リング',
      heading: '4次元トーラス上で等斜回転する8個の球',
      detail: '8個の球がクリフォードトーラス（x²+y² = z²+w²）上で等斜回転しています。反射・屈折を切ると、今の3次元断面にある球だけが残ります。',
      actionOff: '断面だけにする (0回)',
      actionOn: '反射・屈折を戻す'
    },
    en: {
      label: '4D Ring',
      title: SCENE_TITLES.clifford,
      heading: 'Eight beads on a Clifford torus',
      detail: 'Eight beads undergo an isoclinic rotation on the equal-radius Clifford torus (x²+y² = z²+w²) around a glass core and rear W-mirror. Turn off bounces to isolate our 3D slice.',
      actionOff: 'Show slice only (0)',
      actionOn: 'Restore reflections'
    }
  },
  mirror: {
    ja: {
      label: '鏡面',
      title: '鏡面の超球',
      heading: '鏡だけに映る光源',
      detail: '基準視点の橙色の光源は3次元断面の外にあり、直接は見えません。反射を 1 回だけ許すと鏡の中に像が現れます。',
      actionOff: '反射 0 回にする',
      actionOn: '反射 1 回で覗く'
    },
    en: {
      label: 'Mirror',
      title: SCENE_TITLES.mirror,
      heading: 'A lamp visible only in the mirror',
      detail: 'At home view, the orange lamp lies outside our 3D slice. Allow just 1 bounce and its reflection appears inside the mirror.',
      actionOff: 'Set bounces to 0',
      actionOn: 'Allow 1 reflection'
    }
  },
  glass: {
    ja: {
      label: 'ガラス',
      title: 'ガラスの超球レンズ',
      heading: 'ガラスで曲がって届く光',
      detail: '中心の光線がガラスへの入射と出射で2回屈折し、一次光線から見えない W 方向の光源に届きます。',
      actionOff: '追跡回数を 1 にする',
      actionOn: '追跡回数を 2 にする'
    },
    en: {
      label: 'Glass',
      title: SCENE_TITLES.glass,
      heading: 'Through two glass interfaces',
      detail: 'The central ray refracts on entry and exit, bending out of our 3D space to reach a hidden lamp.',
      actionOff: 'Set bounces to 1',
      actionOn: 'Allow 2 bounces'
    }
  },
  relay: {
    ja: {
      label: '二段鏡',
      title: '二枚鏡の潜望鏡',
      heading: '二度反射して届く光',
      detail: '1枚目の鏡で一次光線の空間から W 方向へ折れ、2枚目の鏡でさらに折れて光源へ向かう4次元潜望鏡です。',
      actionOff: '追跡回数を 1 にする',
      actionOn: '追跡回数を 2 にする'
    },
    en: {
      label: 'Relay',
      title: SCENE_TITLES.relay,
      heading: 'A 4D periscope',
      detail: 'The first mirror steers the ray into W, and the second redirects it onto the hidden emitter.',
      actionOff: 'Set bounces to 1',
      actionOn: 'Allow 2 bounces'
    }
  },
  room: {
    ja: {
      label: '光の部屋',
      title: '4次元の部屋',
      heading: 'W 方向にも鏡の壁がある部屋',
      detail: '上下・左右・奥に加えて W の両側にも鏡の壁があります。カメラを W 方向に動かすと、壁の映り込みが変化します。',
      actionOff: 'W 往復を止める',
      actionOn: 'W 方向へ往復する'
    },
    en: {
      label: 'Room',
      title: SCENE_TITLES.room,
      heading: 'Walls on both sides of W',
      detail: 'Mirrored walls enclose both W directions as well as the 3D sides. Sweep along W to compare reflections across the room.',
      actionOff: 'Stop W sweep',
      actionOn: 'Sweep along W'
    }
  },
  cell24: {
    ja: {
      label: '正24胞体',
      title: '正24胞体の星座',
      heading: '24個の頂点を光でたどる',
      detail: '4次元正多胞体・正24胞体の各頂点に超球を配置。ZW を 45° 回すと、鏡に映っていた橙色の頂点を直接見られます。',
      actionOff: 'ZW 0° に戻す',
      actionOn: 'ZW 45° で直接見る'
    },
    en: {
      label: '24-cell',
      title: SCENE_TITLES.cell24,
      heading: 'Follow the vertices of the 24-cell',
      detail: 'Each vertex holds a hypersphere. Rotate ZW by 45° to bring the orange emitter directly into your 3D slice.',
      actionOff: 'Return to ZW 0°',
      actionOn: 'Rotate ZW to 45°'
    }
  },
  tir: {
    ja: {
      label: '全反射',
      title: 'ガラスの臨界角',
      heading: 'ガラスの内側で折り返す光',
      detail: '基準視点では入射角 約45° で全反射。W を −0.30 にずらすと臨界角（約42°）を下回り、中央の橙色の像が弱くなります。',
      actionOff: 'W = 0（全反射）へ',
      actionOn: 'W = −0.30（透過）へ'
    },
    en: {
      label: 'Critical',
      title: SCENE_TITLES.tir,
      heading: 'Total internal reflection',
      detail: 'At home view the ray hits the glass exit at ~45° and reflects completely. Shift ΔW to −0.30 to drop below the ~42° critical angle.',
      actionOff: 'Back to ΔW = 0',
      actionOn: 'Shift ΔW to −0.30'
    }
  }
};

export function sceneCopy(language, scene) {
  return copy[scene][language];
}
