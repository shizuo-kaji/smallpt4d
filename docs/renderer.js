import { createLegend } from './xr-legend.js';
import { SCENES, embeddingMatrix, getSceneObjects, isAnimatedScene } from './optics.js';
export { SCENE_TITLES } from './optics.js';

const MAX_DYNAMIC = 10;

const vertexSource = `
attribute vec2 aPosition;
varying vec2 vNdc;
void main() {
  vNdc = aPosition;
  gl_Position = vec4(aPosition, 0., 1.);
}`;

function sceneSource(objects) {
  const literal = n => n.toFixed(9);
  const vector = v => `vec${v.length}(${v.map(literal).join(',')})`;
  let dynIdx = 0;
  return objects.map(s => {
    const material = {diffuse: 0, mirror: 1, glass: 2}[s.material];
    const center = s.dynamic ? `uDynamic[${dynIdx++}]` : vector(s.center);
    const emission = (s.witness ? 'float(uLightOn)*' : '') + vector(s.emission);
    return `testBall(h, ro, rd, ${center}, ${literal(s.radius)}, ${material}, ${vector(s.color)}, ${emission});`;
  }).join('\n');
}

function fragmentSource(objects) { return `
precision highp float;
varying vec2 vNdc;
uniform mat4 uCamera, uBasis;
uniform vec4 uLens;
uniform vec4 uDynamic[${MAX_DYNAMIC}];
uniform vec2 uPixelNdc, uJitter;
uniform float uTravel, uEyeW, uSample, uPixel;
uniform int uBounces, uMode;
uniform bool uLightOn, uImmersive;
uniform sampler2D uLegend, uHistory;
const float FAR = 10000.;
const float EPS = .00015;
const float TAU = 6.28318530718;

struct Hit { float t; vec4 center; float radius; vec3 albedo; vec3 emission; int material; };
struct Path { vec4 ro; vec4 rd; vec3 weight; int depth; };

void testBall(inout Hit h, vec4 ro, vec4 rd, vec4 center, float radius,
              int material, vec3 albedo, vec3 emission) {
  vec4 delta = center - ro;
  float b = dot(delta, rd);
  vec4 perp = delta - b*rd;
  float disc = radius*radius - dot(perp,perp);
  if (disc <= 0.) return;
  float root = sqrt(disc);
  float t = b - root;
  if (t <= EPS) {
    if (material != 2) return;
    t = b + root;
  }
  if (t > EPS && t < h.t) h = Hit(t,center,radius,albedo,emission,material);
}

Hit nearest(vec4 ro, vec4 rd) {
  Hit h = Hit(FAR, vec4(0.), 0., vec3(0.), vec3(0.), 0);
  ${sceneSource(objects)}
  return h;
}

vec4 toBaselineLocal(vec4 v) {
  const float c = .9510565163, s = .3090169944;
  return vec4(v.xy, c*v.z + s*v.w, -s*v.z + c*v.w);
}

float gridLine(vec2 coord, float spacing, float halfWidth) {
  vec2 g = abs(fract(coord / spacing - .5) - .5) * spacing;
  float d = min(g.x, g.y);
  return 1. - smoothstep(halfWidth, halfWidth + .035, d);
}

vec3 shadeEmitter(vec3 em, vec4 n, vec4 rd, float radius) {
  if (radius > 10. || max(em.r, max(em.g, em.b)) <= 0.) return em;
  float mu = clamp(abs(dot(n, rd)), .0001, 1.);
  vec4 ln = toBaselineLocal(n);
  float maxC = max(.001, max(em.r, max(em.g, em.b)));
  vec3 deepHue = em * (em / maxC);
  float core = pow(mu, .62);
  vec3 col = mix(deepHue * .34, em, core);
  float lat = .5 + .5 * cos(ln.y * 18.849556);
  float wBand = .5 + .5 * cos(ln.w * 12.566371);
  float bandMask = mix(.80 + .12 * lat + .10 * wBand, 1., smoothstep(.90, .995, mu));
  return col * bandMask;
}

// Crisp architectural grid on giant wall/floor spheres (radius > 10).
// Also adds a subtle cool (-W) to warm (+W) shift so off-slice reflections
// reveal 4D depth instinctively.
float wallGridFactor(vec4 hitPos, vec4 n, out vec3 wTint) {
  vec4 lp = toBaselineLocal(hitPos);
  vec4 ln = toBaselineLocal(n);
  vec3 a = abs(ln.xyz);
  vec2 uv = lp.xz;
  if (a.x > a.y && a.x > a.z) uv = lp.zy;
  else if (a.z > a.y) uv = lp.xy;
  if (abs(ln.w) > max(a.x, max(a.y, a.z))) uv = lp.xy;
  float dist2 = dot(uv, uv);
  float fade = exp(-dist2 * .018);
  float major = gridLine(uv, 1.0, .016);
  float minor = gridLine(uv, .5, .008) * .35;
  wTint = mix(vec3(.78, .92, 1.08), vec3(1.12, .90, .76), smoothstep(-2.0, 2.0, lp.w));
  return mix(1., .84 + .26 * max(major, minor), fade);
}

// Studio clay + rim shading for non-emissive spheres when uBounces == 0,
// so "slice-only" views show solid 3D spheres instead of flat black discs.
// Independent of uLightOn so transport.html on/off checks stay exact.
vec3 slicePreviewShade(vec4 hitPos, vec4 n, vec4 nl, vec4 rd, vec3 albedo, int material, float radius) {
  float mu = clamp(-dot(nl, rd), 0., 1.);
  float mr = 1. - mu;
  float rim = mr * mr * mr;
  if (radius > 10.) {
    vec3 wTint;
    float g = wallGridFactor(hitPos, n, wTint);
    return albedo * wTint * g * (.08 + .08 * mu);
  }
  vec4 keyDir = normalize(vec4(-.45, .72, .52, .10));
  vec4 ln = toBaselineLocal(n);
  float diff = clamp(dot(nl, keyDir), 0., 1.);
  float bands = .86 + .14 * (.5 + .5 * cos(ln.y * 12.566371));
  float wRing = smoothstep(.88, .98, abs(cos(ln.w * 6.283185))) * .09;
  vec3 tint = material == 2 ? mix(vec3(.24, .56, .62), albedo, .35) : max(albedo, vec3(.18));
  return tint * bands * (.05 + .22 * diff + .18 * rim) + vec3(.35, .42, .58) * (rim * .22 + wRing * (material == 2 ? .6 : .35));
}

float hash(vec2 p) {
  vec3 v = fract(vec3(p.xyx) * vec3(.1031,.11369,.13787));
  v += dot(v, v.yzx + 19.19);
  return fract((v.x+v.y)*v.z);
}
float random(inout vec2 rng) {
  rng += vec2(13.147, 7.193);
  return hash(rng);
}

// Analytic radiance field on the direction three-sphere. Large angular
// windows form studio softboxes, visible whenever a ray escapes toward one.
vec3 environment(vec4 worldDir) {
  const float c = .9510565163, s = .3090169944;
  vec4 d = vec4(worldDir.xy, c*worldDir.z+s*worldDir.w, -s*worldDir.z+c*worldDir.w);
  float canopy = smoothstep(-.69,.28,d.z+.91*abs(d.w));
  vec3 radiance = vec3(.0028,.0037,.0082)
    + vec3(.0014,.002,.0032) * smoothstep(-.45,.56,d.y);
  radiance += canopy * (vec3(.044,.061,.118) + vec3(.08,.11,.15)*(.5+.5*d.y));
  float softbox = smoothstep(.15,.48,-d.x+.60*d.y+.21*d.w)
    * smoothstep(-.20,.20,d.z+.82*d.w+.30*d.y)
    * (1.-smoothstep(.75,.95,d.y));
  radiance += vec3(1.80,2.13,2.78) * softbox;
  float strip = 1.-smoothstep(.035,.21,abs(d.y+.22*d.x-.40));
  radiance += canopy*strip*vec3(.81,.91,1.30);
  float violet = smoothstep(.16,.67,d.x-.32*d.y) * smoothstep(-.15,.55,d.w+.64*d.z);
  radiance += violet * vec3(.67,.28,.89);
  float teal = smoothstep(.31,.78,-d.y-.24*d.x) * smoothstep(-.28,.44,d.z-.74*d.w);
  radiance += teal * vec3(.07,.56,.69);
  float zenith = smoothstep(.10,.82,d.y);
  radiance += zenith * vec3(.14,.18,.28);
  float q = (d.y+.06)*4.5;
  float horizonRim = exp(-q*q) * (.28 + .72 * smoothstep(-.98,-.25,d.z));
  radiance += horizonRim * vec3(.032,.042,.072);
  // Subtle warm (+W) and cool (-W) specular studio arcs for crisp metallic depth.
  float wPosArc = exp(-abs(d.w - .58) * 5.2) * smoothstep(-.2, .65, d.y + .35 * d.x);
  float wNegArc = exp(-abs(d.w + .58) * 5.2) * smoothstep(-.2, .65, d.y - .35 * d.x);
  radiance += wPosArc * vec3(.48, .28, .12) + wNegArc * vec3(.10, .36, .48);
  if (d.z < -.62) {
    vec2 p = (d.xy+.35*d.w)/(-d.z)*43.;
    vec2 cell = floor(p);
    vec2 delta = fract(p)-.5-(vec2(hash(cell+3.),hash(cell+6.))-.5)*.7;
    float star = (1.-smoothstep(.012,.050,length(delta))) * smoothstep(.63,1.,hash(cell));
    radiance += star * vec3(.15,.18,.26);
  }
  return radiance;
}

// Uniform on S³ via two independent angles and a uniform squared radius.
// Folding across the tangent hyperplane reproduces smallpt4D's diffuse law.
vec4 hemisphere(vec4 normal, inout vec2 rng) {
  float u = random(rng), a = TAU*random(rng), b = TAU*random(rng);
  vec4 v = vec4(sqrt(1.-u)*vec2(cos(a),sin(a)), sqrt(u)*vec2(cos(b),sin(b)));
  return dot(v,normal) < 0. ? -v : v;
}

vec3 radiance(vec4 ro, vec4 rd, inout vec2 rng, out float primaryDistance) {
  Path p = Path(ro,rd,vec3(1.),0);
  Path saved0 = p, saved1 = p;
  int pending = 0;
  vec3 sum = vec3(0.);
  primaryDistance = FAR;
  // Split dielectrics at the first two path vertices, as in the native
  // renderers. At most two branches await evaluation and four leaves exist.
  for (int branch=0; branch<4; ++branch) {
    if (branch>0) {
      if (pending==0) break;
      p = saved0;
      if (pending==2) p = saved1;
      pending--;
    }
    for (int step=0; step<7; ++step) {
      Hit h = nearest(p.ro,p.rd);
      if (p.depth==0) primaryDistance = h.t;
      if (h.t==FAR) { sum += p.weight*environment(p.rd); break; }
      vec4 hitPos = p.ro + h.t*p.rd;
      vec4 n = normalize(hitPos-h.center);
      bool entering = dot(n,p.rd)<0.;
      vec4 nl = entering ? n : -n;
      bool hasEmission = max(h.emission.r, max(h.emission.g, h.emission.b)) > 0.;
      vec3 emitted = h.emission;
      if (hasEmission) {
        if (h.radius > 10.) {
          vec3 wTint;
          emitted *= wallGridFactor(hitPos, n, wTint);
        } else {
          emitted = shadeEmitter(h.emission, n, p.rd, h.radius);
        }
      }
      sum += p.weight * emitted;
      bool hasAlbedo = max(h.albedo.r, max(h.albedo.g, h.albedo.b)) > 0.;
      if (p.depth==0 && uBounces==0 && !hasEmission && hasAlbedo) {
        sum += slicePreviewShade(hitPos, n, nl, p.rd, h.albedo, h.material, h.radius);
        break;
      }
      if (p.depth>=uBounces || !hasAlbedo) break;
      p.ro = hitPos;
      vec3 surfaceAlbedo = h.albedo;
      if (h.radius > 10.) {
        vec3 wTint;
        float g = wallGridFactor(hitPos, n, wTint);
        surfaceAlbedo *= g;
        if (h.material == 1) {
          surfaceAlbedo *= mix(vec3(1.), wTint, .45);
          float lineGlow = clamp((g - .92) * 3.5, 0., 1.);
          sum += p.weight * wTint * (lineGlow * .028);
        }
      } else if (h.material == 1) {
        float mu = clamp(-dot(nl, p.rd), 0., 1.);
        float mr = 1. - mu;
        float mr2 = mr * mr;
        float rim = mr2 * mr2;
        // uLightOn-independent grazing sheen gives every mirror sphere a crisp 3D rim.
        sum += p.weight * h.albedo * (rim * .09);
      } else if (h.material == 0) {
        vec4 ln = toBaselineLocal(n);
        surfaceAlbedo *= .84 + .16 * (.5 + .5 * cos(ln.y * 12.566371));
      }
      p.weight *= surfaceAlbedo;
      p.depth++;
      if (h.material==0) {
        p.rd = hemisphere(nl,rng);
      } else if (h.material==1) {
        p.rd = normalize(reflect(p.rd,n));
      } else {
        float eta = entering ? 1./1.5 : 1.5;
        float cosIn = clamp(-dot(p.rd,nl),0.,1.);
        float cosOut2 = 1.-eta*eta*(1.-cosIn*cosIn);
        vec4 reflected = normalize(reflect(p.rd,n));
        if (cosOut2<=0.) {
          p.rd = reflected;
        } else {
          vec4 transmitted = normalize(eta*p.rd+(eta*cosIn-sqrt(cosOut2))*nl);
          float cosF = entering ? cosIn : clamp(dot(transmitted,n),0.,1.);
          float fresnel = .04+.96*pow(1.-cosF,5.);
          if (p.depth<=2) {
            Path next = Path(p.ro,reflected,p.weight*fresnel,p.depth);
            if (pending==0) saved0=next; else saved1=next;
            pending++;
            p.weight *= 1.-fresnel;
            p.rd = transmitted;
          } else {
            // Select by the Fresnel weights, so the Monte Carlo probability
            // cancels its corresponding reflection/transmission coefficient.
            p.rd = random(rng)<fresnel ? reflected : transmitted;
          }
        }
      }
    }
  }
  return sum;
}

vec3 displayColor(vec3 light) {
  return pow(light/(1.+light), vec3(1./2.2));
}
// RGBE preserves HDR radiance on WebGL 1 render targets without extensions.
vec4 encodeHDR(vec3 light) {
  float e = ceil(log2(max(.0000001,max(light.r,max(light.g,light.b)))));
  return vec4(light*exp2(-e),(e+64.)/255.);
}
vec3 decodeHDR(vec4 rgba) { return rgba.rgb*exp2(floor(rgba.a*255.+.5)-64.); }

void legend(inout vec3 col, vec3 ro, vec3 rd, float surface) {
  const vec3 center = vec3(0.,-.80,1.50);
  const vec3 normal = vec3(0.,.38461538,.92307692);
  const vec3 up = vec3(0.,.92307692,-.38461538);
  const vec2 halfSize = vec2(.72,.21);
  float facing = dot(rd,normal);
  if (abs(facing)<.001) return;
  float t = dot(center-ro,normal)/facing;
  if (t<=.001 || t>=surface) return;
  vec3 hit = ro+t*rd-center;
  vec2 xy = vec2(hit.x,dot(hit,up));
  vec2 q = abs(xy)-halfSize+.046;
  float edge = min(max(q.x,q.y),0.)+length(max(q,0.))-.046;
  if (edge>0.) return;
  vec2 uv = .5+xy/(2.*halfSize)*vec2(-sign(facing),-1.);
  vec3 label = texture2D(uLegend,uv).rgb;
  float px = uPixel*t;
  label = mix(label,vec3(.42,.41,.55),smoothstep(-.012-px,-.006,edge));
  col = mix(col,label,1.-smoothstep(-px,0.,edge));
}

void main() {
  vec2 uv = vNdc*.5+.5;
  if (uMode==2) {
    gl_FragColor = vec4(displayColor(decodeHDR(texture2D(uHistory,uv))),1.);
    return;
  }
  vec3 eyeDir = normalize(vec3((vNdc+uJitter*uPixelNdc+uLens.zw)/uLens.xy,-1.));
  vec3 ray3 = normalize(mat3(uCamera)*eyeDir);
  vec3 eye3 = uCamera[3].xyz;
  vec4 ro = uBasis*vec4(eye3,uEyeW) + vec4(0.,0.,0.,uTravel);
  vec4 rd = normalize(uBasis*vec4(ray3,0.));
  vec2 rng = gl_FragCoord.xy + (uSample+1.)*vec2(31.17,67.37);
  float surface;
  vec3 light = radiance(ro,rd,rng,surface);
  if (uMode==1) {
    if (uSample>0.) light = mix(decodeHDR(texture2D(uHistory,uv)),light,1./(uSample+1.));
    gl_FragColor = encodeHDR(light);
  } else {
    vec3 col = displayColor(light);
    if (uImmersive) legend(col,eye3,ray3,surface);
    gl_FragColor = vec4(col,1.);
  }
}`; }

function compile(gl, type, source) {
  const shader = gl.createShader(type);
  gl.shaderSource(shader,source);
  gl.compileShader(shader);
  if (gl.getShaderParameter(shader,gl.COMPILE_STATUS)) return shader;
  const message = gl.getShaderInfoLog(shader);
  gl.deleteShader(shader);
  throw Error(message || 'Shader compilation failed');
}

function makeProgram(gl, objects) {
  const vert = compile(gl,gl.VERTEX_SHADER,vertexSource);
  const frag = compile(gl,gl.FRAGMENT_SHADER,fragmentSource(objects));
  const program = gl.createProgram();
  gl.attachShader(program,vert);
  gl.attachShader(program,frag);
  gl.linkProgram(program);
  gl.deleteShader(vert);
  gl.deleteShader(frag);
  if (!gl.getProgramParameter(program,gl.LINK_STATUS)) {
    const message=gl.getProgramInfoLog(program);
    gl.deleteProgram(program);
    throw Error(message || 'WebGL program could not be linked');
  }
  const u = {};
  for (const name of ['Camera','Basis','Lens','Dynamic','PixelNdc','Jitter','Travel','EyeW','Sample',
    'Pixel','Bounces','Mode','LightOn','Immersive','Legend','History']) {
    u[name] = gl.getUniformLocation(program,'u'+name);
  }
  gl.useProgram(program);
  gl.uniform1i(u.Legend,0);
  gl.uniform1i(u.History,1);
  return {program,u,position:gl.getAttribLocation(program,'aPosition')};
}

function halton(i, base) {
  let result=0, scale=1;
  while (i>0) {
    scale/=base;
    result+=scale*(i%base);
    i=Math.floor(i/base);
  }
  return result;
}

export function createRenderer(canvas) {
  const gl = canvas.getContext('webgl',{alpha:false,antialias:false,depth:false,stencil:false});
  if (!gl) throw Error('WebGL is unavailable');
  let programs, triangle, label, history, framebuffer, historySize, previous, count;
  const dynBuf = new Float32Array(MAX_DYNAMIC * 4);

  function restore() {
    programs = new Map();
    programs.set('orbit', makeProgram(gl, SCENES.orbit));
    triangle=gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER,triangle);
    gl.bufferData(gl.ARRAY_BUFFER,new Float32Array([-1,-1,3,-1,-1,3]),gl.STATIC_DRAW);
    label=createLegend(gl);
    framebuffer=gl.createFramebuffer();
    gl.activeTexture(gl.TEXTURE1);
    history=[gl.createTexture(),gl.createTexture()];
    for (const tex of history) {
      gl.bindTexture(gl.TEXTURE_2D,tex);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_S,gl.CLAMP_TO_EDGE);
      gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_WRAP_T,gl.CLAMP_TO_EDGE);
      gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,1,1,0,gl.RGBA,gl.UNSIGNED_BYTE,null);
    }
    historySize=[0,0];
    previous=null;
    count=0;
    // The alpha byte stores an exact radiance exponent in the history buffer.
    gl.disable(gl.DITHER);
  }

  function draw({viewport,projection,transform,state,immersive=false,frameTime,progressive=false,eyeW=0}) {
    const {x,y,width,height}=viewport;
    if (!programs.has(state.scene)) programs.set(state.scene,makeProgram(gl,SCENES[state.scene]));
    const {program,u,position}=programs.get(state.scene);
    const basis = embeddingMatrix(state);
    gl.useProgram(program);
    gl.bindBuffer(gl.ARRAY_BUFFER,triangle);
    gl.enableVertexAttribArray(position);
    gl.vertexAttribPointer(position,2,gl.FLOAT,false,0,0);
    gl.uniformMatrix4fv(u.Camera,false,transform);
    gl.uniformMatrix4fv(u.Basis,false,basis);
    gl.uniform4f(u.Lens,projection[0],projection[5],projection[8],projection[9]);
    if (u.Dynamic) {
      const objs = getSceneObjects(state.scene, state.time || 0);
      let di = 0;
      for (const obj of objs) {
        if (obj.dynamic && di < MAX_DYNAMIC) {
          dynBuf.set(obj.center, di * 4);
          di++;
        }
      }
      gl.uniform4fv(u.Dynamic, dynBuf);
    }
    gl.uniform2f(u.PixelNdc,2/width,2/height);
    gl.uniform1f(u.Pixel,2/(Math.abs(projection[5])*height));
    gl.uniform1f(u.Travel,state.w);
    gl.uniform1f(u.EyeW,eyeW);
    gl.uniform1i(u.Bounces,state.bounces);
    gl.uniform1i(u.LightOn,state.lightOn ? 1 : 0);
    gl.uniform1i(u.Immersive,immersive ? 1 : 0);
    if (immersive) label.update(state,frameTime ?? performance.now());

    if (!progressive || immersive) {
      gl.viewport(x,y,width,height);
      gl.uniform2f(u.Jitter,0,0);
      gl.uniform1f(u.Sample,0);
      gl.uniform1i(u.Mode,0);
      gl.drawArrays(gl.TRIANGLES,0,3);
      return false;
    }

    gl.activeTexture(gl.TEXTURE1);
    if (historySize[0]!==width || historySize[1]!==height) {
      for (const tex of history) {
        gl.bindTexture(gl.TEXTURE_2D,tex);
        gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA,width,height,0,gl.RGBA,gl.UNSIGNED_BYTE,null);
      }
      historySize=[width,height];
      previous=null;
    }
    const timeKey = isAnimatedScene(state.scene) ? (state.time || 0).toFixed(4) : '0';
    const key=[state.scene,timeKey,state.w,eyeW,state.lightOn,state.bounces,
      ...basis,...projection,...transform].join(',');
    if (key!==previous) { previous=key; count=0; }

    if (count<48) {
      const target=gl.getParameter(gl.FRAMEBUFFER_BINDING);
      gl.bindFramebuffer(gl.FRAMEBUFFER,framebuffer);
      gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,history[(count+1)%2],0);
      gl.bindTexture(gl.TEXTURE_2D,history[count%2]);
      gl.viewport(0,0,width,height);
      gl.uniform1i(u.Mode,1);
      gl.uniform1f(u.Sample,count);
      gl.uniform2f(u.Jitter,count ? halton(count,2)-.5 : 0,count ? halton(count,3)-.5 : 0);
      gl.drawArrays(gl.TRIANGLES,0,3);
      gl.bindFramebuffer(gl.FRAMEBUFFER,target);
      count++;
    }
    gl.bindTexture(gl.TEXTURE_2D,history[count%2]);
    gl.viewport(x,y,width,height);
    gl.uniform1i(u.Mode,2);
    gl.drawArrays(gl.TRIANGLES,0,3);
    return count<48;
  }

  function dispose() {
    label.dispose();
    for (const tex of history) gl.deleteTexture(tex);
    gl.deleteFramebuffer(framebuffer);
    gl.deleteBuffer(triangle);
    for (const {program} of programs.values()) gl.deleteProgram(program);
  }
  restore();
  return {gl,draw,restore,dispose};
}
