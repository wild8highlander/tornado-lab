/**
 * GLSL sources of the field renderer.
 *
 * Everything is drawn analytically in the fragment shader: the colour map,
 * the iso-contours and the adaptive metric grid. That keeps the image crisp
 * at any magnification -- from the whole 2 km domain down to one grid cell.
 *
 * The colour pipeline is linear-light: the field pass writes linear radiance
 * into an HDR target, the bright pass picks the light sources out of it,
 * the bloom and the anamorphic streak spread them, and the film pass
 * tonemaps (ACES), grades and encodes back to sRGB.
 */

export const VERT = `#version 300 es
void main() {
  vec2 p = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
  gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
}
`;

export const FRAG = `#version 300 es
precision highp float;
uniform sampler2D uTex;
uniform vec2 uTexSize;
uniform vec2 uResolution;
uniform vec2 uCenter;
uniform float uMpp;
uniform float uDomain;
uniform vec2 uRange;
uniform int uColormap;
uniform float uContours;
uniform float uGrid;
uniform float uTime;
uniform float uFlow;
uniform float uFlowScale;
uniform float uSigned;
uniform float uGamma;
uniform float uCubic;
out vec4 fragColor;

vec4 fetch(vec2 ij) {
  return texelFetch(uTex, ivec2(ij), 0);
}

/**
 * Catmull-Rom weights: a continuous, slightly sharp interpolation. A
 * bilinear ramp of a stretched grid looks like a blur; this keeps the
 * vortex filaments readable at any magnification.
 */
vec4 cubicWeights(float t) {
  float t2 = t * t;
  float t3 = t2 * t;
  return vec4(
    -0.5 * t3 + t2 - 0.5 * t,
     1.5 * t3 - 2.5 * t2 + 1.0,
    -1.5 * t3 + 2.0 * t2 + 0.5 * t,
     0.5 * t3 - 0.5 * t2
  );
}

vec4 texelAt(int x, int y) {
  vec2 ij = mod(vec2(float(x), float(y)), uTexSize);
  return fetch(ij);
}

vec4 sampleField(vec2 uv) {
  vec2 t = uv * uTexSize - 0.5;
  if (uCubic > 0.5) {
    vec2 base = floor(t);
    vec2 f = t - base;
    vec4 wx = cubicWeights(f.x);
    vec4 wy = cubicWeights(f.y);
    vec4 acc = vec4(0.0);
    int bx = int(base.x);
    int by = int(base.y);
    for (int j = 0; j < 4; j++) {
      vec4 row = vec4(0.0);
      for (int i = 0; i < 4; i++) {
        row += wx[i] * texelAt(bx + i - 1, by + j - 1);
      }
      acc += wy[j] * row;
    }
    return acc;
  }
  vec2 i = floor(t);
  vec2 f = t - i;
  vec2 i0 = mod(i, uTexSize);
  vec2 i1 = mod(i + 1.0, uTexSize);
  vec4 a = fetch(i0);
  vec4 b = fetch(vec2(i1.x, i0.y));
  vec4 c = fetch(vec2(i0.x, i1.y));
  vec4 d = fetch(i1);
  return mix(mix(a, b, f.x), mix(c, d, f.x), f.y);
}

vec3 turbo(float t) {
  t = clamp(t, 0.0, 1.0);
  vec3 c0 = vec3(0.19, 0.07, 0.23);
  vec3 c1 = vec3(0.13, 0.42, 0.86);
  vec3 c2 = vec3(0.16, 0.78, 0.86);
  vec3 c3 = vec3(0.55, 0.94, 0.36);
  vec3 c4 = vec3(0.97, 0.80, 0.20);
  vec3 c5 = vec3(0.86, 0.24, 0.10);
  float s = t * 5.0;
  if (s < 1.0) return mix(c0, c1, smoothstep(0.0, 1.0, s));
  if (s < 2.0) return mix(c1, c2, smoothstep(0.0, 1.0, s - 1.0));
  if (s < 3.0) return mix(c2, c3, smoothstep(0.0, 1.0, s - 2.0));
  if (s < 4.0) return mix(c3, c4, smoothstep(0.0, 1.0, s - 3.0));
  return mix(c4, c5, smoothstep(0.0, 1.0, s - 4.0));
}

vec3 viridis(float t) {
  const vec3 c0 = vec3(0.2777273272234177, 0.005407344544966578, 0.3340998053353061);
  const vec3 c1 = vec3(0.1050930431085774, 1.404613529898575, 1.384590162594685);
  const vec3 c2 = vec3(-0.3308618287255563, 0.214847559468213, 0.09509516302823659);
  const vec3 c3 = vec3(-4.634230498983486, -5.799100973351585, -19.33244095627987);
  const vec3 c4 = vec3(6.228269936347081, 14.17993336680509, 56.69055260068105);
  const vec3 c5 = vec3(4.776384997670288, -13.74514537774601, -65.35303263337234);
  const vec3 c6 = vec3(-5.435366855806194, 4.645852612178535, 26.3124352495832);
  return c0 + t * (c1 + t * (c2 + t * (c3 + t * (c4 + t * (c5 + t * c6)))));
}

vec3 inferno(float t) {
  const vec3 c0 = vec3(0.0002189403691192265, 0.001651004631001012, -0.01948089843709184);
  const vec3 c1 = vec3(0.1065134194856116, 0.5639564367884091, 3.932712388889277);
  const vec3 c2 = vec3(11.60249308247187, -3.972853965665698, -15.9423941062914);
  const vec3 c3 = vec3(-41.70399613139459, 17.43639888205313, 44.35414519872813);
  const vec3 c4 = vec3(77.162935699427, -33.40235894210092, -81.80730925738993);
  const vec3 c5 = vec3(-71.31942824499214, 32.62606426397723, 73.20951985803202);
  const vec3 c6 = vec3(25.13112622477341, -12.24266895238567, -23.07032500287172);
  return c0 + t * (c1 + t * (c2 + t * (c3 + t * (c4 + t * (c5 + t * c6)))));
}

vec3 diverging(float t) {
  float a = clamp(t * 2.0, 0.0, 1.0);
  float b = clamp(t * 2.0 - 1.0, 0.0, 1.0);
  vec3 cold = mix(vec3(0.04, 0.13, 0.40), vec3(0.18, 0.55, 0.88), a);
  vec3 warm = mix(vec3(0.90, 0.20, 0.16), vec3(0.99, 0.74, 0.18), b);
  return mix(cold, warm, step(0.5, t));
}

/**
 * Storm map for signed fields: near-black at zero, hot amber for positive
 * vorticity and cold blue for negative, with a white-hot core. Built for a
 * dark console, so the structures glow out of the background instead of
 * filling it.
 */
vec3 storm(float t) {
  float s = t - 0.5;
  float d = clamp(abs(s) * 2.0, 0.0, 1.0);
  vec3 base = vec3(0.030, 0.042, 0.062);
  vec3 warm = mix(vec3(0.82, 0.20, 0.04), vec3(1.0, 0.60, 0.16), d);
  vec3 cold = mix(vec3(0.04, 0.28, 0.82), vec3(0.30, 0.70, 1.0), d);
  vec3 hue = s > 0.0 ? warm : cold;
  vec3 hot = s > 0.0 ? vec3(1.0, 0.92, 0.70) : vec3(0.72, 0.92, 1.0);
  vec3 c = mix(base, hue, smoothstep(0.0, 0.30, d));
  return mix(c, hot, smoothstep(0.72, 1.0, d));
}

vec3 map(float t) {
  if (uColormap == 0) return turbo(t);
  if (uColormap == 1) return viridis(t);
  if (uColormap == 2) return diverging(t);
  if (uColormap == 4) return storm(t);
  return inferno(t);
}

float gridLine(float coord, float spacing, float width) {
  float g = abs(fract(coord / spacing - 0.5) - 0.5) * spacing;
  float w = max(fwidth(coord) * width, 1e-6);
  return 1.0 - smoothstep(0.0, w, g);
}

void main() {
  vec2 px = vec2(gl_FragCoord.x, uResolution.y - gl_FragCoord.y);
  vec2 dom = uCenter + (px - uResolution * 0.5) * uMpp;
  // the field is centred on the origin: x, y in [-L/2, L/2]
  vec2 uv = dom / uDomain + 0.5;
  vec4 fld = sampleField(uv);

  float raw = fld.x;
  float value;
  if (uSigned > 0.5) {
    float m = max(max(abs(uRange.x), abs(uRange.y)), 1e-12);
    // a gamma lift: the weak structures of the vortex stay readable
    float g = clamp(abs(raw) / m, 0.0, 1.0);
    value = sign(raw) * pow(g, uGamma) * 0.5 + 0.5;
  } else {
    value = clamp((raw - uRange.x) / max(uRange.y - uRange.x, 1e-12), 0.0, 1.0);
  }

  vec3 col = map(clamp(value, 0.0, 1.0));

  if (uContours > 0.5) {
    float c = value * uContours;
    float d = min(fract(c), 1.0 - fract(c));
    float w = max(fwidth(c) * 1.2, 1e-5);
    float line = 1.0 - smoothstep(0.0, w, d);
    // where a level falls inside a pixel the contours alias: fade them out
    float fade = 1.0 - smoothstep(0.30, 0.9, fwidth(c));
    col = mix(col, col * 0.35 + vec3(0.85, 0.90, 1.00) * 0.28, line * 0.55 * fade);
  }

  if (uFlow > 0.01) {
    vec2 vel = fld.yz;
    float sp = length(vel);
    if (sp > 1e-4) {
      vec2 dir = vel / sp;
      float phase = dot(dom, dir) * 0.05 - uTime * (0.5 + sp / max(uFlowScale, 1.0) * 2.5);
      float streak = 0.5 + 0.5 * sin(phase);
      col *= 1.0 + uFlow * (streak - 0.5) * 0.6 * clamp(sp / max(uFlowScale, 1.0), 0.0, 1.5);
    }
  }

  float g1 = gridLine(dom.x, uGrid, 1.0);
  float g2 = gridLine(dom.y, uGrid, 1.0);
  float g5 = gridLine(dom.x, uGrid * 5.0, 1.2);
  float g6 = gridLine(dom.y, uGrid * 5.0, 1.2);
  col = mix(col, vec3(0.62, 0.72, 0.85), max(g1, g2) * 0.16 + max(g5, g6) * 0.34);

  // linear light: the film pass tonemaps and encodes back to sRGB
  fragColor = vec4(pow(clamp(col, 0.0, 1.0), vec3(2.2)), 1.0);
}
`;

/**
 * Bright pass with a soft knee and a 4-tap box downsample.
 * Feeds the bloom chain: the vortex cores become light sources.
 */
export const BRIGHT_FRAG = `#version 300 es
precision highp float;
uniform sampler2D uScene;
uniform vec2 uTexel;
uniform float uThreshold;
uniform float uSoft;
out vec4 fragColor;

void main() {
  vec2 uv = gl_FragCoord.xy * uTexel * 4.0;
  vec3 c = 0.25 * (
    texture(uScene, uv + vec2(-1.0, -1.0) * uTexel).rgb +
    texture(uScene, uv + vec2( 1.0, -1.0) * uTexel).rgb +
    texture(uScene, uv + vec2(-1.0,  1.0) * uTexel).rgb +
    texture(uScene, uv + vec2( 1.0,  1.0) * uTexel).rgb);
  float br = max(c.r, max(c.g, c.b));
  float knee = max(uThreshold * uSoft, 1e-5);
  float soft = clamp(br - uThreshold + knee, 0.0, 2.0 * knee);
  soft = soft * soft / (4.0 * knee);
  float contrib = max(soft, br - uThreshold) / max(br, 1e-5);
  fragColor = vec4(c * contrib, 1.0);
}
`;

/** Separable gaussian blur (5 linear-sampled taps). */
export const BLUR_FRAG = `#version 300 es
precision highp float;
uniform sampler2D uTex;
uniform vec2 uTexel;
uniform vec2 uDir;
out vec4 fragColor;

void main() {
  vec2 uv = gl_FragCoord.xy * uTexel;
  vec2 o1 = uDir * uTexel * 1.3846153846;
  vec2 o2 = uDir * uTexel * 3.2307692308;
  vec3 c = texture(uTex, uv).rgb * 0.2270270270;
  c += texture(uTex, uv + o1).rgb * 0.3162162162;
  c += texture(uTex, uv - o1).rgb * 0.3162162162;
  c += texture(uTex, uv + o2).rgb * 0.0702702703;
  c += texture(uTex, uv - o2).rgb * 0.0702702703;
  fragColor = vec4(c, 1.0);
}
`;

/**
 * The anamorphic streak: a wide horizontal smear of the light sources.
 * Two passes of this shader give the long blue flare of a cinema lens.
 */
export const STREAK_FRAG = `#version 300 es
precision highp float;
uniform sampler2D uTex;
uniform vec2 uTexel;
uniform float uStep;
out vec4 fragColor;

void main() {
  vec2 uv = gl_FragCoord.xy * uTexel;
  vec3 sum = texture(uTex, uv).rgb * 0.30;
  float w = 0.70 / 6.0;
  for (int i = 1; i <= 6; i++) {
    float fi = float(i);
    vec2 o = vec2(uStep * fi * uTexel.x, 0.0);
    sum += (texture(uTex, uv + o).rgb + texture(uTex, uv - o).rgb) * w;
  }
  fragColor = vec4(sum, 1.0);
}
`;

/**
 * The film pass: bloom and anamorphic streak, ACES tonemap, the colour
 * grade, the chromatic aberration of the lens, the grain and the letterbox.
 */
export const COMPOSITE_FRAG = `#version 300 es
precision highp float;
uniform sampler2D uScene;
uniform sampler2D uBloom;
uniform sampler2D uStreak;
uniform vec2 uResolution;
uniform float uBloomStrength;
uniform float uStreakStrength;
uniform float uExposure;
uniform float uLetterbox;
uniform float uGrain;
uniform float uChroma;
uniform float uVignette;
uniform float uTime;
out vec4 fragColor;

vec3 aces(vec3 x) {
  const float a = 2.51, b = 0.03, c = 2.43, d = 0.59, e = 0.14;
  return clamp((x * (a * x + b)) / (x * (c * x + d) + e), 0.0, 1.0);
}

float hash(vec2 p) {
  return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453);
}

void main() {
  vec2 uv = gl_FragCoord.xy / uResolution;
  vec2 c = uv - 0.5;
  float r2 = dot(c, c);

  // the lens: a little chromatic aberration towards the edges
  vec2 off = c * r2 * uChroma;
  vec3 col;
  col.r = texture(uScene, uv + off).r;
  col.g = texture(uScene, uv).g;
  col.b = texture(uScene, uv - off).b;

  // the bloom and the long anamorphic flare
  col += texture(uBloom, uv).rgb * uBloomStrength;
  col += texture(uStreak, uv).rgb * uStreakStrength * vec3(0.55, 0.78, 1.0);

  col *= uExposure;
  col = aces(col);

  // the lens falloff, in linear light
  col *= 1.0 - smoothstep(0.20, 0.88, r2) * uVignette;

  // back to the display
  col = pow(clamp(col, 0.0, 1.0), vec3(1.0 / 2.2));

  // the grade: cool shadows, warm highlights, a gentle S-curve
  float l = dot(col, vec3(0.2126, 0.7152, 0.0722));
  col = mix(col, col * vec3(0.92, 1.00, 1.09), smoothstep(0.45, 0.0, l) * 0.55);
  col = mix(col, col * vec3(1.07, 1.00, 0.91), smoothstep(0.55, 1.0, l) * 0.55);
  col = clamp((col - 0.5) * 1.06 + 0.5, 0.0, 1.0);

  float g = hash(gl_FragCoord.xy + fract(uTime) * 311.0) - 0.5;
  col += g * uGrain;

  // the frame of the cinema: black bars top and bottom, sized to the scope
  float aspect = uResolution.x / max(uResolution.y, 1.0);
  float bar = uLetterbox * max(0.06, (1.0 - aspect / 1.85) * 0.5);
  float m = smoothstep(bar, bar + 0.0035, uv.y) *
            (1.0 - smoothstep(1.0 - bar - 0.0035, 1.0 - bar, uv.y));
  col *= m;

  fragColor = vec4(col, 1.0);
}
`;

