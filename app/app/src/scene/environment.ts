/**
 * Storm environment: sky dome, cloud deck (wall cloud lowering around the
 * funnel top), distant cloud banks and the ground plane. All procedural;
 * noise comes from the bundled perlin tile plus canvas-baked textures.
 */
import * as THREE from "three";
import { loadBakuSprite, makeGroundTexture, makeSoftSprite } from "./textures";

export interface EnvironmentHandle {
  group: THREE.Group;
  clouds: THREE.Group;
  /** flash strength 0..1 from the lightning module, brightens sky/clouds */
  update(elapsed: number, flash: number): void;
  /** hide the procedural sky dome once the Baku panorama is active */
  setPanoramaActive(active: boolean): void;
  dispose(): void;
}

const SKY_VERT = /* glsl */ `
varying vec3 vDir;
void main() {
  vDir = normalize(position);
  vec4 mv = modelViewMatrix * vec4(position, 1.0);
  gl_Position = projectionMatrix * mv;
}
`;

const SKY_FRAG = /* glsl */ `
uniform vec3 uZenith;
uniform vec3 uHorizon;
uniform vec3 uFlashColor;
uniform float uFlash;
varying vec3 vDir;
void main() {
  float h = clamp(vDir.y * 0.5 + 0.5, 0.0, 1.0);
  vec3 col = mix(uHorizon, uZenith, smoothstep(0.42, 0.85, h));
  col = mix(col, uFlashColor, uFlash * smoothstep(0.35, 0.75, h));
  gl_FragColor = vec4(col, 1.0);
}
`;

const CLOUD_FRAG = /* glsl */ `
uniform sampler2D uPerlin; uniform float uTime; uniform vec3 uColor; uniform float uOpacity;
uniform vec2 uRepeat; uniform float uFlash; varying vec2 vUv;
float fbm(vec2 p){ float s=0.0,a=0.5; for(int i=0;i<4;i++){ s+=a*texture2D(uPerlin,p).r; p=p*2.0+0.17; a*=0.5; } return s/0.9375; }
void main(){
  float wall=step(uRepeat.y,2.0);
  vec2 c=vUv-0.5; float r=length(c)*2.0;
  // rotating mesocyclone: the twist tightens toward the centre
  float a=atan(c.y,c.x)/6.28318+0.09/(r*4.0+0.35)-uTime*0.006;
  vec2 p=mix(vec2(a*3.0,r*9.0-uTime*0.008), vec2(vUv.x*3.0+vUv.y*0.5-uTime*0.05,vUv.y*0.7), wall);
  float n=fbm(p+fbm(p*2.0)*0.35);
  float edge=mix(1.0-smoothstep(0.5,1.0,r), smoothstep(0.0,0.45,vUv.y)*(1.0-smoothstep(0.5,1.0,vUv.y)), wall);
  float lit=smoothstep(0.42,0.62,n);
  vec3 col=mix(uColor*0.18,uColor*1.35,lit)
    + vec3(0.9,0.38,0.12)*lit*smoothstep(0.08,0.6,r)*(1.0-wall)*0.12
    + vec3(0.55,0.65,1.0)*uFlash*lit*lit*1.6;
  gl_FragColor=vec4(col,smoothstep(0.30,0.52,n)*uOpacity*edge);
}
`;

function cloudMaterial(
  perlin: THREE.Texture,
  color: string,
  opacity: number,
  repeat: THREE.Vector2,
): THREE.ShaderMaterial {
  return new THREE.ShaderMaterial({
    uniforms: {
      uPerlin: { value: perlin },
      uTime: { value: 0 },
      uColor: { value: new THREE.Color(color) },
      uOpacity: { value: opacity },
      uRepeat: { value: repeat },
      uScroll: { value: new THREE.Vector2(0.012, 0.004) },
      uFlash: { value: 0 },
    },
    vertexShader: /* glsl */ `
      varying vec2 vUv;
      void main() {
        vUv = uv;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
      }
    `,
    fragmentShader: CLOUD_FRAG,
    transparent: true,
    depthWrite: false,
    side: THREE.DoubleSide,
  });
}

export function createEnvironment(perlin: THREE.Texture): EnvironmentHandle {
  const group = new THREE.Group();
  const disposables: { dispose(): void }[] = [];
  const clouds = new THREE.Group();
  group.add(clouds);

  // --- sky dome ---
  const skyMat = new THREE.ShaderMaterial({
    uniforms: {
      uZenith: { value: new THREE.Color("#232a33") },
      uHorizon: { value: new THREE.Color("#707572") },
      uFlashColor: { value: new THREE.Color("#cdd6e4") },
      uFlash: { value: 0 },
    },
    vertexShader: SKY_VERT,
    fragmentShader: SKY_FRAG,
    side: THREE.BackSide,
    depthWrite: false,
  });
  const sky = new THREE.Mesh(new THREE.SphereGeometry(240, 32, 20), skyMat);
  sky.renderOrder = -100;
  group.add(sky);
  disposables.push(sky.geometry, skyMat);

  // --- overhead cloud deck (dark ceiling the funnel hangs from) ---
  const deckMat = cloudMaterial(perlin, "#3d434c", 0.96, new THREE.Vector2(9, 9));
  const deck = new THREE.Mesh(new THREE.CircleGeometry(170, 48), deckMat);
  deck.rotation.x = -Math.PI / 2;
  deck.position.y = 11.5;
  deck.renderOrder = -50;
  clouds.add(deck);
  disposables.push(deck.geometry, deckMat);

  // --- wall cloud: fat cylinder around the funnel top ---
  const wallMat = cloudMaterial(perlin, "#4a515a", 0.9, new THREE.Vector2(6, 1.2));
  const wall = new THREE.Mesh(new THREE.CylinderGeometry(7.5, 6.2, 3.4, 48, 1, true), wallMat);
  wall.position.y = 9.2;
  wall.renderOrder = -40;
  clouds.add(wall);
  disposables.push(wall.geometry, wallMat);

  // --- distant cloud banks (billboards around the horizon) ---
  // Baku-baked volumetric puff; procedural canvas sprite as fallback
  const bankTex = loadBakuSprite("./baku/cloud_puff.png", makeSoftSprite(256, 0.05, 1.9));
  disposables.push(bankTex);
  const bankMat = new THREE.SpriteMaterial({
    map: bankTex,
    color: new THREE.Color("#565d66"),
    transparent: true,
    opacity: 0.75,
    depthWrite: false,
  });
  disposables.push(bankMat);
  for (let i = 0; i < 14; i += 1) {
    const sprite = new THREE.Sprite(bankMat);
    const angle = (i / 14) * Math.PI * 2 + 0.3;
    const radius = 90 + (i % 3) * 26;
    sprite.position.set(Math.cos(angle) * radius, 7.5 + (i % 4) * 2.6, Math.sin(angle) * radius);
    sprite.scale.set(70 + (i % 5) * 22, 14 + (i % 3) * 6, 1);
    sprite.renderOrder = -30;
    clouds.add(sprite);
  }

  // --- ground ---
  const groundTex = makeGroundTexture();
  disposables.push(groundTex);
  const groundMat = new THREE.MeshStandardMaterial({
    map: groundTex,
    color: new THREE.Color("#9ca39a"),
    roughness: 1,
    metalness: 0,
  });
  const ground = new THREE.Mesh(new THREE.CircleGeometry(2000, 64), groundMat);
  ground.rotation.x = -Math.PI / 2;
  group.add(ground);
  disposables.push(ground.geometry, groundMat);

  const cloudMats = [deckMat, wallMat];

  return {
    group,
    clouds,
    update(t, flash) {
      for (const mat of cloudMats) {
        mat.uniforms.uTime.value = t;
        mat.uniforms.uFlash.value = flash;
      }
      skyMat.uniforms.uFlash.value = flash;
    },
    setPanoramaActive(active) {
      // the panorama replaces the gradient dome (clouds/ground stay 3-D)
      sky.visible = !active;
    },
    dispose() {
      for (const d of disposables) d.dispose();
    },
  };
}
