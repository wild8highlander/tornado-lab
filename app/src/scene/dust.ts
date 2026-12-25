/** Visual-only debris skirt: GPU particles spiralling round the funnel base. */
import * as THREE from "three";

export function createDust() {
  const N = 12000;
  const geo = new THREE.BufferGeometry();
  geo.setAttribute("position", new THREE.BufferAttribute(new Float32Array(N * 3), 3));
  geo.setAttribute("aSeed", new THREE.BufferAttribute(new Float32Array(N * 4).map(() => Math.random()), 4));
  const mat = new THREE.ShaderMaterial({
    uniforms: { uTime: { value: 0 }, uScale: { value: 600 } },
    transparent: true, depthWrite: false,
    vertexShader: `attribute vec4 aSeed; uniform float uTime; uniform float uScale; varying float vA; varying float vRock;
void main(){
  vRock=step(0.94,aSeed.w);
  float life=fract(aSeed.x+uTime*(0.06+0.1*aSeed.y));
  float r=0.25+aSeed.z*aSeed.z*3.2*(0.35+life);
  float a=aSeed.w*62.83+uTime*3.2/(0.5+r);
  float y=life*life*(0.5+2.6*aSeed.y*(1.0+vRock));
  vec4 mv=modelViewMatrix*vec4(cos(a)*r,y+0.05,sin(a)*r,1.0);
  vA=sin(life*3.14159);
  gl_PointSize=min(mix(0.2+0.5*aSeed.y,0.045,vRock)*uScale/-mv.z,96.0);
  gl_Position=projectionMatrix*mv;
}`,
    fragmentShader: `varying float vA; varying float vRock;
void main(){
  float a=1.0-smoothstep(0.7*vRock,1.0,length(gl_PointCoord-0.5)*2.0);
  gl_FragColor=vec4(mix(vec3(0.16,0.11,0.07),vec3(0.008),vRock),a*vA*mix(0.13,0.95,vRock));
}`,
  });
  const points = new THREE.Points(geo, mat);
  points.frustumCulled = false;
  points.renderOrder = 18;
  return {
    points,
    update(t: number, pixelHeight: number, density: number) {
      geo.setDrawRange(0, Math.floor(4000 * density));
      mat.uniforms.uTime.value = t;
      mat.uniforms.uScale.value = pixelHeight * 0.6;
    },
    dispose() { geo.dispose(); mat.dispose(); },
  };
}
