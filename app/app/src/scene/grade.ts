/** Visual-only layer: film grade pass and a warm storm-light band on the horizon. */
import * as THREE from "three";
import { ShaderPass } from "three/addons/postprocessing/ShaderPass.js";

const VERT = `varying vec2 vUv; varying vec3 vP;
void main(){ vUv=uv; vP=position; gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0); }`;

export function createGradePass() {
  return new ShaderPass({
    uniforms: { tDiffuse: { value: null }, uTime: { value: 0 }, uFlash: { value: 0 }, uFade: { value: 1 } },
    vertexShader: VERT,
    fragmentShader: `uniform sampler2D tDiffuse; uniform float uTime; uniform float uFlash; uniform float uFade; varying vec2 vUv;
void main(){
  vec2 c=vUv-0.5; float r2=dot(c,c); vec2 ca=c*r2*0.012;
  vec3 col=vec3(texture2D(tDiffuse,vUv+ca).r, texture2D(tDiffuse,vUv).g, texture2D(tDiffuse,vUv-ca).b);
  float l=dot(col,vec3(0.2126,0.7152,0.0722));
  col=clamp(col*mix(vec3(0.82,0.98,1.14),vec3(1.14,1.02,0.86),smoothstep(0.1,0.7,l)),0.0,1.0);
  col=mix(col,col*col*(3.0-2.0*col),0.4);
  col+=uFlash*vec3(0.04,0.06,0.11);
  col*=1.0-0.62*smoothstep(0.12,0.65,r2);
  col+=(fract(sin(dot(vUv*1000.0+fract(uTime)*91.7,vec2(12.9898,78.233)))*43758.5453)-0.5)*0.035;
  gl_FragColor=vec4(col*uFade,1.0);
}`,
  });
}

export function createHorizonGlow() {
  const geometry = new THREE.CylinderGeometry(150, 150, 44, 64, 1, true);
  const material = new THREE.ShaderMaterial({
    vertexShader: VERT,
    fragmentShader: `varying vec3 vP;
void main(){
  float h=(vP.y+22.0)/44.0;
  float side=max(dot(normalize(vP.xz),normalize(vec2(-8.2,-12.5))),0.0);
  float a=exp(-pow((h-0.5)*12.0,2.0))*pow(side,3.0);
  gl_FragColor=vec4(vec3(1.0,0.60,0.28)*a*0.62,1.0);
}`,
    transparent: true, depthWrite: false, side: THREE.BackSide, blending: THREE.AdditiveBlending,
  });
  const mesh = new THREE.Mesh(geometry, material);
  mesh.position.y = 5;
  mesh.renderOrder = -35;
  return { mesh, dispose() { geometry.dispose(); material.dispose(); } };
}
