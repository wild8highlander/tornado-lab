/** Raymarched funnel: radius profile from solver data; 3D noise and self-shadowing are visual. */
import * as THREE from "three";

export function createVolume(steps = 64) {
  const data = new Uint8Array(32 ** 3).map(() => Math.random() * 256);
  const noise = new THREE.Data3DTexture(data, 32, 32, 32);
  noise.format = THREE.RedFormat;
  noise.minFilter = noise.magFilter = THREE.LinearFilter;
  noise.wrapS = noise.wrapT = noise.wrapR = THREE.RepeatWrapping;
  noise.unpackAlignment = 1;
  noise.needsUpdate = true;
  const geo = new THREE.BoxGeometry(1, 1, 1).translate(0, 0.5, 0);
  const mat = new THREE.ShaderMaterial({
    uniforms: { uN: { value: noise }, uTime: { value: 0 }, uFlash: { value: 0 }, uR: { value: new Array(24).fill(0) } },
    transparent: true, depthWrite: false, side: THREE.BackSide,
    vertexShader: `varying vec3 vO; varying vec3 vP;
void main(){ vO=(inverse(modelMatrix)*vec4(cameraPosition,1.0)).xyz; vP=position; gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0); }`,
    fragmentShader: `#define STEPS ${steps}
uniform highp sampler3D uN; uniform float uTime, uFlash, uR[24]; varying vec3 vO; varying vec3 vP;
float density(vec3 p){
  float h=p.y; if(h<0.0||h>1.0) return 0.0;
  p.xz-=vec2(sin(h*4.0+uTime*0.7),cos(h*3.0+uTime*0.5))*0.05*h;
  float x=h*23.0; int j=int(min(x,22.0)); float R=mix(uR[j],uR[j+1],x-float(j));
  float r=length(p.xz); if(r>R*3.6) return 0.0;
  float a=uTime*1.1-h*5.0; vec3 q=vec3(mat2(cos(a),-sin(a),sin(a),cos(a))*p.xz, h*0.7-uTime*0.08);
  float n=texture(uN,q*0.45).r*0.65+texture(uN,q*1.3).r*0.35;
  float d=1.0-smoothstep(R*0.55,R*1.2,r+(n-0.5)*R*2.8);
  d=max(d,(1.0-smoothstep(0.0,0.13,h))*(1.0-smoothstep(R*1.5,R*3.5,r+(n-0.5)*R*6.0))*0.6);
  return d*(1.0-smoothstep(0.75,1.0,h));
}
void main(){
  vec3 rd=normalize(vP-vO);
  vec3 t0=(vec3(-0.5,0.0,-0.5)-vO)/rd, t1=(vec3(0.5,1.0,0.5)-vO)/rd;
  vec3 a=min(t0,t1), b=max(t0,t1);
  float near=max(max(a.x,max(a.y,a.z)),0.0), far=min(b.x,min(b.y,b.z));
  if(far<=near) discard;
  float ds=(far-near)/float(STEPS);
  vec3 p=vO+rd*(near+ds*fract(sin(dot(gl_FragCoord.xy,vec2(12.9898,78.233)))*43758.5453));
  vec3 L=normalize(vec3(-0.8,0.35,-0.5));
  float g=0.55, hg=(1.0-g*g)/pow(1.0+g*g-2.0*g*dot(rd,L),1.5);
  vec4 acc=vec4(0.0);
  for(int i=0;i<STEPS;i++){
    float d=density(p);
    if(d>0.01){
      float s=density(p+L*0.02)+density(p+L*0.055)+density(p+L*0.11);
      float lit=exp(-s*1.6);
      vec3 c=vec3(0.018,0.022,0.032)+vec3(1.0,0.52,0.22)*lit*(0.2+0.22*hg)+vec3(0.15,0.19,0.26)*p.y*p.y+vec3(0.6,0.7,1.0)*uFlash*d;
      c=mix(vec3(0.13,0.085,0.045),c,smoothstep(0.0,0.18,p.y));
      float al=1.0-exp(-d*ds*26.0);
      acc+=(1.0-acc.a)*al*vec4(c,1.0);
      if(acc.a>0.97) break;
    }
    p+=rd*ds;
  }
  gl_FragColor=vec4(acc.rgb/max(acc.a,0.001),acc.a);
}`,
  });
  const mesh = new THREE.Mesh(geo, mat);
  mesh.renderOrder = 12;
  mesh.frustumCulled = false;
  return {
    mesh,
    update(t: number, flash: number, profile: number[], height: number) {
      const width = Math.max(...profile) * 4;
      mat.uniforms.uTime.value = t;
      mat.uniforms.uFlash.value = flash;
      mat.uniforms.uR.value = profile.map((r) => r / width);
      mesh.scale.set(width, height, width);
    },
    dispose() { geo.dispose(); mat.dispose(); noise.dispose(); },
  };
}
