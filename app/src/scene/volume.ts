/** Visual-only raymarched funnel; its base and top radii come from the conical profile. */
import * as THREE from "three";

export function createVolume(perlin: THREE.Texture) {
  const geo = new THREE.BoxGeometry(1, 1, 1).translate(0, 0.5, 0);
  const mat = new THREE.ShaderMaterial({
    uniforms: { uPerlin: { value: perlin }, uTime: { value: 0 }, uRb: { value: 0.04 }, uRt: { value: 0.25 }, uFlash: { value: 0 } },
    transparent: true, depthWrite: false, side: THREE.BackSide,
    vertexShader: `varying vec3 vO; varying vec3 vP;
void main(){ vO=(inverse(modelMatrix)*vec4(cameraPosition,1.0)).xyz; vP=position; gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0); }`,
    fragmentShader: `uniform sampler2D uPerlin; uniform float uTime, uRb, uRt, uFlash; varying vec3 vO; varying vec3 vP;
float density(vec3 p){
  float h=p.y; if(h<0.0||h>1.0) return 0.0;
  p.xz-=vec2(sin(h*4.0+uTime*0.7),cos(h*3.0+uTime*0.5))*0.05*h;
  float r=length(p.xz), R=mix(uRb,uRt,h*h*0.6+h*0.4), a=atan(p.z,p.x)/6.28318;
  float n=textureLod(uPerlin,vec2(a*2.0+h*1.4-uTime*0.35,h*1.6-uTime*0.18),0.0).r*0.65
         +textureLod(uPerlin,vec2(a*6.0+h*3.0-uTime*0.7,h*5.0-uTime*0.4),0.0).g*0.35;
  float d=1.0-smoothstep(R*0.6,R*1.2,r+(n-0.5)*R*2.6);
  d=max(d,(1.0-smoothstep(0.0,0.13,h))*(1.0-smoothstep(R*1.5,R*3.5,r+(n-0.5)*R*6.0))*0.6);
  return d*(1.0-smoothstep(0.75,1.0,h));
}
void main(){
  vec3 rd=normalize(vP-vO);
  vec3 t0=(vec3(-0.5,0.0,-0.5)-vO)/rd, t1=(vec3(0.5,1.0,0.5)-vO)/rd;
  vec3 a=min(t0,t1), b=max(t0,t1);
  float near=max(max(a.x,max(a.y,a.z)),0.0), far=min(b.x,min(b.y,b.z));
  if(far<=near) discard;
  float ds=(far-near)/72.0;
  vec3 p=vO+rd*(near+ds*fract(sin(dot(gl_FragCoord.xy,vec2(12.9898,78.233)))*43758.5453));
  vec3 L=normalize(vec3(-0.8,0.35,-0.5));
  vec4 acc=vec4(0.0);
  for(int i=0;i<72;i++){
    float d=density(p);
    if(d>0.01){
      float lit=clamp(d-density(p+L*0.035),0.0,1.0);
      vec3 c=vec3(0.018,0.022,0.032)+vec3(1.0,0.52,0.22)*lit*0.7+vec3(0.15,0.19,0.26)*p.y*p.y+vec3(0.6,0.7,1.0)*uFlash*d;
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
    update(t: number, flash: number, rBase: number, rTop: number, height: number, sx: number, sy: number) {
      const width = rTop * 4;
      mat.uniforms.uTime.value = t;
      mat.uniforms.uFlash.value = flash;
      mat.uniforms.uRb.value = Math.max(rBase / width, 0.035);
      mesh.scale.set(width * sx, height * sy, width * sx);
    },
    dispose() { geo.dispose(); mat.dispose(); },
  };
}
