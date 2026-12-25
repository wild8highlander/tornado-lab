/**
 * Browser twin of lab/two_cylinder.py (section 2.12): the two-cylinder
 * corkscrew. Same closed forms, same committed design constants, no
 * particles and no RK4 — everything is an identity, verified to machine
 * precision by twoCylinder.selftest.ts against the committed Python
 * protocol lab/data/two_cylinder_corkscrew.json.
 *
 * Unified dynamical principle (closed system of five objects):
 *   field      : u = Lamb-Oseen(u1 on trunk) + Lamb-Oseen(u2 on lateral axis);
 *   axes       : dA2/dt = u1(A2) — Helmholtz: vortex lines are material;
 *                differential rotation winds the tilted axis onto the
 *                trunk -> conical helix psi = k_h*z - sigma*Omega_p*t;
 *   cores      : dRc^2/dt = 4*nu — exact NS core-diffusion law;
 *   phase      : psi(z,t) = k_h*z - sigma*Omega_p*t, k_h = 2/(H*tan(alpha));
 *   envelope   : R_env = max(R1, |A2| + Rc2(z,t)) — the cone is preserved.
 *
 * Master-equation letters closed here: T2 (two-cylinder envelope),
 * W (m=1 precession/wobble), K (Kelvin flexural waves), H (chiral
 * coupling chi = sin(beta)*cos(beta), drag-trace conservation).
 */

// --- committed design constants (parent package two_cylinder_tornado) ---
export const PHI = (1.0 + Math.sqrt(5.0)) / 2.0;
export const TWO_PI = 2.0 * Math.PI;
export const H_BASE = 1200.0;        // column height (cloud base), m
export const R1_BASE = 40.0;         // trunk core radius, m
export const R2_BASE = 25.0;         // lateral core radius at ground, m
export const ALPHA_DEG = 10.0;       // lateral tilt from vertical, deg
export const GAMMA1_BASE = 33000.0;  // trunk circulation, m^2/s
export const NU_BASE = 1.0;          // effective turbulent viscosity, m^2/s
export const KAPPA_W = 0.08;         // precession fraction of core-edge spin
export const M_TREM = 6.0;           // tremble frequency = m_trem * Omega_p
export const OMEGA_W_REL = 0.8;      // flexural-wave frequency fraction

// --- committed certificate constants of the repository ---
export const RC_MOORE = 53.6861631170474;      // m, Moore couplet anchor
export const V_MOORE = 23.25;                  // m/s, Moore couplet peak
export const SHEAR_S_THETA = V_MOORE / RC_MOORE;  // core shear, 1/s (exact ratio)
export const PI_A = Math.PI / 1200.0;          // needle radius (fraction of R_c)
export const PI_L = Math.PI / 30.0;            // needle length (fraction of R_c)
export const N_STATIONS = 30;                  // antenna tiers on the trunk
export const GAMMA_PI_CERTIFIED = 1.3728838912813e-3;  // 1/s, 2.7 certificate

export interface CorkscrewParams {
  H: number;
  R1: number;
  R2: number;
  alphaDeg: number;
  Gamma1: number;
  nu: number;
  kappaW: number;
  handedness: number; // sigma = +1 right-handed screw (cyclonic updraft)
}

export const DEFAULT_CORKSCREW: CorkscrewParams = {
  H: H_BASE, R1: R1_BASE, R2: R2_BASE, alphaDeg: ALPHA_DEG,
  Gamma1: GAMMA1_BASE, nu: NU_BASE, kappaW: KAPPA_W, handedness: 1,
};

export function tanAlpha(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return Math.tan((p.alphaDeg * Math.PI) / 180.0);
}

/** phi-relation of the parent design: Gamma2 = Gamma1 / phi (as R1/R2 = phi). */
export function gamma2(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return p.Gamma1 / PHI;
}

// --------------------------------------------------------------- letters ----

/** Letter H: chiral coupling chi(z) = sin(beta)*cos(beta) = 2Hz/(4z^2+H^2). */
export function chirality(z: number, p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return (2.0 * p.H * z) / (4.0 * z * z + p.H * p.H);
}

/** Mean chirality of the cone: <chi> = (1/H)∫chi dz = ln(5)/4 (exact primitive). */
export function meanChirality(): number {
  return Math.log(5.0) / 4.0;
}

/** Local pitch tan(beta(z)) = H/(2z); beta measured from the horizontal plane. */
export function localPitchTanBeta(z: number, p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return p.H / (2.0 * Math.max(z, 1e-12));
}

/** Induced axial thrust ratio |F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H. */
export function thrustRatio(z: number, p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return (2.0 * z) / p.H;
}

/** Screw wavenumber of the winding: k_h = 2/(H*tan(alpha)). */
export function helixWavenumber(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return 2.0 / (p.H * tanAlpha(p));
}

/** Letter W: precession Omega_p = kappa_w * Gamma1 / (2 pi R1^2) (m=1 mode). */
export function precessionOmega(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return (p.kappaW * p.Gamma1) / (TWO_PI * p.R1 * p.R1);
}

export function wobblePeriod(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return TWO_PI / precessionOmega(p);
}

export function trembleFrequencyHz(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return (M_TREM * precessionOmega(p)) / TWO_PI;
}

export function flexuralWaveFrequencyHz(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return (OMEGA_W_REL * precessionOmega(p)) / TWO_PI;
}

/** Vertical phase speed of the winding (phase speed, not fluid speed). */
export function screwingSpeed(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return precessionOmega(p) / helixWavenumber(p);
}

// ------------------------------------------------------- exact NS pieces ----

/** Burgers–Rott/Lamb-Oseen peak: x* solves e^x = 1 + 2x (bisection to machine eps). */
export function burgersRottX(): number {
  let lo = 1.0;
  let hi = 2.0;
  for (let i = 0; i < 200; i += 1) {
    const mid = 0.5 * (lo + hi);
    if (Math.exp(mid) - (1.0 + 2.0 * mid) > 0.0) hi = mid;
    else lo = mid;
  }
  return 0.5 * (lo + hi);
}

export const BURGERS_ROTT_X = burgersRottX();
export const BURGERS_ROTT_RPEAK_OVER_RC = Math.sqrt(BURGERS_ROTT_X);
/** V_peak/V0 under the vortex_core.ts normalization V(R0) = V0*(1-e^-1). */
export const BURGERS_ROTT_VPEAK_FACTOR =
  (1.0 - Math.exp(-BURGERS_ROTT_X)) / (Math.sqrt(BURGERS_ROTT_X) * (1.0 - Math.exp(-1.0)));

/** Lamb-Oseen peak of circulation Gamma: r_peak = sqrt(x*)*Rc, V_peak at it. */
export function lambOseenPeak(gamma: number, rc: number): { rPeak: number; vPeak: number } {
  const rPeak = Math.sqrt(BURGERS_ROTT_X) * rc;
  const vPeak = (gamma / (TWO_PI * rPeak)) * (1.0 - Math.exp(-BURGERS_ROTT_X));
  return { rPeak, vPeak };
}

/** Exact NS core diffusion: Rc^2(t) = Rc0^2 + 4*nu*t. */
export function coreRadius(rc0: number, nu: number, t: number): number {
  return Math.sqrt(rc0 * rc0 + 4.0 * nu * Math.max(t, 0.0));
}

/** Lateral core radius: linear opening with height (parent 0.5 fraction) + viscous growth. */
export function lateralCoreRadius(z: number, p: CorkscrewParams = DEFAULT_CORKSCREW, t = 0.0): number {
  const f = Math.min(Math.max(z / p.H, 0.0), 1.0);
  const r2z = p.R2 * (1.0 + 0.5 * f);
  return Math.sqrt(r2z * r2z + 4.0 * p.nu * Math.max(t, 0.0));
}

/** Letter H in action: axial pumping w_cs(z) = sigma * chi(z) * u_theta2_peak(z). */
export function pumpingVelocity(z: number, p: CorkscrewParams = DEFAULT_CORKSCREW, t = 0.0): number {
  const uTheta2 = lambOseenPeak(gamma2(p), lateralCoreRadius(z, p, t)).vPeak;
  return p.handedness * chirality(z, p) * uTheta2;
}

// -------------------------------------------------------- envelope letter ----

/** Letter T2: envelope R_env = max(R1, rho(z) + Rc2(z,t)); winding keeps the cone. */
export function envelopeRadius(z: number, p: CorkscrewParams = DEFAULT_CORKSCREW, t = 0.0): number {
  const rho = z * tanAlpha(p);
  return Math.max(p.R1, rho + lateralCoreRadius(z, p, t));
}

/** Screw-axis radius: |A2(z,t)| = rho(z) = z*tan(alpha) independent of t. */
export function screwAxisRadius(z: number, p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return z * tanAlpha(p);
}

// ------------------------------------------------------ helix geometry ----

/** Length of the helical axis: closed form of ∫ sqrt(1+tan^2a (1+(k_h z)^2)) dz. */
export function helixLength(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  const ta = tanAlpha(p);
  const kh = helixWavenumber(p);
  const A = 1.0 + ta * ta;
  const B = (kh * ta) * (kh * ta);
  const H = p.H;
  return (H / 2.0) * Math.sqrt(A + B * H * H)
    + (A / (2.0 * Math.sqrt(B))) * Math.asinh(H * Math.sqrt(B / A));
}

/** Independent check of helixLength by trapezoid quadrature (n+1 samples). */
export function helixLengthQuadrature(p: CorkscrewParams = DEFAULT_CORKSCREW, n = 2000000): number {
  const ta = tanAlpha(p);
  const kh = helixWavenumber(p);
  const dz = p.H / n;
  let acc = 0.0;
  for (let i = 0; i <= n; i += 1) {
    const z = i * dz;
    const f = Math.sqrt(1.0 + ta * ta * (1.0 + (kh * z) * (kh * z)));
    acc += i === 0 || i === n ? 0.5 * f : f;
  }
  return acc * dz;
}

/** Exact Frenet–Serret curvature/torsion of the conical helix (closed forms). */
export function frenetSerretConicalHelix(
  theta: number,
  p: CorkscrewParams = DEFAULT_CORKSCREW,
): { kappa: number; tau: number } {
  const a = tanAlpha(p);
  const b = 1.0;
  const t2 = theta * theta;
  const kappaR = Math.sqrt(a * a * b * b * (t2 + 4.0) + Math.pow(a, 4) * Math.pow(t2 + 2.0, 2))
    / Math.pow(a * a * (1.0 + t2) + b * b, 1.5);
  const tauR = (a * a * b * (t2 + 6.0))
    / (a * a * b * b * (t2 + 4.0) + Math.pow(a, 4) * Math.pow(t2 + 2.0, 2));
  const kh = helixWavenumber(p);
  return { kappa: kh * kappaR, tau: kh * tauR };
}

/** FD Frenet–Serret straight off the curve r(theta) = (a theta cos, a theta sin, theta)/k_h. */
export function frenetSerretNumeric(
  theta: number,
  p: CorkscrewParams = DEFAULT_CORKSCREW,
  h = 1e-3,
): { kappa: number; tau: number } {
  const kh = helixWavenumber(p);
  const a = tanAlpha(p);
  const curve = (th: number): number[] =>
    [(a * th * Math.cos(th)) / kh, (a * th * Math.sin(th)) / kh, th / kh];
  const r0 = curve(theta);
  const rp = curve(theta + h);
  const rm = curve(theta - h);
  const rpp = curve(theta + 2 * h);
  const rmm = curve(theta - 2 * h);
  const d1 = rp.map((v, i) => (v - rm[i]) / (2.0 * h));
  const d2 = rp.map((v, i) => (v - 2.0 * r0[i] + rm[i]) / (h * h));
  const d3 = rpp.map((v, i) => (v - 2.0 * rp[i] + 2.0 * rm[i] - rmm[i]) / (2.0 * h * h * h));
  const cross = (u: number[], v: number[]): number[] => [
    u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0],
  ];
  const dot = (u: number[], v: number[]): number => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  const c12 = cross(d1, d2);
  const kappa = Math.sqrt(dot(c12, c12)) / Math.pow(Math.sqrt(dot(d1, d1)), 3);
  const tau = dot(d1, cross(d2, d3)) / dot(c12, c12);
  return { kappa, tau };
}

/** Bragg synchronism of the winding with Kelvin modes: n_res = k_h*H/pi = 2/(pi tan a). */
export function braggResonanceKelvin(p: CorkscrewParams = DEFAULT_CORKSCREW): number {
  return (helixWavenumber(p) * p.H) / Math.PI;
}

// ---------------------------------------------------- Kelvin tie-in (K) ----

/** Letter K: Kelvin/LIA flexural spectrum omega_k (repository formula, N = 30 tiers). */
export function kelvinLiaOmega(k: number): number {
  const s = Math.sin((Math.PI * k) / (2.0 * N_STATIONS));
  return ((2.0 * SHEAR_S_THETA) / (PI_L * PI_L)) * Math.log(1.0 / PI_A) * s * s;
}

/** 2.7 certificate closure rebuilt from its formula: gamma = n_theta*C_n*V*Pi_a*ln(1+Pi_l)/(pi*R*Pi_l). */
export function piNeedleGammaCertified(nTheta = 4, cN = 1.0): number {
  return (nTheta * cN * V_MOORE * PI_A * Math.log(1.0 + PI_L))
    / (Math.PI * RC_MOORE * PI_L);
}

export function kelvinQualityFactor(gamma: number): number {
  return kelvinLiaOmega(1) / gamma;
}

// ---------------------------------------------------- phi-ladder invariants ----

export interface LadderInvariants {
  chiMean: number[];
  cotBetaMid: number[];
  khOverH: number[];
  envelopeSlope: number[];
  gamma2OverGamma1: number[];
  vPeak1Ms: number[];
  wobblePeriodS: number[];
  nRes: number[];
}

/** Scale by S in lengths/circulations/time (winds kept); dimensionless invariants. */
export function scaled(p: CorkscrewParams, scale: number): CorkscrewParams {
  return { ...p, H: p.H * scale, R1: p.R1 * scale, R2: p.R2 * scale,
    Gamma1: p.Gamma1 * scale, nu: p.nu * scale };
}

export function phiLadderInvariants(p: CorkscrewParams = DEFAULT_CORKSCREW): LadderInvariants {
  const inv: LadderInvariants = {
    chiMean: [], cotBetaMid: [], khOverH: [], envelopeSlope: [],
    gamma2OverGamma1: [], vPeak1Ms: [], wobblePeriodS: [], nRes: [],
  };
  for (const scale of [1.0, PHI, PHI * PHI]) {
    const pp = scaled(p, scale);
    inv.chiMean.push(meanChirality());
    inv.cotBetaMid.push(thrustRatio(pp.H / 2.0, pp));
    inv.khOverH.push(helixWavenumber(pp) * pp.H);
    inv.envelopeSlope.push(tanAlpha(pp));
    inv.gamma2OverGamma1.push(gamma2(pp) / pp.Gamma1);
    inv.vPeak1Ms.push(lambOseenPeak(pp.Gamma1, pp.R1).vPeak);
    inv.wobblePeriodS.push(wobblePeriod(pp));
    inv.nRes.push(braggResonanceKelvin(pp));
  }
  return inv;
}
