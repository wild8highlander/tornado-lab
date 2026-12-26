/**
 * The two-cylinder corkscrew: the analytic layer of the master equation.
 *
 * Direct twin of `lab/master_equation.py` (sections 4-9). Every identity is
 * closed form and is checked to machine precision by
 * `physics/corkscrew.selftest.ts` against the committed Python protocol
 * `lab/data/two_cylinder_corkscrew.json`.
 *
 * The letters:
 *   T2 -- the envelope of the two cylinders: R_env(z,t) = max(R1, |A2| + R_c2)
 *   W  -- precession of the tilted axis: Omega_p = kappa_w Gamma1/(2 pi R1^2)
 *   K  -- bending Kelvin waves (local-induction spectrum)
 *   H  -- chiral coupling chi(z) = sin(beta)cos(beta) = 2Hz/(4z^2+H^2)
 */
import {
  ALPHA_DEG,
  A_SNAKE,
  BURGERS_ROTT_RPEAK_OVER_RC,
  BURGERS_ROTT_VPEAK_FACTOR,
  GAMMA1_BASE,
  GAMMA_PI_CERTIFIED,
  H_BASE,
  KAPPA_W,
  M_TREM,
  N_STATIONS,
  NU_BASE,
  OMEGA_W_REL,
  PHI,
  PI_A,
  PI_L,
  R1_BASE,
  R2_BASE,
  RC_MOORE,
  SHEAR_S_THETA,
  TWO_PI,
  V_MOORE,
} from "./constants";

export interface CorkscrewParams {
  /** trunk height (cloud base), m */
  H: number;
  /** core radius of the main cylinder, m */
  R1: number;
  /** core radius of the lateral cylinder at the ground, m */
  R2: number;
  /** lateral cylinder tilt from the vertical, deg */
  alphaDeg: number;
  /** circulation of the main trunk, m^2/s */
  gamma1: number;
  /** effective turbulent viscosity, m^2/s */
  nu: number;
  /** precession as a fraction of the core-edge angular rate */
  kappaW: number;
  /** bending Kelvin-wave amplitude (fraction of d0) */
  aSnake: number;
  /** bending-wave frequency (fraction of Omega_p) */
  omegaWRel: number;
  /** tremble frequency = m_trem * Omega_p */
  mTrem: number;
  /** phi-ladder multiplier SCALE = phi^k */
  scale: number;
  /** handedness: +1 right-handed screw (cyclonic lift) */
  handedness: number;
}

export function defaultCorkscrewParams(): CorkscrewParams {
  return {
    H: H_BASE,
    R1: R1_BASE,
    R2: R2_BASE,
    alphaDeg: ALPHA_DEG,
    gamma1: GAMMA1_BASE,
    nu: NU_BASE,
    kappaW: KAPPA_W,
    aSnake: A_SNAKE,
    omegaWRel: OMEGA_W_REL,
    mTrem: M_TREM,
    scale: 1,
    handedness: 1,
  };
}

/** Golden-ratio relation of the circulations: Gamma2 = Gamma1/phi. */
export function gamma2(p: CorkscrewParams): number {
  return p.gamma1 / PHI;
}

export function tanAlpha(p: CorkscrewParams): number {
  return Math.tan((p.alphaDeg * Math.PI) / 180);
}

/** Phi-ladder scaling: lengths and circulations x S, winds preserved, time x S. */
export function scaleParams(p: CorkscrewParams, scale: number): CorkscrewParams {
  return {
    ...p,
    H: p.H * scale,
    R1: p.R1 * scale,
    R2: p.R2 * scale,
    gamma1: p.gamma1 * scale,
    nu: p.nu * scale,
    scale,
  };
}

/* ------------------------------------------------------------------ */
/* Exact Navier-Stokes primitives                                     */
/* ------------------------------------------------------------------ */

/** Lamb-Oseen vortex: u_t(r) = Gamma/(2 pi r) (1 - exp(-r^2/Rc^2)). */
export function lambOseen(r: number, gamma: number, rc: number): number {
  const rr = Math.max(r, 1e-12);
  return (gamma / (TWO_PI * rr)) * (1 - Math.exp(-(rr * rr) / (rc * rc)));
}

/** Exact Navier-Stokes core diffusion law: R_c^2(t) = R_c0^2 + 4 nu t. */
export function coreRadius(rc0: number, nu: number, t: number): number {
  return Math.sqrt(rc0 * rc0 + 4 * nu * Math.max(t, 0));
}

/** Burgers-Rott peak of the Lamb-Oseen profile. */
export function lambOseenPeak(gamma: number, rc: number): { rPeak: number; vPeak: number } {
  const x = BURGERS_ROTT_RPEAK_OVER_RC * BURGERS_ROTT_RPEAK_OVER_RC;
  const rPeak = Math.sqrt(x) * rc;
  const vPeak = (gamma / (TWO_PI * rPeak)) * (1 - Math.exp(-x));
  return { rPeak, vPeak };
}

/** Differential rotation Omega_1(r) = u_theta/r -- winds the tilted axis on. */
export function lambOseenAngularVelocity(r: number, gamma: number, rc: number): number {
  const rr = Math.max(r, 1e-12);
  return (gamma / (TWO_PI * rr * rr)) * (1 - Math.exp(-(rr * rr) / (rc * rc)));
}

/* ------------------------------------------------------------------ */
/* Letters W and K                                                     */
/* ------------------------------------------------------------------ */

/** Letter W: Omega_p = kappa_w Gamma1/(2 pi R1^2). */
export function precessionOmega(p: CorkscrewParams): number {
  return (p.kappaW * p.gamma1) / (TWO_PI * p.R1 * p.R1);
}

/** Azimuthal tremble: omega_t = m_trem Omega_p. */
export function trembleFrequency(p: CorkscrewParams): number {
  return p.mTrem * precessionOmega(p);
}

/** Letter K: bending wave frequency omega_w = 0.8 Omega_p. */
export function flexuralWaveFrequency(p: CorkscrewParams): number {
  return p.omegaWRel * precessionOmega(p);
}

/** Kelvin local-induction spectrum: omega_k = (2 S/pi_L^2) ln(1/Pi_a) sin^2(pi k/(2N)). */
export function kelvinLiaOmega(k: number): number {
  return (
    ((2 * SHEAR_S_THETA) / (PI_L * PI_L)) *
    Math.log(1 / PI_A) *
    Math.sin((Math.PI * k) / (2 * N_STATIONS)) ** 2
  );
}

/** Certified pi-antenna closure gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l). */
export function piNeedleGammaCertified(nTheta = 4, cN = 1): number {
  return (nTheta * cN * V_MOORE * PI_A * Math.log(1 + PI_L)) / (Math.PI * RC_MOORE * PI_L);
}

export function kelvinQualityFactor(gamma: number): number {
  return kelvinLiaOmega(1) / gamma;
}

/* ------------------------------------------------------------------ */
/* Letter T2: the envelope                                             */
/* ------------------------------------------------------------------ */

/** Straight tilt of the base system: d0(z) = z tan(alpha). */
export function straightAxisOffset(z: number, p: CorkscrewParams): number {
  return z * tanAlpha(p);
}

/** Lateral cylinder core: linear widening with height plus viscous growth. */
export function lateralCoreRadius(z: number, p: CorkscrewParams, t: number): number {
  const r2z = p.R2 * (1 + 0.5 * Math.min(Math.max(z / p.H, 0), 1));
  return Math.sqrt(r2z * r2z + 4 * p.nu * Math.max(t, 0));
}

/** Letter T2: R_env = max(R1, d0(z) + R_c2(z,t)). */
export function envelopeStraight(z: number, p: CorkscrewParams, t = 0): number {
  return Math.max(p.R1, straightAxisOffset(z, p) + lateralCoreRadius(z, p, t));
}

/** Envelope slope in the z-linear regime: exactly tan(alpha). */
export function envelopeSlopeStraight(p: CorkscrewParams): number {
  return tanAlpha(p);
}

/* ------------------------------------------------------------------ */
/* Letter H: the conical helix and the chiral coupling                */
/* ------------------------------------------------------------------ */

/** Winding wavenumber of the corkscrew: k_h = 2/(H tan(alpha)). */
export function helixWavenumber(p: CorkscrewParams): number {
  return 2 / (p.H * tanAlpha(p));
}

/** Helical phase transport: psi(z,t) = sigma (k_h z - Omega_p t). */
export function helixPhase(z: number, t: number, p: CorkscrewParams): number {
  return p.handedness * (helixWavenumber(p) * z - precessionOmega(p) * t);
}

/**
 * Axis of the corkscrew lateral cylinder:
 * A2(z,t) = (rho(z) cos psi, rho(z) sin psi, z), rho(z) = z tan(alpha).
 */
export function screwAxis(
  z: number,
  t: number,
  p: CorkscrewParams,
): { x: number; y: number; z: number; rho: number; psi: number } {
  const rho = straightAxisOffset(z, p);
  const psi = helixPhase(z, t, p);
  return { x: rho * Math.cos(psi), y: rho * Math.sin(psi), z, rho, psi };
}

/** Local tangent of the thread pitch angle: tan(beta(z)) = H/(2z). */
export function localPitchTanBeta(z: number, p: CorkscrewParams): number {
  return p.H / (2 * Math.max(z, 1e-12));
}

/** Letter H: chi(z) = sin(beta)cos(beta) = 2Hz/(4z^2+H^2). */
export function chirality(z: number, p: CorkscrewParams): number {
  return (2 * p.H * z) / (4 * z * z + p.H * p.H);
}

/** Mean chirality of the cone: <chi> = ln(5)/4. */
export function meanChirality(p: CorkscrewParams): number {
  return Math.log(5) / 4;
}

/** Induced axial thrust: |F_z^ind|/|F_theta| = cot(beta(z)) = 2z/H. */
export function thrustRatio(z: number, p: CorkscrewParams): number {
  return (2 * z) / p.H;
}

/** Axial pumping of the corkscrew: w_cs(z) = sigma chi(z) u_theta2(z,t). */
export function pumpingVelocity(z: number, p: CorkscrewParams, t = 0): number {
  const rc = lateralCoreRadius(z, p, t);
  const uTh2 = lambOseenPeak(gamma2(p), rc).vPeak;
  return p.handedness * chirality(z, p) * uTh2;
}

/** Closed-form length of the helical axis. */
export function helixLength(p: CorkscrewParams): number {
  const ta = tanAlpha(p);
  const kh = helixWavenumber(p);
  const A = 1 + ta * ta;
  const B = (kh * ta) ** 2;
  const H = p.H;
  return (
    (H / 2) * Math.sqrt(A + B * H * H) +
    (A / (2 * Math.sqrt(B))) * Math.asinh((H * Math.sqrt(B)) / Math.sqrt(A))
  );
}

/** Independent numerical check of the helical axis length (quadrature). */
export function helixLengthQuadrature(p: CorkscrewParams, n = 200001): number {
  const ta = tanAlpha(p);
  const kh = helixWavenumber(p);
  let sum = 0;
  const dz = p.H / (n - 1);
  for (let i = 0; i < n; i++) {
    const z = i * dz;
    const f = Math.sqrt(1 + ta * ta * (1 + (kh * z) ** 2));
    const w = i === 0 || i === n - 1 ? 1 : 2;
    sum += w * f;
  }
  // Trapezoid rule: (h/2) [f0 + 2 sum_int + fn].
  return (sum * dz) / 2;
}

/** Curvature and torsion of the conical helix (Frenet-Serret closed forms). */
export function frenetSerretConicalHelix(
  theta: number,
  p: CorkscrewParams,
): { kappa: number; tau: number } {
  const a = tanAlpha(p);
  const b = 1;
  const t2 = theta * theta;
  const num =
    Math.sqrt(a * a * b * b * (t2 + 4) + a ** 4 * (t2 + 2) ** 2) /
    Math.pow(a * a * (1 + t2) + b * b, 1.5);
  const den = a * a * b * (t2 + 6) / (a * a * b * b * (t2 + 4) + a ** 4 * (t2 + 2) ** 2);
  const kh = helixWavenumber(p);
  return { kappa: kh * num, tau: kh * den };
}

/** Independent check of kappa, tau by central differences on the curve. */
export function frenetSerretNumeric(
  theta: number,
  p: CorkscrewParams,
  h = 1e-3,
): { kappa: number; tau: number } {
  const kh = helixWavenumber(p);
  const curve = (th: number): number[] => {
    const ta = tanAlpha(p);
    return [(ta * th * Math.cos(th)) / kh, (ta * th * Math.sin(th)) / kh, th / kh];
  };
  const r0 = curve(theta);
  const rp = curve(theta + h);
  const rm = curve(theta - h);
  const d1 = [0, 1, 2].map((i) => (rp[i] - rm[i]) / (2 * h));
  const d2 = [0, 1, 2].map((i) => (rp[i] - 2 * r0[i] + rm[i]) / (h * h));
  const rp2 = curve(theta + 2 * h);
  const rm2 = curve(theta - 2 * h);
  const d3 = [0, 1, 2].map(
    (i) => (rp2[i] - 2 * rp[i] + 2 * rm[i] - rm2[i]) / (2 * h ** 3),
  );
  const cross = [
    d1[1] * d2[2] - d1[2] * d2[1],
    d1[2] * d2[0] - d1[0] * d2[2],
    d1[0] * d2[1] - d1[1] * d2[0],
  ];
  const n1 = Math.hypot(d1[0], d1[1], d1[2]);
  const nCross = Math.hypot(cross[0], cross[1], cross[2]);
  const kappa = nCross / (n1 * n1 * n1);
  const c2 = [
    d2[1] * d3[2] - d2[2] * d3[1],
    d2[2] * d3[0] - d2[0] * d3[2],
    d2[0] * d3[1] - d2[1] * d3[0],
  ];
  const tau = (d1[0] * c2[0] + d1[1] * c2[1] + d1[2] * c2[2]) / (nCross * nCross);
  return { kappa, tau };
}

/** Bragg synchronism: n_res = k_h H / pi = 2/(pi tan(alpha)). */
export function braggResonanceKelvin(p: CorkscrewParams): number {
  return (helixWavenumber(p) * p.H) / Math.PI;
}

/* ------------------------------------------------------------------ */
/* Invariants and summary                                              */
/* ------------------------------------------------------------------ */

export interface InvariantColumn {
  chiMean: number[];
  cotBetaMid: number[];
  khOverH: number[];
  envelopeSlope: number[];
  gamma2OverGamma1: number[];
  vPeak1: number[];
  wobblePeriod: number[];
  nRes: number[];
}

/** Dimensionless corkscrew invariants on the phi-ladder SCALE in {1, phi, phi^2}. */
export function phiLadderInvariants(p: CorkscrewParams): InvariantColumn {
  const inv: InvariantColumn = {
    chiMean: [],
    cotBetaMid: [],
    khOverH: [],
    envelopeSlope: [],
    gamma2OverGamma1: [],
    vPeak1: [],
    wobblePeriod: [],
    nRes: [],
  };
  for (const scale of [1, PHI, PHI * PHI]) {
    const pp = scaleParams(p, scale);
    inv.chiMean.push(meanChirality(pp));
    inv.cotBetaMid.push(thrustRatio(pp.H / 2, pp));
    inv.khOverH.push(helixWavenumber(pp) * pp.H);
    inv.envelopeSlope.push(envelopeSlopeStraight(pp));
    inv.gamma2OverGamma1.push(gamma2(pp) / pp.gamma1);
    inv.vPeak1.push(lambOseenPeak(pp.gamma1, pp.R1).vPeak);
    inv.wobblePeriod.push(TWO_PI / precessionOmega(pp));
    inv.nRes.push(braggResonanceKelvin(pp));
  }
  return inv;
}

/** Maximum and mean axial pumping over the cone (20001 linspace samples). */
export function pumpStats(p: CorkscrewParams): { max: number; mean: number } {
  const n = 20001;
  let max = -Infinity;
  let sum = 0;
  for (let i = 0; i < n; i++) {
    const z = 1e-6 + (i * (p.H - 1e-6)) / (n - 1);
    const w = pumpingVelocity(z, p);
    if (w > max) max = w;
    sum += w;
  }
  return { max, mean: sum / n };
}

/** All closed quantities of the unified principle in one object (SI). */
export function unifiedStateSummary(p: CorkscrewParams): Record<string, unknown> {
  const omegaP = precessionOmega(p);
  const kh = helixWavenumber(p);
  const peak1 = lambOseenPeak(p.gamma1, p.R1);
  const peak2 = lambOseenPeak(gamma2(p), p.R2);
  const fs = frenetSerretConicalHelix((kh * p.H) / 2, p);
  return {
    field: {
      Gamma1_m2_s: p.gamma1,
      Gamma2_m2_s: gamma2(p),
      Gamma2_over_Gamma1: gamma2(p) / p.gamma1,
      nu_eff_m2_s: p.nu,
      r_peak_over_Rc: BURGERS_ROTT_RPEAK_OVER_RC,
      V_peak1_ms: peak1.vPeak,
      V_peak2_ms: peak2.vPeak,
      r_peak1_m: peak1.rPeak,
      r_peak2_m: peak2.rPeak,
      v_peak_factor: BURGERS_ROTT_VPEAK_FACTOR,
    },
    axes: {
      H_m: p.H,
      R1_m: p.R1,
      R2_m: p.R2,
      alpha_deg: p.alphaDeg,
      envelope_slope_m_per_m: envelopeSlopeStraight(p),
      axis_offset_at_H_m: p.H * tanAlpha(p),
    },
    cores: {
      core_diffusion_law: "R_c^2(t) = R_c0^2 + 4 nu t",
      Rc1_at_Tw_m: coreRadius(p.R1, p.nu, TWO_PI / omegaP),
      Rc2_mid_at_Tw_m: lateralCoreRadius(p.H / 2, p, TWO_PI / omegaP),
    },
    phase: {
      k_h_rad_per_m: kh,
      Omega_p_rad_s: omegaP,
      wobble_period_s: TWO_PI / omegaP,
      tremble_freq_hz: trembleFrequency(p) / TWO_PI,
      flexural_wave_freq_hz: flexuralWaveFrequency(p) / TWO_PI,
      screwing_speed_m_s: omegaP / kh,
      handedness_sigma: p.handedness,
    },
    corkscrew: {
      chi_formula: "chi(z) = 2 H z / (4 z^2 + H^2)",
      chi_max: 0.5,
      chi_max_at_z_over_H: 0.5,
      chi_mean_ln5_over_4: meanChirality(p),
      cot_beta_formula: "cot(beta) = 2 z / H",
      cot_beta_at_ground: 0,
      cot_beta_at_cloud: 2,
      cot_beta_mean: 1,
      w_pump_max_ms: pumpStats(p).max,
      w_pump_mean_ms: pumpStats(p).mean,
      helix_length_m: helixLength(p),
      straight_axis_length_m: p.H / Math.cos((p.alphaDeg * Math.PI) / 180),
      bragg_n_res: braggResonanceKelvin(p),
      frenet_kappa_mid_m1: fs.kappa,
      frenet_tau_mid_m1: fs.tau,
    },
    kelvin_tie_in: {
      omega1_LIA_rad_s: kelvinLiaOmega(1),
      gamma_pi_certified_s1: GAMMA_PI_CERTIFIED,
      gamma_pi_formula_s1: piNeedleGammaCertified(),
      Q1_quality: kelvinQualityFactor(GAMMA_PI_CERTIFIED),
    },
  };
}

/* ------------------------------------------------------------------ */
/* Verification of the corkscrew identities                           */
/* ------------------------------------------------------------------ */

export interface IdentityCheck {
  letter: string;
  identity: string;
  expected: number;
  actual: number;
  absError: number;
  ok: boolean;
  note: string;
}

/** Verifies every link of the unified corkscrew principle (17 identities). */
export function corkscrewVerification(p: CorkscrewParams): {
  checks: IdentityCheck[];
  allOk: boolean;
  nChecks: number;
} {
  const checks: IdentityCheck[] = [];
  const add = (
    letter: string,
    identity: string,
    actual: number,
    expected = 0,
    tol = 1e-9,
    note = "",
  ) => {
    const err = Math.abs(actual - expected);
    checks.push({ letter, identity, expected, actual, absError: err, ok: err < tol, note });
  };

  // 100001 points -> 100000 intervals (even), required by Simpson
  const N = 100001;
  const zs = new Float64Array(N);
  for (let i = 0; i < N; i++) zs[i] = 1e-9 + (i / (N - 1)) * p.H;

  // (1) H: chiral maximum exactly at mid-height (beta* = 45 deg)
  add(
    "H",
    "chi(H/2) = 1/2 (beta* = 45 deg, chiral optimum)",
    chirality(p.H / 2, p),
    0.5,
    1e-15,
    `beta(H/2) = ${(
      (Math.atan(localPitchTanBeta(p.H / 2, p)) * 180) / Math.PI
    ).toFixed(6)} deg`,
  );

  // (2) H: closed form chi(z) vs the definition sin(beta)cos(beta)
  let errChi = 0;
  for (let i = 0; i < N; i++) {
    const beta = Math.atan(localPitchTanBeta(zs[i], p));
    errChi = Math.max(errChi, Math.abs(chirality(zs[i], p) - Math.sin(beta) * Math.cos(beta)));
  }
  add("H", "chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2+H^2) (definition, full height)", errChi, 0, 1e-12);

  // (3) H: mean chirality of the cone = ln(5)/4 (quadrature)
  // Simpson quadrature (N even): (h/3) [f0 + 4 sum_odd + 2 sum_even + fn].
  let chiInt = 0;
  const dz = p.H / (N - 1);
  for (let i = 0; i < N; i++) {
    const w = i === 0 || i === N - 1 ? 1 : i % 2 === 1 ? 4 : 2;
    chiInt += w * chirality(zs[i], p);
  }
  chiInt = (chiInt * dz) / 3;
  add("H", "<chi> = (1/H) integral_0^H chi dz = ln(5)/4", chiInt / p.H, meanChirality(p), 1e-12);

  // (4) H: thrust/drift ratio cot(beta) = 2z/H
  let errCot = 0;
  for (let i = 0; i < N; i++) {
    const beta = Math.atan(localPitchTanBeta(zs[i], p));
    errCot = Math.max(
      errCot,
      Math.abs(thrustRatio(zs[i], p) - chirality(zs[i], p) / (Math.sin(beta) ** 2)),
    );
  }
  add("H", "|F_z|/|F_theta| = chi/sin^2(beta) = cot(beta) = 2z/H", errCot, 0, 1e-12);

  // (5) H: Frenet-Serret closed forms vs independent finite differences
  const thetaMid = (helixWavenumber(p) * p.H) / 2;
  const kc = frenetSerretConicalHelix(thetaMid, p);
  const kn = frenetSerretNumeric(thetaMid, p);
  add(
    "H",
    "Frenet-Serret kappa: closed form = FD geometry (theta = k_h H/2)",
    Math.abs(kc.kappa - kn.kappa) / kc.kappa,
    0,
    1e-5,
    `kappa = ${kc.kappa.toFixed(9)} 1/m`,
  );
  add(
    "H",
    "Frenet-Serret tau: closed form = FD geometry (theta = k_h H/2)",
    Math.abs(kc.tau - kn.tau) / kc.tau,
    0,
    1e-5,
    `tau = ${kc.tau.toFixed(9)} 1/m; tau/kappa = ${(kc.tau / kc.kappa).toFixed(6)}`,
  );

  // (6) T2: winding does not change the cone
  add(
    "T2",
    "L_helix: closed form = quadrature",
    helixLength(p),
    helixLengthQuadrature(p),
    1e-8,
    `L = ${helixLength(p).toFixed(3)} m`,
  );

  // (7) T2: |A2(z,t)| = z tan(alpha) for all t
  let errEnv = 0;
  for (let i = 0; i < N; i++) {
    const a = screwAxis(zs[i], 137, p);
    errEnv = Math.max(errEnv, Math.abs(Math.hypot(a.x, a.y) - zs[i] * tanAlpha(p)));
  }
  add("T2", "|A2(z,t)| = z tan(alpha) for all t (corkscrew envelope = base envelope)", errEnv, 0, 1e-12);

  // (8) NS: Burgers-Rott peak ratio
  add(
    "NS",
    "r_peak/R_c = sqrt(x*), x*: e^x = 1+2x (Burgers-Rott 1.1209)",
    BURGERS_ROTT_RPEAK_OVER_RC,
    1.1209064227785341,
    1e-9,
  );

  // (9) NS: core diffusion law
  add("NS", "R_c^2(t) = R_c0^2 + 4 nu t (viscous core diffusion)", coreRadius(p.R1, p.nu, 137.5), Math.sqrt(p.R1 ** 2 + 4 * p.nu * 137.5), 1e-15);

  // (10) W: precession reproduces the design constant
  add("W", "Omega_p = kappa_w Gamma1/(2 pi R1^2) (design)", precessionOmega(p), 0.2626056561016273, 1e-15);

  // (11) phi relation
  add("phi", "Gamma2/Gamma1 = 1/phi", gamma2(p) / p.gamma1, 1 / PHI, 1e-15);

  // (12) phi-ladder: dimensionless invariants are self-similar
  const inv = phiLadderInvariants(p);
  let worst = 0;
  for (const key of ["chiMean", "cotBetaMid", "khOverH", "envelopeSlope", "gamma2OverGamma1", "nRes"] as const) {
    const col = inv[key];
    worst = Math.max(worst, Math.max(...col) - Math.min(...col));
  }
  add("phi", "chi, cot(beta), k_h H, tan(alpha), Gamma2/Gamma1, n_res invariant on the phi-ladder", worst, 0, 1e-12);

  // (13) K: Kelvin LIA spectrum
  add("K", "omega_1 = (2 S/pi_L^2) ln(1/Pi_a) sin^2(pi/(2N))", kelvinLiaOmega(1), 1.2862070369784493, 1e-9);

  // (14) K: pi-antenna closure
  add("K", "gamma_pi = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l)", piNeedleGammaCertified(), GAMMA_PI_CERTIFIED, 1e-15);

  // (15) Bragg: winding between Kelvin modes 3 and 4
  const nRes = braggResonanceKelvin(p);
  add(
    "K",
    "n_res = k_h H/pi = 2/(pi tan(alpha)) in (3, 4) -- off resonance with n = 1",
    Math.floor(nRes) + (nRes > 3 && nRes < 4 ? 0.5 : 9.9),
    3.5,
    1e-9,
    `n_res = ${nRes.toFixed(6)}`,
  );

  // (16) Unified principle: the corkscrew pumping is positive and bounded
  let wMin = Infinity;
  let wMax = -Infinity;
  let zAtMax = 0;
  for (let i = 0; i < N; i++) {
    const w = pumpingVelocity(zs[i], p);
    wMin = Math.min(wMin, w);
    if (w > wMax) {
      wMax = w;
      zAtMax = zs[i];
    }
  }
  const uTh2Ground = lambOseenPeak(gamma2(p), p.R2).vPeak;
  add(
    "H",
    "0 < w_cs(z) <= chi_max max(u_theta2) = (1/2) u_theta2(0) (exact bound)",
    wMin >= 0 && wMax <= 0.5 * uTh2Ground ? 1 : 0,
    1,
    1e-15,
    `max w_cs = ${wMax.toFixed(3)} m/s at z/H = ${(zAtMax / p.H).toFixed(3)}`,
  );

  // (17) phi-ladder: winds preserved under scaling
  let errWind = 0;
  for (const scale of [1, PHI, PHI * PHI]) {
    const pp = scaleParams(p, scale);
    errWind = Math.max(errWind, Math.abs(lambOseenPeak(pp.gamma1, pp.R1).vPeak - peak1Of(p)));
  }
  add("phi", "V_peak1 is preserved under the phi-ladder (winds do not scale)", errWind, 0, 1e-12);

  return { checks, allOk: checks.every((c) => c.ok), nChecks: checks.length };
}

function peak1Of(p: CorkscrewParams): number {
  return lambOseenPeak(p.gamma1, p.R1).vPeak;
}
