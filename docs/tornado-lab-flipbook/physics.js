/*
 * Browser twin of the closed forms of `lab/master_equation.py`
 * (sections 4-9) and `app/app/src/physics/corkscrew.ts`.
 *
 * Every function here is a closed-form identity from the repository:
 * no solver, no particle simulation. The page uses this module to
 * recalculate the scene and the numbers live from the control vector.
 */
(function (global) {
  'use strict';

  const PHI = (1 + Math.sqrt(5)) / 2;
  const FIBONACCI = [13, 13, 21, 21];
  const THETA_B = Math.asin(1 / (4 * Math.PI + 2 * Math.sqrt(3)));
  const TWO_PI = 2 * Math.PI;

  /* Two-cylinder corkscrew design constants (SI), same as the protocol. */
  const H_BASE = 1200;        // trunk height (cloud base), m
  const R1_BASE = 40;         // core radius of the main cylinder, m
  const R2_BASE = 25;         // core radius of the lateral cylinder at the ground, m
  const ALPHA_DEG = 10;       // lateral cylinder tilt from the vertical, deg
  const GAMMA1_BASE = 33000;  // circulation of the main trunk, m^2/s
  const NU_BASE = 1;          // effective turbulent viscosity, m^2/s
  const KAPPA_W = 0.08;       // precession as a fraction of the core-edge rate
  const A_SNAKE = 0.10;       // bending Kelvin-wave amplitude (fraction of d0)
  const OMEGA_W_REL = 0.8;    // bending-wave frequency (fraction of Omega_p)
  const M_TREM = 6;           // tremble frequency = m_trem * Omega_p

  /* Moore 2013 couplet anchor (empirical layer). */
  const RC_MOORE = 53.6861631170474;
  const V_MOORE = 23.25;
  const SHEAR_S_THETA = V_MOORE / RC_MOORE;
  const PI_A = Math.PI / 1200;
  const PI_L = Math.PI / 30;
  const N_STATIONS = 30;
  const GAMMA_PI_CERTIFIED = 1.3728838912813e-3;

  function burgersRottX() {
    let lo = 1, hi = 2;
    for (let i = 0; i < 200; i++) {
      const mid = 0.5 * (lo + hi);
      if (Math.exp(mid) - (1 + 2 * mid) > 0) hi = mid;
      else lo = mid;
    }
    return 0.5 * (lo + hi);
  }

  const BURGERS_ROTT_X = burgersRottX();
  const BURGERS_ROTT_RPEAK_OVER_RC = Math.sqrt(BURGERS_ROTT_X);

  function defaultParams() {
    return {
      H: H_BASE, R1: R1_BASE, R2: R2_BASE, alphaDeg: ALPHA_DEG,
      gamma1: GAMMA1_BASE, nu: NU_BASE, kappaW: KAPPA_W,
      aSnake: A_SNAKE, omegaWRel: OMEGA_W_REL, mTrem: M_TREM,
      scale: 1, handedness: 1,
    };
  }

  function tanAlpha(p) { return Math.tan(p.alphaDeg * Math.PI / 180); }
  function gamma2(p) { return p.gamma1 / PHI; }

  /* ---------------- exact Navier-Stokes primitives ---------------- */

  function lambOseen(r, gamma, rc) {
    const rr = Math.max(r, 1e-12);
    return gamma / (TWO_PI * rr) * (1 - Math.exp(-(rr * rr) / (rc * rc)));
  }

  function lambOseenAngularVelocity(r, gamma, rc) {
    const rr = Math.max(r, 1e-12);
    return gamma / (TWO_PI * rr * rr) * (1 - Math.exp(-(rr * rr) / (rc * rc)));
  }

  /** Exact Navier-Stokes core-diffusion law: R_c^2(t) = R_c0^2 + 4 nu t. */
  function coreRadius(rc0, nu, t) {
    return Math.sqrt(rc0 * rc0 + 4 * nu * Math.max(t, 0));
  }

  function lambOseenPeak(gamma, rc) {
    const x = BURGERS_ROTT_X;
    const rPeak = Math.sqrt(x) * rc;
    const vPeak = gamma / (TWO_PI * rPeak) * (1 - Math.exp(-x));
    return { rPeak, vPeak };
  }

  /* ---------------- letters W and K ---------------- */

  /** Letter W: Omega_p = kappa_w Gamma1/(2 pi R1^2). */
  function precessionOmega(p) { return p.kappaW * p.gamma1 / (TWO_PI * p.R1 * p.R1); }
  function wobblePeriod(p) { return TWO_PI / precessionOmega(p); }
  function trembleFrequency(p) { return p.mTrem * precessionOmega(p); }
  function flexuralWaveFrequency(p) { return p.omegaWRel * precessionOmega(p); }

  /** Kelvin local-induction spectrum: omega_k = (2S/pi_L^2) ln(1/Pi_a) sin^2(pi k/2N). */
  function kelvinLiaOmega(k) {
    return (2 * SHEAR_S_THETA / (PI_L * PI_L)) * Math.log(1 / PI_A) *
      Math.pow(Math.sin(Math.PI * k / (2 * N_STATIONS)), 2);
  }

  /** Certified pi-antenna closure gamma = n_theta C_n V Pi_a ln(1+Pi_l)/(pi R Pi_l). */
  function piNeedleGammaCertified(nTheta, cN) {
    const nt = nTheta == null ? 4 : nTheta;
    const cn = cN == null ? 1 : cN;
    return nt * cn * V_MOORE * PI_A * Math.log(1 + PI_L) / (Math.PI * RC_MOORE * PI_L);
  }

  function kelvinQualityFactor(gamma) { return kelvinLiaOmega(1) / gamma; }

  /* ---------------- letter T2: the envelope ---------------- */

  function straightAxisOffset(z, p) { return z * tanAlpha(p); }

  function lateralCoreRadius(z, p, t) {
    const r2z = p.R2 * (1 + 0.5 * Math.min(Math.max(z / p.H, 0), 1));
    return Math.sqrt(r2z * r2z + 4 * p.nu * Math.max(t, 0));
  }

  /** R_env = max(R1, d0(z) + R_c2(z,t)). */
  function envelope(z, p, t) {
    return Math.max(p.R1, straightAxisOffset(z, p) + lateralCoreRadius(z, p, t || 0));
  }

  /* ---------------- letter H: conical helix ---------------- */

  /** Winding wavenumber: k_h = 2/(H tan(alpha)); beta(H/2) = 45 deg exactly. */
  function helixWavenumber(p) { return 2 / (p.H * tanAlpha(p)); }

  /** Helical phase transport: psi(z,t) = sigma (k_h z - Omega_p t). */
  function helixPhase(z, t, p) {
    return p.handedness * (helixWavenumber(p) * z - precessionOmega(p) * t);
  }

  /** Axis of the lateral cylinder: conical helix A2(z,t) = (rho cos psi, rho sin psi, z). */
  function screwAxis(z, t, p) {
    const rho = straightAxisOffset(z, p);
    const psi = helixPhase(z, t, p);
    return { x: rho * Math.cos(psi), y: rho * Math.sin(psi), z: z, rho: rho, psi: psi };
  }

  function localPitchTanBeta(z, p) { return p.H / (2 * Math.max(z, 1e-12)); }

  /** Chiral coupling chi(z) = sin(beta) cos(beta) = 2Hz/(4z^2 + H^2). */
  function chirality(z, p) { return 2 * p.H * z / (4 * z * z + p.H * p.H); }

  /** Mean chirality of the cone: <chi> = ln(5)/4. */
  function meanChirality() { return Math.log(5) / 4; }

  /** Thrust/drift ratio: cot(beta(z)) = 2z/H. */
  function thrustRatio(z, p) { return 2 * z / p.H; }

  /** Axial pumping: w_cs(z) = sigma chi(z) u_theta2(z,t). */
  function pumpingVelocity(z, p, t) {
    const rc = lateralCoreRadius(z, p, t || 0);
    const uTh2 = lambOseenPeak(gamma2(p), rc).vPeak;
    return p.handedness * chirality(z, p) * uTh2;
  }

  function maxPumping(p, t) {
    let bestZ = 0, bestW = -Infinity;
    const steps = 2400;
    for (let i = 1; i <= steps; i++) {
      const z = p.H * i / steps;
      const w = pumpingVelocity(z, p, t || 0);
      if (w > bestW) { bestW = w; bestZ = z; }
    }
    return { z: bestZ, w: bestW, zOverH: bestZ / p.H };
  }

  /** Closed-form length of the helical axis (asinh form, verified by quadrature). */
  function helixLength(p) {
    const ta = tanAlpha(p), kh = helixWavenumber(p);
    const A = 1 + ta * ta, B = Math.pow(kh * ta, 2), H = p.H;
    return (H / 2) * Math.sqrt(A + B * H * H) +
      (A / (2 * Math.sqrt(B))) * Math.asinh(H * Math.sqrt(B / A));
  }

  function straightAxisLength(p) { return p.H / Math.cos(p.alphaDeg * Math.PI / 180); }

  /** Bragg synchronism with bending Kelvin modes: n_res = 2/(pi tan(alpha)). */
  function braggResonanceKelvin(p) { return helixWavenumber(p) * p.H / Math.PI; }

  /* ---------------- phi-ladder ---------------- */

  /** Phi-ladder scaling: lengths and circulations x S, winds preserved, time x S. */
  function scaleParams(p, scale) {
    return Object.assign({}, p, {
      H: p.H * scale, R1: p.R1 * scale, R2: p.R2 * scale,
      gamma1: p.gamma1 * scale, nu: p.nu * scale, scale: scale,
    });
  }

  function phiLadder(p) {
    return [1, PHI, PHI * PHI].map(function (s) {
      const q = scaleParams(p, s);
      return {
        scale: s,
        wobblePeriod: wobblePeriod(q),
        chiMean: meanChirality(),
        cotBetaMid: thrustRatio(q.H / 2, q),
        khH: helixWavenumber(q) * q.H,
        envelopeSlope: tanAlpha(q),
        gamma2OverGamma1: gamma2(q) / q.gamma1,
        vPeak1: lambOseenPeak(q.gamma1, q.R1).vPeak,
        nRes: braggResonanceKelvin(q),
      };
    });
  }

  const api = {
    PHI: PHI, FIBONACCI: FIBONACCI, THETA_B: THETA_B, TWO_PI: TWO_PI,
    H_BASE: H_BASE, R1_BASE: R1_BASE, R2_BASE: R2_BASE, ALPHA_DEG: ALPHA_DEG,
    GAMMA1_BASE: GAMMA1_BASE, NU_BASE: NU_BASE, KAPPA_W: KAPPA_W,
    A_SNAKE: A_SNAKE, OMEGA_W_REL: OMEGA_W_REL, M_TREM: M_TREM,
    RC_MOORE: RC_MOORE, V_MOORE: V_MOORE, PI_A: PI_A, PI_L: PI_L,
    N_STATIONS: N_STATIONS, GAMMA_PI_CERTIFIED: GAMMA_PI_CERTIFIED,
    BURGERS_ROTT_X: BURGERS_ROTT_X,
    BURGERS_ROTT_RPEAK_OVER_RC: BURGERS_ROTT_RPEAK_OVER_RC,
    defaultParams: defaultParams,
    tanAlpha: tanAlpha, gamma2: gamma2,
    lambOseen: lambOseen, lambOseenAngularVelocity: lambOseenAngularVelocity,
    coreRadius: coreRadius, lambOseenPeak: lambOseenPeak,
    precessionOmega: precessionOmega, wobblePeriod: wobblePeriod,
    trembleFrequency: trembleFrequency, flexuralWaveFrequency: flexuralWaveFrequency,
    kelvinLiaOmega: kelvinLiaOmega, piNeedleGammaCertified: piNeedleGammaCertified,
    kelvinQualityFactor: kelvinQualityFactor,
    straightAxisOffset: straightAxisOffset, lateralCoreRadius: lateralCoreRadius,
    envelope: envelope,
    helixWavenumber: helixWavenumber, helixPhase: helixPhase, screwAxis: screwAxis,
    localPitchTanBeta: localPitchTanBeta, chirality: chirality,
    meanChirality: meanChirality, thrustRatio: thrustRatio,
    pumpingVelocity: pumpingVelocity, maxPumping: maxPumping,
    helixLength: helixLength, straightAxisLength: straightAxisLength,
    braggResonanceKelvin: braggResonanceKelvin,
    scaleParams: scaleParams, phiLadder: phiLadder,
  };

  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  global.FBPhysics = api;
})(typeof window !== 'undefined' ? window : globalThis);
