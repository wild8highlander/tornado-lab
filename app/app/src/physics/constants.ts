/**
 * Canonical constants of the tornado master equation.
 *
 * Twin of `lab/master_equation.py` and `tasks/solver/solver.py`. Every value
 * here is a committed number of the repository: the browser engine is checked
 * against the Python protocols (see `physics/*.selftest.ts`).
 */

/** Golden ratio -- the geometry of the two-cylinder corkscrew. */
export const PHI = (1 + Math.sqrt(5)) / 2;

/** Monograph Table 2 circulations (symmetric reduced family). */
export const FIBONACCI: readonly number[] = [13, 13, 21, 21];

/** The monograph balance angle theta_b = asin(1/(4 pi + 2 sqrt(3))). */
export const THETA_B = Math.asin(1 / (4 * Math.PI + 2 * Math.sqrt(3)));

export const TWO_PI = 2 * Math.PI;

/** Initial kinetic-energy normalisation of the phi-seed: E = 1/2 <|u|^2>. */
export const E_REF = 0.5;

/* ------------------------------------------------------------------ */
/* Two-cylinder corkscrew design constants (SI)                       */
/* ------------------------------------------------------------------ */

export const H_BASE = 1200; // trunk height (cloud base), m
export const R1_BASE = 40; // core radius of the main cylinder, m
export const R2_BASE = 25; // core radius of the lateral cylinder at the ground, m
export const ALPHA_DEG = 10; // lateral cylinder tilt from the vertical, deg
export const GAMMA1_BASE = 33000; // circulation of the main trunk, m^2/s
export const NU_BASE = 1; // effective turbulent viscosity, m^2/s
export const KAPPA_W = 0.08; // precession as a fraction of the core-edge rate
export const A_SNAKE = 0.1; // bending Kelvin-wave amplitude (fraction of d0)
export const OMEGA_W_REL = 0.8; // bending-wave frequency (fraction of Omega_p)
export const M_TREM = 6; // tremble frequency = m_trem * Omega_p

/** Moore 2013 couplet anchor (empirical layer). */
export const RC_MOORE = 53.6861631170474; // m
export const V_MOORE = 23.25; // m/s
export const SHEAR_S_THETA = V_MOORE / RC_MOORE; // V_max/R_c core shear, 1/s
export const PI_A = Math.PI / 1200; // pi-needle radius (fraction of R_c)
export const PI_L = Math.PI / 30; // pi-needle length (fraction of R_c)
export const N_STATIONS = 30; // antenna tiers along the trunk
export const GAMMA_PI_CERTIFIED = 1.3728838912813e-3; // 1/s

/** Burgers-Rott peak of the Lamb-Oseen vortex: x* solves e^x = 1 + 2x. */
export function burgersRottX(): number {
  let lo = 1;
  let hi = 2;
  for (let i = 0; i < 200; i++) {
    const mid = 0.5 * (lo + hi);
    if (Math.exp(mid) - (1 + 2 * mid) > 0) hi = mid;
    else lo = mid;
  }
  return 0.5 * (lo + hi);
}

export const BURGERS_ROTT_X = burgersRottX();
export const BURGERS_ROTT_RPEAK_OVER_RC = Math.sqrt(BURGERS_ROTT_X);
export const BURGERS_ROTT_VPEAK_FACTOR =
  (1 - Math.exp(-BURGERS_ROTT_X)) / (Math.sqrt(BURGERS_ROTT_X) * (1 - Math.exp(-1)));

/** Committed design values of the corkscrew (from lab/data). */
export const OMEGA_P_DESIGN = 0.2626056561016273; // rad/s
export const T_WOBBLE_DESIGN = 23.9263; // s
export const KELVIN_OMEGA1_DESIGN = 1.2862070369784493; // rad/s
export const N_RES_DESIGN = 3.6105;
export const MEAN_CHIRALITY = Math.log(5) / 4; // 0.40236...
export const KAPPA_WAVENUMBER = 0.004900919; // m^-1 (committed)
export const TAU_WAVENUMBER = 0.004978880; // m^-1 (committed)
export const L_HELIX = 1788.13; // m (committed)
