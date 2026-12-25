/**
 * Browser twin of the conjugated operators in
 * research/tornado_master_equation_lab/master_lab:
 *
 *   cone_profile.py          conical base state (u_r, u_theta, u_z, delta_p)
 *   piercing_cylinder.py     S_pierce field and counter-flow diagnostics
 *   lateral_cylinder.py      S_cyl envelope, velocity and acceleration S_r/S_theta/S_z
 *   needles_twist.py         divergence-free needle perturbation du = curl A
 *   master_equation.py       evaluate_si_conical_master sequence
 *
 * The script `scripts/export_conjugate_reference.py` evaluates the original
 * Python functions and writes `conjugate_operators.reference.ts`; the self-test
 * compares this port with that reference.
 *
 * The sequence is ONE-WAY: cone -> S_pierce + S_cyl -> counter-flow metrics,
 * and a separate `du = curl A` needle field.  Nothing here feeds momentum or
 * pressure back into a solver, and this is not a two-way coupled model.
 *
 * The 24 needle nucleation sites are sampled by numpy's default_rng(seed=42)
 * on the Python side and passed in here (the committed reference sites), so
 * the browser evaluates the vector-potential sum and its curl on the exact
 * same sites instead of re-sampling them.
 */
import {
  DEFAULT_MASTER_CONTROLS,
  E,
  RHO_S,
  condensationFunnelRadius,
  drcDz,
  rCProfile,
  uMaxProfile,
  zetaAxisExact,
  zetaAxisLegacyPdf,
  type MasterControls,
} from "./masterEquation";

export interface NeedleSites {
  x: readonly number[];
  y: readonly number[];
  z: readonly number[];
  tx: readonly number[];
  ty: readonly number[];
  tz: readonly number[];
  weight: readonly number[];
}

export interface ConjugateMetrics {
  cone_mode: string;
  r_c_ground_m: number;
  r_c_top_m: number;
  cone_angle_eff_deg: number;
  u_theta_max_ms: number;
  delta_p_min_pa: number;
  r_funnel_max_m: number;
  zeta_axis_num_s1: number;
  zeta_axis_exact_sqrt_e_s1: number;
  zeta_axis_legacy_no_sqrt_e_s1: number;
  zeta_exact_rel_err: number;
  zeta_legacy_rel_err: number;
  cyclostrophic_residual_pa_per_m: number;
  reported_residual_with_c_hold_flag: number;
  c_hold_active: boolean;
  cyl_coupling_accel_rms: number;
  swirl_ratio_mean: number;
  counterflow_area_fraction: number;
  max_downdraft_ms: number;
  max_updraft_ms: number;
  mean_abs_helicity: number;
  u_r_total_min_ms: number;
  u_r_total_max_ms: number;
  u_z_total_min_ms: number;
  u_z_total_max_ms: number;
  u_theta_total_max_ms: number;
}

export interface NeedleMetrics {
  div_to_grad_ratio: number;
  omega_rms: number;
  max_speed_ms: number;
}

export interface ConjugateResult {
  metrics: ConjugateMetrics;
  needle: NeedleMetrics;
}

/* ------------------------------------------------------------------ */
/* Fixed ControlVector fields that are not exposed as master sliders  */
/* (exact defaults from master_lab/config.py)                         */
/* ------------------------------------------------------------------ */
const R_CYL_M = 220.0;
const CYL_THICKNESS_M = 55.0;
const CYL_Z_MIN_M = 0.0;
const CYL_Z_MAX_M = 950.0;
const CYL_SWIRL_BOOST = 0.35;
const PIERCE_ENABLED = true;
const R_PIERCE_M = 42.0;
const W_DOWN_MS = -26.0;
const W_UP_PEAK_MS = 18.0;
const PIERCE_DECAY_M = 900.0;
const PIERCE_SWIRL_SIGN = -1.0;
const NEEDLE_CORE_M = 6.0;
const NUCLEATION_STRENGTH = 0.18;
const DOMAIN_RADIUS_M = 350.0;
const NR = 80;
const NZ = 64;

const clamp = (x: number, a: number, b: number) => Math.max(a, Math.min(b, x));

function linspace(a: number, b: number, n: number): number[] {
  const out = new Array<number>(n);
  if (n === 1) {
    out[0] = a;
    return out;
  }
  for (let i = 0; i < n; i += 1) out[i] = a + ((b - a) * i) / (n - 1);
  return out;
}


/** np.gradient(arr, h, axis, edge_order=1) on a 2-D (nz, nr) row-major array. */
function gradient2D(
  a: Float64Array,
  nz: number,
  nr: number,
  axis: 0 | 1,
  h: number,
): Float64Array {
  const out = new Float64Array(a.length);
  if (axis === 1) {
    for (let iz = 0; iz < nz; iz += 1) {
      const row = iz * nr;
      out[row] = (a[row + 1] - a[row]) / h;
      for (let ir = 1; ir < nr - 1; ir += 1) {
        out[row + ir] = (a[row + ir + 1] - a[row + ir - 1]) / (2 * h);
      }
      out[row + nr - 1] = (a[row + nr - 1] - a[row + nr - 2]) / h;
    }
  } else {
    for (let ir = 0; ir < nr; ir += 1) {
      out[ir] = (a[nr + ir] - a[ir]) / h;
      for (let iz = 1; iz < nz - 1; iz += 1) {
        out[iz * nr + ir] = (a[(iz + 1) * nr + ir] - a[(iz - 1) * nr + ir]) / (2 * h);
      }
      out[(nz - 1) * nr + ir] = (a[(nz - 1) * nr + ir] - a[(nz - 2) * nr + ir]) / h;
    }
  }
  return out;
}

/** np.gradient(arr, h, axis, edge_order=1) on a flattened (nx, ny, nz) array. */
function gradient3D(
  a: Float64Array,
  nx: number,
  ny: number,
  nz: number,
  axis: 0 | 1 | 2,
  h: number,
): Float64Array {
  const out = new Float64Array(a.length);
  const dim = axis === 0 ? nx : axis === 1 ? ny : nz;
  const stride = axis === 0 ? ny * nz : axis === 1 ? nz : 1;
  for (let idx = 0; idx < a.length; idx += 1) {
    const coord = Math.floor(idx / stride) % dim;
    if (coord === 0) out[idx] = (a[idx + stride] - a[idx]) / h;
    else if (coord === dim - 1) out[idx] = (a[idx] - a[idx - stride]) / h;
    else out[idx] = (a[idx + stride] - a[idx - stride]) / (2 * h);
  }
  return out;
}

interface ConeState {
  uR: Float64Array;
  uTheta: Float64Array;
  uZ: Float64Array;
  deltaP: Float64Array;
}

export function conicalTornadoState(
  c: MasterControls,
  r1d: number[],
  z1d: number[],
): ConeState {
  const nz = z1d.length;
  const nr = r1d.length;
  const uR = new Float64Array(nz * nr);
  const uTheta = new Float64Array(nz * nr);
  const uZ = new Float64Array(nz * nr);
  const deltaP = new Float64Array(nz * nr);
  const wScale = W_UP_PEAK_MS;
  for (let iz = 0; iz < nz; iz += 1) {
    const z = z1d[iz];
    const rc = rCProfile(z, c);
    const um = uMaxProfile(z, c);
    const rcSlope = drcDz(z, c);
    for (let ir = 0; ir < nr; ir += 1) {
      const r = r1d[ir];
      const eta = r / rc;
      const expEta2 = Math.exp(-(eta * eta));
      const idx = iz * nr + ir;
      uTheta[idx] = um * eta * Math.exp(-0.5 * (eta * eta - 1.0));
      deltaP[idx] = -0.5 * E * RHO_S * um * um * expEta2;
      uZ[idx] = wScale * expEta2;
      // cone_profile.py: dpsi_dz = w_scale * rc * rc_slope * (1 - (1+eta^2) e^{-eta^2})
      const dpsiDz = wScale * rc * rcSlope * (1.0 - (1.0 + eta * eta) * expEta2);
      uR[idx] = r > 1e-9 ? -dpsiDz / r : 0.0;
    }
  }
  return { uR, uTheta, uZ, deltaP };
}

export interface VecField {
  uR: Float64Array;
  uTheta: Float64Array;
  uZ: Float64Array;
}

export function piercingCylinderField(
  c: MasterControls,
  R: Float64Array,
  Z: Float64Array,
): VecField {
  const n = R.length;
  const uR = new Float64Array(n);
  const uTheta = new Float64Array(n);
  const uZ = new Float64Array(n);
  if (!PIERCE_ENABLED) return { uR, uTheta, uZ };
  for (let i = 0; i < n; i += 1) {
    const r = R[i];
    const z = Z[i];
    const radial = Math.exp(-((r / R_PIERCE_M) ** 2));
    const distFromTop = Math.max(c.zTopM - z, 0.0);
    const vertical = Math.exp(-distFromTop / Math.max(PIERCE_DECAY_M, 1e-6));
    const groundDamp = Math.tanh(Math.max(z, 0.0) / 80.0);
    const mask = radial * vertical;
    uZ[i] = W_DOWN_MS * mask * groundDamp;
    uR[i] =
      -W_DOWN_MS * 0.25 * (r / Math.max(R_PIERCE_M, 1e-6)) * radial * vertical *
      (1.0 - groundDamp);
    uTheta[i] =
      PIERCE_SWIRL_SIGN * 0.20 * c.uMaxRefMs * (r / Math.max(R_PIERCE_M, 1e-6)) *
      radial * vertical;
  }
  return { uR, uTheta, uZ };
}

export interface LateralCylinderResult extends VecField {
  S_r: Float64Array;
  S_theta: Float64Array;
  S_z: Float64Array;
  swirlRatio: Float64Array;
  coneAngleEffDeg: number;
}

export function lateralCylinderOperator(
  c: MasterControls,
  R: Float64Array,
  Z: Float64Array,
  r1d: number[],
  z1d: number[],
  uR: Float64Array,
  uTheta: Float64Array,
  uZ: Float64Array,
): LateralCylinderResult {
  const nz = z1d.length;
  const nr = r1d.length;
  const n = nz * nr;
  const zeros = () => new Float64Array(n);
  if (!c.cylEnabled) {
    return {
      uR: zeros(),
      uTheta: zeros(),
      uZ: zeros(),
      S_r: zeros(),
      S_theta: zeros(),
      S_z: zeros(),
      swirlRatio: new Float64Array(nz),
      coneAngleEffDeg: 0.0,
    };
  }
  const dr = r1d[1] - r1d[0];
  const dz = z1d[1] - z1d[0];
  const uRc = new Float64Array(n);
  const uTc = new Float64Array(n);
  const uZc = new Float64Array(n);
  const hScale = Math.max(0.08 * (CYL_Z_MAX_M - CYL_Z_MIN_M), 10.0);
  for (let i = 0; i < n; i += 1) {
    const r = R[i];
    const z = Z[i];
    const radial = Math.exp(-0.5 * ((r - R_CYL_M) / Math.max(CYL_THICKNESS_M, 1e-6)) ** 2);
    const zLow = 0.5 * (1.0 + Math.tanh((z - CYL_Z_MIN_M) / hScale));
    const zHigh = 0.5 * (1.0 - Math.tanh((z - CYL_Z_MAX_M) / hScale));
    const W = radial * zLow * zHigh;
    const zNorm = clamp(
      (z - CYL_Z_MIN_M) / Math.max(CYL_Z_MAX_M - CYL_Z_MIN_M, 1.0),
      0.0,
      1.0,
    );
    const inflowHeightWeight = 1.0 - 0.65 * zNorm;
    uRc[i] = -c.uInflowMs * inflowHeightWeight * W;
    uTc[i] = CYL_SWIRL_BOOST * c.uInflowMs * Math.sqrt(zNorm + 0.1) * W;
    uZc[i] = 0.45 * c.uInflowMs * zNorm * W;
  }
  const g = (a: Float64Array, axis: 0 | 1) =>
    gradient2D(a, nz, nr, axis, axis === 1 ? dr : dz);
  const duR_dr = g(uR, 1);
  const duR_dz = g(uR, 0);
  const duT_dr = g(uTheta, 1);
  const duT_dz = g(uTheta, 0);
  const duZ_dr = g(uZ, 1);
  const duZ_dz = g(uZ, 0);
  const durc_dr = g(uRc, 1);
  const durc_dz = g(uRc, 0);
  const dutc_dr = g(uTc, 1);
  const dutc_dz = g(uTc, 0);
  const duzc_dr = g(uZc, 1);
  const duzc_dz = g(uZc, 0);
  const S_r = new Float64Array(n);
  const S_theta = new Float64Array(n);
  const S_z = new Float64Array(n);
  for (let i = 0; i < n; i += 1) {
    const rSafe = Math.max(R[i], 1e-6);
    S_r[i] =
      -(uR[i] * durc_dr[i] + uZ[i] * durc_dz[i] + uRc[i] * duR_dr[i] + uZc[i] * duR_dz[i]) +
      (2.0 * uTheta[i] * uTc[i]) / rSafe;
    S_theta[i] =
      -(uR[i] * dutc_dr[i] + uZ[i] * dutc_dz[i] + uRc[i] * duT_dr[i] + uZc[i] * duT_dz[i]) -
      (uR[i] * uTc[i] + uRc[i] * uTheta[i]) / rSafe;
    S_z[i] =
      -(uR[i] * duzc_dr[i] + uZ[i] * duzc_dz[i] + uRc[i] * duZ_dr[i] + uZc[i] * duZ_dz[i]);
  }
  // Swirl ratio S(z) = |u_theta(R_cyl) + u_theta_cyl| / max(|u_r(R_cyl)+...|,1e-3) * aspect
  let idxCyl = 0;
  let best = Infinity;
  for (let ir = 0; ir < nr; ir += 1) {
    const d = Math.abs(r1d[ir] - R_CYL_M);
    if (d < best) {
      best = d;
      idxCyl = ir;
    }
  }
  const aspect = R_CYL_M / Math.max(c.zTopM, 1.0);
  const swirlRatio = new Float64Array(nz);
  for (let iz = 0; iz < nz; iz += 1) {
    const k = iz * nr + idxCyl;
    swirlRatio[iz] =
      (Math.abs(uTheta[k] + uTc[k]) / Math.max(Math.abs(uR[k] + uRc[k]), 1e-3)) * aspect;
  }
  const alphaEff = c.alphaC + c.cylConeCoupling * Math.max(c.uInflowMs, 0.0);
  const coneAngleEffDeg = (Math.atan(alphaEff) * 180.0) / Math.PI;
  return {
    uR: uRc,
    uTheta: uTc,
    uZ: uZc,
    S_r,
    S_theta,
    S_z,
    swirlRatio,
    coneAngleEffDeg,
  };
}

/**
 * Evaluate the conical base state + S_pierce, then the one-way S_cyl pass,
 * counter-flow diagnostics and the divergence-free needle field.
 */
export function evaluateConjugateOperators(
  master: MasterControls = DEFAULT_MASTER_CONTROLS,
  needleSites?: NeedleSites,
  needleGrid: [number, number, number] = [24, 24, 24],
): ConjugateResult {
  const c: MasterControls = { ...DEFAULT_MASTER_CONTROLS, ...master };
  const r1d = linspace(0.0, DOMAIN_RADIUS_M, NR);
  const z1d = linspace(0.0, c.zTopM, NZ);
  const n = NZ * NR;
  const R = new Float64Array(n);
  const Z = new Float64Array(n);
  for (let iz = 0; iz < NZ; iz += 1) {
    for (let ir = 0; ir < NR; ir += 1) {
      R[iz * NR + ir] = r1d[ir];
      Z[iz * NR + ir] = z1d[iz];
    }
  }
  const cone = conicalTornadoState(c, r1d, z1d);
  const pierce = piercingCylinderField(c, R, Z);
  const baseR = new Float64Array(n);
  const baseT = new Float64Array(n);
  const baseZ = new Float64Array(n);
  for (let i = 0; i < n; i += 1) {
    baseR[i] = cone.uR[i] + pierce.uR[i];
    baseT[i] = cone.uTheta[i] + pierce.uTheta[i];
    baseZ[i] = cone.uZ[i] + pierce.uZ[i];
  }
  const cyl = lateralCylinderOperator(c, R, Z, r1d, z1d, baseR, baseT, baseZ);
  const uRTotal = new Float64Array(n);
  const uThetaTotal = new Float64Array(n);
  const uZTotal = new Float64Array(n);
  for (let i = 0; i < n; i += 1) {
    uRTotal[i] = baseR[i] + cyl.uR[i];
    uThetaTotal[i] = baseT[i] + cyl.uTheta[i];
    uZTotal[i] = baseZ[i] + cyl.uZ[i];
  }

  const dr = r1d[1] - r1d[0];

  // cyclostrophic residual on the cone: d(dp)/dr - rho_s u_theta^2 / r
  const dpdrNum = gradient2D(cone.deltaP, NZ, NR, 1, dr);
  let resSum = 0;
  let resCount = 0;
  for (let iz = 0; iz < NZ; iz += 1) {
    for (let ir = 2; ir < NR - 2; ir += 1) {
      const k = iz * NR + ir;
      const analytic =
        R[k] > 1e-12 ? (RHO_S * cone.uTheta[k] * cone.uTheta[k]) / Math.max(R[k], 1e-12) : 0.0;
      const d = dpdrNum[k] - analytic;
      resSum += d * d;
      resCount += 1;
    }
  }
  const cycloRms = Math.sqrt(resSum / resCount);

  // axial vorticity from the discrete radial derivative of the cone at z=0
  const zetaNum = ((cone.uTheta[1] - cone.uTheta[0]) / dr) * 2.0;
  const zetaExact = zetaAxisExact(0, c);
  const zetaLegacy = zetaAxisLegacyPdf(0, c);

  // S_cyl acceleration RMS
  let aSum = 0;
  for (let i = 0; i < n; i += 1) {
    aSum += cyl.S_r[i] ** 2 + cyl.S_theta[i] ** 2 + cyl.S_z[i] ** 2;
  }
  const cylAccelRms = Math.sqrt(aSum / n);

  // counter-flow diagnostics
  let downCount = 0;
  let maxDown = Infinity;
  let maxUp = -Infinity;
  for (let i = 0; i < n; i += 1) {
    if (uZTotal[i] < 0) {
      downCount += 1;
      if (uZTotal[i] < maxDown) maxDown = uZTotal[i];
    }
    if (uZTotal[i] > 0 && uZTotal[i] > maxUp) maxUp = uZTotal[i];
  }
  const maxDownMs = downCount > 0 ? maxDown : 0.0;
  const maxUpMs = maxUp > -Infinity ? maxUp : 0.0;
  const duzDr = gradient2D(uZTotal, NZ, NR, 1, dr);
  const RUT = new Float64Array(n);
  for (let i = 0; i < n; i += 1) RUT[i] = R[i] * uThetaTotal[i];
  const dRutDr = gradient2D(RUT, NZ, NR, 1, dr);
  const hel = new Float64Array(n);
  for (let iz = 0; iz < NZ; iz += 1) {
    for (let ir = 0; ir < NR; ir += 1) {
      const k = iz * NR + ir;
      const omegaZ =
        R[k] > 1e-6
          ? dRutDr[k] / Math.max(R[k], 1e-6)
          : (2.0 * dRutDr[iz * NR]) / Math.max(dr, 1e-6);
      const omegaTheta = -duzDr[k];
      hel[k] = uThetaTotal[k] * omegaTheta + uZTotal[k] * omegaZ;
    }
  }
  let meanAbsHel = 0;
  for (let i = 0; i < n; i += 1) meanAbsHel += Math.abs(hel[i]);
  meanAbsHel /= n;

  let uThetaMax = -Infinity;
  let urMin = Infinity;
  let urMax = -Infinity;
  let uzMin = Infinity;
  let uzMax = -Infinity;
  for (let i = 0; i < n; i += 1) {
    if (uThetaTotal[i] > uThetaMax) uThetaMax = uThetaTotal[i];
    if (uRTotal[i] < urMin) urMin = uRTotal[i];
    if (uRTotal[i] > urMax) urMax = uRTotal[i];
    if (uZTotal[i] < uzMin) uzMin = uZTotal[i];
    if (uZTotal[i] > uzMax) uzMax = uZTotal[i];
  }
  let deltaPMin = Infinity;
  for (let i = 0; i < n; i += 1) if (cone.deltaP[i] < deltaPMin) deltaPMin = cone.deltaP[i];
  let rFunnelMax = 0;
  for (let iz = 0; iz < NZ; iz += 1) {
    const rf = condensationFunnelRadius(z1d[iz], c);
    if (rf > rFunnelMax) rFunnelMax = rf;
  }

  const rcGround = rCProfile(0, c);
  const rcTop = rCProfile(c.zTopM, c);
  let swirlMean = 0;
  for (let iz = 0; iz < NZ; iz += 1) swirlMean += cyl.swirlRatio[iz];
  swirlMean /= NZ;

  const metrics: ConjugateMetrics = {
    cone_mode: c.coneMode,
    r_c_ground_m: rcGround,
    r_c_top_m: rcTop,
    cone_angle_eff_deg: cyl.coneAngleEffDeg,
    u_theta_max_ms: uThetaMax,
    delta_p_min_pa: deltaPMin,
    r_funnel_max_m: rFunnelMax,
    zeta_axis_num_s1: zetaNum,
    zeta_axis_exact_sqrt_e_s1: zetaExact,
    zeta_axis_legacy_no_sqrt_e_s1: zetaLegacy,
    zeta_exact_rel_err: Math.abs(zetaNum - zetaExact) / Math.max(zetaExact, 1e-12),
    zeta_legacy_rel_err: Math.abs(zetaNum - zetaLegacy) / Math.max(zetaExact, 1e-12),
    cyclostrophic_residual_pa_per_m: cycloRms,
    reported_residual_with_c_hold_flag: cycloRms,
    c_hold_active: false,
    cyl_coupling_accel_rms: cylAccelRms,
    swirl_ratio_mean: swirlMean,
    counterflow_area_fraction: downCount / n,
    max_downdraft_ms: maxDownMs,
    max_updraft_ms: maxUpMs,
    mean_abs_helicity: meanAbsHel,
    u_r_total_min_ms: urMin,
    u_r_total_max_ms: urMax,
    u_z_total_min_ms: uzMin,
    u_z_total_max_ms: uzMax,
    u_theta_total_max_ms: uThetaMax,
  };

  const needle = needleSites
    ? divergenceFreeNeedleField(c, needleSites, needleGrid)
    : { div_to_grad_ratio: 0, omega_rms: 0, max_speed_ms: 0 };

  return { metrics, needle };
}

/**
 * `needles_twist.py::divergence_free_needle_perturbation_3d` evaluated on a
 * supplied site list: A = sum amp * t_hat * exp(-r^2/(2 sigma^2)), du = curl A.
 */
export function divergenceFreeNeedleField(
  master: MasterControls,
  sites: NeedleSites,
  grid: [number, number, number] = [24, 24, 24],
): NeedleMetrics {
  const c = master;
  const [nx, ny, nz] = grid;
  const lim = DOMAIN_RADIUS_M * 0.6;
  const xs = linspace(-lim, lim, nx);
  const ys = linspace(-lim, lim, ny);
  const zs = linspace(0.0, c.zTopM, nz);
  const dx = xs[1] - xs[0];
  const dy = ys[1] - ys[0];
  const dz = zs[1] - zs[0];
  const sigma = Math.max(NEEDLE_CORE_M * 6.0, 2.0 * dx);
  const N = nx * ny * nz;
  const Ax = new Float64Array(N);
  const Ay = new Float64Array(N);
  const Az = new Float64Array(N);
  const nSites = sites.x.length;
  for (let s = 0; s < nSites; s += 1) {
    const sx = sites.x[s];
    const sy = sites.y[s];
    const sz = sites.z[s];
    const amp = NUCLEATION_STRENGTH * c.uMaxRefMs * sites.weight[s] * sigma;
    const tx = amp * sites.tx[s];
    const ty = amp * sites.ty[s];
    const tz = amp * sites.tz[s];
    let idx = 0;
    for (let i = 0; i < nx; i += 1) {
      const dxx = xs[i] - sx;
      for (let j = 0; j < ny; j += 1) {
        const dyy = ys[j] - sy;
        for (let k = 0; k < nz; k += 1) {
          const dzz = zs[k] - sz;
          const gauss = Math.exp(-0.5 * (dxx * dxx + dyy * dyy + dzz * dzz) / (sigma * sigma));
          Ax[idx] += tx * gauss;
          Ay[idx] += ty * gauss;
          Az[idx] += tz * gauss;
          idx += 1;
        }
      }
    }
  }
  const dAz_dy = gradient3D(Az, nx, ny, nz, 1, dy);
  const dAy_dz = gradient3D(Ay, nx, ny, nz, 2, dz);
  const dAx_dz = gradient3D(Ax, nx, ny, nz, 2, dz);
  const dAz_dx = gradient3D(Az, nx, ny, nz, 0, dx);
  const dAy_dx = gradient3D(Ay, nx, ny, nz, 0, dx);
  const dAx_dy = gradient3D(Ax, nx, ny, nz, 1, dy);
  const duX = new Float64Array(N);
  const duY = new Float64Array(N);
  const duZ = new Float64Array(N);
  for (let i = 0; i < N; i += 1) {
    duX[i] = dAz_dy[i] - dAy_dz[i];
    duY[i] = dAx_dz[i] - dAz_dx[i];
    duZ[i] = dAy_dx[i] - dAx_dy[i];
  }
  const dUx_dx = gradient3D(duX, nx, ny, nz, 0, dx);
  const dUy_dy = gradient3D(duY, nx, ny, nz, 1, dy);
  const dUz_dz = gradient3D(duZ, nx, ny, nz, 2, dz);
  let divSq = 0;
  let gradSq = 0;
  let sliceCount = 0;
  for (let i = 2; i < nx - 2; i += 1) {
    for (let j = 2; j < ny - 2; j += 1) {
      for (let k = 2; k < nz - 2; k += 1) {
        const idx = (i * ny + j) * nz + k;
        const div = dUx_dx[idx] + dUy_dy[idx] + dUz_dz[idx];
        divSq += div * div;
        gradSq += dUx_dx[idx] ** 2 + dUy_dy[idx] ** 2 + dUz_dz[idx] ** 2;
        sliceCount += 1;
      }
    }
  }
  const divRatio =
    Math.sqrt(divSq / sliceCount) / (Math.sqrt(gradSq / sliceCount) + 1e-12);

  const dUz_dy = gradient3D(duZ, nx, ny, nz, 1, dy);
  const dUy_dz = gradient3D(duY, nx, ny, nz, 2, dz);
  const dUx_dz = gradient3D(duX, nx, ny, nz, 2, dz);
  const dUz_dx = gradient3D(duZ, nx, ny, nz, 0, dx);
  const dUy_dx = gradient3D(duY, nx, ny, nz, 0, dx);
  const dUx_dy = gradient3D(duX, nx, ny, nz, 1, dy);
  let omegaSq = 0;
  let maxSpeedSq = 0;
  for (let i = 0; i < N; i += 1) {
    const wx = dUz_dy[i] - dUy_dz[i];
    const wy = dUx_dz[i] - dUz_dx[i];
    const wz = dUy_dx[i] - dUx_dy[i];
    omegaSq += wx * wx + wy * wy + wz * wz;
    const speedSq = duX[i] * duX[i] + duY[i] * duY[i] + duZ[i] * duZ[i];
    if (speedSq > maxSpeedSq) maxSpeedSq = speedSq;
  }
  return {
    div_to_grad_ratio: divRatio,
    omega_rms: Math.sqrt(omegaSq / N),
    max_speed_ms: Math.sqrt(maxSpeedSq),
  };
}
