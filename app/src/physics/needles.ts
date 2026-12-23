/** Browser twin of lab/stage2/pi_needles.py (Stage-2 section 2.7). Same gauge, same anchors. */

export const PI_A = Math.PI / 1200;
export const PI_L = Math.PI / 30;
export const ASPECT = 40;
export const COLLAR = 1200;
export const N_STATIONS = 30;
export const PHI = (1 + Math.sqrt(5)) / 2;
export const GOLDEN_COLLAR_STEP = Math.round(COLLAR / (PHI * PHI));

export const COUPLET_SEPARATION_M = 107.3723262340948;
export const AZIMUTHAL_SHEAR_S1 = 0.43307248367349316;
export const DURATION_S = 2340;
export const STORM_SPEED_MS = 9.52539076923077;
export const TRACK_BEARING_DEG = 72.97363511176708;
export const SUBGRID_YARDSTICK_M = 250;
export const RHO_REF = 1.15;
export const MODEL_FOLDED_PEAK_MS = 26.091;

/** Python certificate at n_θ = 4, C_n = 1, couplet Rankine speed. */
export const CERTIFIED_GAMMA = 0.0013728838912813;

export function coreRadiusM(): number {
  return COUPLET_SEPARATION_M / 2;
}

export function vMaxMs(): number {
  return AZIMUTHAL_SHEAR_S1 * coreRadiusM();
}

export function gammaRate(
  nTheta: number,
  cN: number,
  vMax = vMaxMs(),
  radius = coreRadiusM(),
): number {
  const ln = Math.log(1 + PI_L);
  return (nTheta * cN * vMax * PI_A * ln) / (Math.PI * radius * PI_L);
}

export function liaBetaDim(vMax = vMaxMs(), radius = coreRadiusM()): number {
  return 0.5 * radius * vMax * Math.log(1 / PI_A);
}

export function liaBetaMatrix(vMax = vMaxMs(), radius = coreRadiusM()): number {
  const dz = PI_L * radius;
  return liaBetaDim(vMax, radius) / (dz * dz);
}

export type Scales = {
  radiusM: number;
  vMax: number;
  lengthM: number;
  thickM: number;
  heightM: number;
  nNeedles: number;
  gamma: number;
  tau: number;
  eFolds: number;
  survival: number;
  volumeFraction: number;
  subgridRatio: number;
  trunkDrag: number;
  columnMass: number;
  betaMatrix: number;
  omegaBend: number;
};

export function scalesFor(nTheta: number, cN: number): Scales {
  const radiusM = coreRadiusM();
  const vMax = vMaxMs();
  const lengthM = PI_L * radiusM;
  const thickM = PI_A * radiusM;
  const heightM = Math.PI * radiusM;
  const gamma = gammaRate(nTheta, cN, vMax, radiusM);
  const nNeedles = N_STATIONS * nTheta;
  const volNeedles = nNeedles * Math.PI * thickM * thickM * lengthM;
  const volCore = Math.PI * radiusM * radiusM * heightM;
  const ln = Math.log(1 + PI_L);
  const i1 = vMax * radiusM * ln;
  const mu = RHO_REF * cN * thickM * 2 * i1;
  const trunkDrag = mu * (nTheta / 2) * N_STATIONS;
  const betaMatrix = liaBetaMatrix(vMax, radiusM);
  const mu1 = -4 * Math.sin(Math.PI / (2 * N_STATIONS)) ** 2;
  return {
    radiusM,
    vMax,
    lengthM,
    thickM,
    heightM,
    nNeedles,
    gamma,
    tau: 1 / gamma,
    eFolds: gamma * DURATION_S,
    survival: Math.exp(-gamma * DURATION_S),
    volumeFraction: volNeedles / volCore,
    subgridRatio: lengthM / SUBGRID_YARDSTICK_M,
    trunkDrag,
    columnMass: RHO_REF * volCore,
    betaMatrix,
    omegaBend: betaMatrix * Math.abs(mu1),
  };
}

export function kelvinBand(betaMatrix: number, count = 9): { k: number; omega: number }[] {
  const rows = [];
  for (let k = 0; k < count; k += 1) {
    const mu = -4 * Math.sin((Math.PI * k) / (2 * N_STATIONS)) ** 2;
    rows.push({ k, omega: betaMatrix * Math.abs(mu) });
  }
  return rows;
}

export function liveOffset(gamma: number, w0: number, t: number): number {
  if (gamma <= 0) return w0 * t;
  return (w0 / gamma) * (1 - Math.exp(-gamma * t));
}

export function liveSpeed(gamma: number, w0: number, t: number): number {
  return w0 * Math.exp(-gamma * t);
}

export function stationAzimuth(station: number, arm: number, nTheta: number): number {
  const step = (2 * Math.PI * GOLDEN_COLLAR_STEP) / COLLAR;
  return station * step + (2 * Math.PI * arm) / nTheta;
}

/**
 * Same steel as `nTheta` radial needles on 30 stations, rewound into a
 * 3-start round-wire helix that spans the trunk. Yawed-cylinder closure,
 * the same linear law as the needles — not a Scruton wind-tunnel claim.
 * Lateral tensor is Γxx = 1 − ½ cos²β against ½ for radial needles.
 */
export function screwLayout(nTheta: number) {
  const starts = 3;
  const sinB = Math.min(1, starts / Math.max(nTheta, 1e-9));
  const cos2 = Math.max(0, 1 - sinB * sinB);
  const cosB = Math.sqrt(cos2);
  const rm = 1 + PI_L / 2;
  const nTurns = sinB >= 1 ? 0 : cosB / sinB / (2 * rm);
  const radius = coreRadiusM();
  const height = Math.PI * radius;
  return {
    starts,
    sinB,
    cosB,
    etaLat: 2 - cos2,
    etaHeave: cos2,
    chi: sinB * cosB,
    nTurns,
    betaDeg: (Math.asin(sinB) * 180) / Math.PI,
    pitchM: nTurns > 0 ? height / nTurns : Number.POSITIVE_INFINITY,
    scrutonPitchM: 10 * radius,
    midRadiusM: radius * rm,
  };
}
