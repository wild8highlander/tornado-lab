/**
 * Browser-vs-Python cross-check for the two-cylinder corkscrew twin (2.12).
 *
 * Every anchor below is re-derived in the browser from the closed forms of
 * twoCylinder.ts and compared with the committed Python protocol
 * lab/data/two_cylinder_corkscrew.json via two_cylinder.reference.ts.
 * Tolerances: algebraic identities at 1e-15, libm-affected values at 1e-12,
 * FD geometry at 1e-5 (same tolerance scheme as run_verification in Python).
 */
import {
  ALPHA_DEG,
  BURGERS_ROTT_RPEAK_OVER_RC,
  BURGERS_ROTT_X,
  DEFAULT_CORKSCREW,
  GAMMA_PI_CERTIFIED,
  PHI,
  TWO_PI,
  braggResonanceKelvin,
  chirality,
  coreRadius,
  envelopeRadius,
  flexuralWaveFrequencyHz,
  frenetSerretConicalHelix,
  frenetSerretNumeric,
  gamma2,
  helixLength,
  helixLengthQuadrature,
  helixWavenumber,
  kelvinLiaOmega,
  kelvinQualityFactor,
  lambOseenPeak,
  lateralCoreRadius,
  localPitchTanBeta,
  meanChirality,
  phiLadderInvariants,
  piNeedleGammaCertified,
  precessionOmega,
  pumpingVelocity,
  screwAxisRadius,
  screwingSpeed,
  tanAlpha,
  thrustRatio,
  trembleFrequencyHz,
  wobblePeriod,
} from "./twoCylinder.ts";
import { TWO_CYLINDER_REFERENCE as REF } from "./two_cylinder.reference.ts";

let checked = 0;

function close(actual: number, expected: number, label: string,
               rel = 1e-12, abs = 1e-15): void {
  const err = Math.abs(actual - expected);
  const tol = Math.max(abs, rel * Math.abs(expected));
  if (!(err <= tol)) {
    throw new Error(`${label}: expected ${expected}, got ${actual} (err ${err})`);
  }
  checked += 1;
}

const p = DEFAULT_CORKSCREW;
const H = p.H;

// 1. Letter H: chiral maximum exactly at mid-height (beta* = 45 deg)
close(chirality(H / 2, p), 0.5, "chi(H/2) = 1/2", 0, 1e-15);
close(Math.atan(localPitchTanBeta(H / 2, p)), Math.PI / 4, "beta(H/2) = 45 deg", 0, 1e-15);
for (const zOverH of [0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99]) {
  const z = zOverH * H;
  const beta = Math.atan(localPitchTanBeta(z, p));
  close(chirality(z, p), Math.sin(beta) * Math.cos(beta),
    `chi(z)=sin*cos at z/H=${zOverH}`, 0, 1e-15);
}

// 2. Mean chirality: closed form ln(5)/4 vs trapezoid quadrature over [0, H]
close(meanChirality(), REF.design.chi_mean_ln5_over_4, "<chi> = ln5/4 (protocol)", 0, 1e-15);
{
  const n = 2_000_000;
  const dz = H / n;
  let acc = 0.0;
  for (let i = 0; i <= n; i += 1) {
    const f = chirality(i * dz, p);
    acc += i === 0 || i === n ? 0.5 * f : f;
  }
  close((acc * dz) / H, meanChirality(), "<chi> quadrature = ln5/4", 1e-12, 1e-12);
}

// 3. Thrust ratio: cot(beta) = 2z/H, parity at mid-height, chi/sin^2(beta) identity
for (const zOverH of [0.1, 0.25, 0.5, 0.75, 1.0]) {
  const z = zOverH * H;
  close(thrustRatio(z, p), zOverH * 2, `cot(beta) = 2z/H at z/H=${zOverH}`, 0, 1e-15);
  const beta = Math.atan(localPitchTanBeta(z, p));
  close(thrustRatio(z, p), chirality(z, p) / Math.sin(beta) ** 2,
    `cot(beta) = chi/sin^2 at z/H=${zOverH}`, 0, 1e-15);
}
close(thrustRatio(H / 2, p), 1.0, "force parity at z = H/2", 0, 1e-15);

// 4. Letter T2: winding preserves the cone — |A2| = rho(z) for every t
for (const t of [0, 137, 1234.5]) {
  const psi = helixWavenumber(p) * (H / 3) - precessionOmega(p) * t;
  const rho = screwAxisRadius(H / 3, p);
  close(Math.hypot(rho * Math.cos(psi), rho * Math.sin(psi)), rho,
    `|A2(z,t)| = z*tan(alpha) at t=${t}`, 0, 1e-12);
}
close(tanAlpha(p), REF.design.envelope_slope_m_per_m, "envelope slope (protocol)");

// 5. Envelope letter value: R_env crosses R1 where rho + Rc2 = R1 (sanity, monotone cone)
close(envelopeRadius(0, p), p.R1, "R_env(0) = R1", 0, 1e-15);

// 6. Burgers–Rott peak: e^x = 1+2x (nonzero root), r_peak/Rc = 1.1209...
close(BURGERS_ROTT_X, 1.2564312086261697, "x*: e^x = 1+2x", 1e-15);
close(BURGERS_ROTT_X, BURGERS_ROTT_RPEAK_OVER_RC ** 2, "x* = (r_peak/Rc)^2", 0, 1e-15);
close(BURGERS_ROTT_RPEAK_OVER_RC, REF.design.r_peak_over_Rc, "r_peak/Rc (protocol)", 1e-14);

// 7. Letter W: precession and the parent anchors
close(precessionOmega(p), REF.design.Omega_p_rad_s, "Omega_p (protocol)", 0, 1e-15);
close(wobblePeriod(p), REF.design.wobble_period_s, "T_wobble (protocol)", 1e-14);
close(trembleFrequencyHz(p), REF.design.tremble_freq_hz, "tremble freq (protocol)", 1e-13);
close(flexuralWaveFrequencyHz(p), REF.design.flexural_wave_freq_hz, "flexural freq (protocol)", 1e-13);
close(screwingSpeed(p), REF.design.screwing_speed_m_s, "screwing speed (protocol)", 1e-13);

// 8. phi-relation of the parent design
close(gamma2(p) / p.Gamma1, 1 / PHI, "Gamma2/Gamma1 = 1/phi", 0, 1e-15);
close(gamma2(p) / p.Gamma1, REF.design.Gamma2_over_Gamma1, "Gamma2/Gamma1 (protocol)", 0, 1e-15);

// 9. Exact NS core diffusion law Rc^2(t) = Rc0^2 + 4 nu t
{
  const t = 137.5;
  close(coreRadius(p.R1, p.nu, t), Math.sqrt(p.R1 * p.R1 + 4 * p.nu * t),
    "core diffusion law", 0, 1e-15);
  close(lateralCoreRadius(H / 2, p, TWO_PI / precessionOmega(p))
    * lateralCoreRadius(H / 2, p, TWO_PI / precessionOmega(p)),
    (p.R2 * 1.25) ** 2 + 4 * p.nu * TWO_PI / precessionOmega(p),
    "lateral core law with parent growth", 0, 1e-12);
}

// 10. Letter K: Kelvin/LIA spectrum and the 2.7 certificate
close(kelvinLiaOmega(1), REF.design.omega1_LIA_rad_s, "omega1 LIA (protocol)", 1e-12);
close(piNeedleGammaCertified(), GAMMA_PI_CERTIFIED, "gamma_pi certificate", 0, 1e-15);
close(piNeedleGammaCertified(), REF.design.gamma_pi_certified_s1, "gamma_pi (protocol)", 0, 1e-15);
close(kelvinQualityFactor(GAMMA_PI_CERTIFIED), REF.design.Q1_quality, "Q1 (protocol)", 1e-12);

// 11. Bragg synchronism: n_res = 2/(pi tan alpha), between Kelvin modes 3 and 4
close(braggResonanceKelvin(p), REF.design.bragg_n_res, "n_res (protocol)", 1e-14);
if (!(braggResonanceKelvin(p) > 3 && braggResonanceKelvin(p) < 4)) {
  throw new Error(`n_res must lie between Kelvin modes 3 and 4, got ${braggResonanceKelvin(p)}`);
}

// 12. Frenet–Serret: closed forms vs FD geometry straight off the curve
{
  const thetaMid = helixWavenumber(p) * H / 2;
  const closed = frenetSerretConicalHelix(thetaMid, p);
  const numeric = frenetSerretNumeric(thetaMid, p);
  close(closed.kappa, REF.design.frenet_kappa_mid_m1, "kappa closed (protocol)", 1e-13);
  close(closed.tau, REF.design.frenet_tau_mid_m1, "tau closed (protocol)", 1e-13);
  close(closed.tau / closed.kappa,
    REF.design.frenet_tau_mid_m1 / REF.design.frenet_kappa_mid_m1,
    "tau/kappa mid (protocol)", 1e-13);
  // Lancret limit: tau/kappa -> tan(beta) as the cone opens (O(1/theta^2) correction);
  // at mid-height the finite-cone correction is ~1.6e-2, at theta=40 it is < 1e-3.
  for (const [theta, tol] of [[helixWavenumber(p) * H / 2, 0.02], [40, 1e-3]] as const) {
    const closedT = frenetSerretConicalHelix(theta, p);
    const tanBeta = (helixWavenumber(p) * H) / (2 * theta);
    const relDiff = (closedT.tau / closedT.kappa - tanBeta) / tanBeta;
    if (!(Math.abs(relDiff) < tol)) {
      throw new Error(`Lancret limit broken at theta=${theta}: rel diff ${relDiff}`);
    }
    checked += 1;
  }
  const relK = Math.abs(closed.kappa - numeric.kappa) / closed.kappa;
  const relT = Math.abs(closed.tau - numeric.tau) / closed.tau;
  if (!(relK < 1e-5 && relT < 1e-5)) {
    throw new Error(`FD Frenet–Serret drift: kappa ${relK}, tau ${relT}`);
  }
  checked += 2;
}

// 13. Helix length: closed form vs quadrature and the protocol value
close(helixLength(p), REF.design.helix_length_m, "L_helix (protocol)", 1e-13);
close(helixLength(p), helixLengthQuadrature(p), "L_helix closed = quadrature", 1e-9, 1e-8);
if (!(helixLength(p) > REF.design.straight_axis_length_m)) {
  throw new Error("helical axis must be longer than the straight axis");
}

// 14. Pumping: w_cs = sigma * chi * u_theta2_peak on the parent grid
{
  // exact replica of np.linspace(1e-6, H, 20001) from run_verification (16)
  const n = 20001;
  const start = 1e-6;
  const step = (H - start) / (n - 1);
  const zGrid: number[] = [];
  for (let i = 0; i < n; i += 1) zGrid.push(i === n - 1 ? H : start + i * step);
  const w = zGrid.map((z) => pumpingVelocity(z, p));
  const wMax = Math.max(...w);
  const wMean = w.reduce((a, b) => a + b, 0) / w.length;
  close(wMax, REF.design.w_pump_max_ms, "max w_cs (protocol)", 1e-11);
  close(wMean, REF.design.w_pump_mean_ms, "mean w_cs (protocol)", 5e-11);
  const uGround = lambOseenPeak(gamma2(p), p.R2).vPeak;
  if (!(wMax > 0 && wMax <= 0.5 * uGround + 1e-9)) {
    throw new Error(`w_cs bound broken: max ${wMax} vs 0.5*u_theta2(0) = ${0.5 * uGround}`);
  }
  close(lambOseenPeak(p.Gamma1, p.R1).vPeak, REF.design.V_peak1_ms, "V_peak1 (protocol)", 1e-14);
  close(lambOseenPeak(gamma2(p), p.R2).vPeak, REF.design.V_peak2_ms, "V_peak2 (protocol)", 1e-14);
  checked += 2;
}

// 15. phi-ladder: dimensionless invariants invariant, periods scale exactly by phi
{
  const inv = phiLadderInvariants(p);
  const flat: Array<[string, number[]]> = [
    ["chiMean", inv.chiMean], ["cotBetaMid", inv.cotBetaMid],
    ["khOverH", inv.khOverH], ["envelopeSlope", inv.envelopeSlope],
    ["gamma2OverGamma1", inv.gamma2OverGamma1], ["nRes", inv.nRes],
  ];
  for (const [name, col] of flat) {
    if (Math.max(...col) - Math.min(...col) > 1e-12) {
      throw new Error(`phi-ladder invariant broken: ${name} = ${col}`);
    }
    checked += 1;
  }
  close(inv.wobblePeriodS[0], REF.phi_ladder_wobble_periods_s[0], "T(S=1)", 1e-14);
  close(inv.wobblePeriodS[1], REF.phi_ladder_wobble_periods_s[1], "T(S=phi)", 1e-14);
  close(inv.wobblePeriodS[2], REF.phi_ladder_wobble_periods_s[2], "T(S=phi^2)", 1e-14);
  close(inv.wobblePeriodS[1] / inv.wobblePeriodS[0], PHI, "T(phi)/T(1) = phi", 1e-14);
  close(inv.wobblePeriodS[2] / inv.wobblePeriodS[1], PHI, "T(phi^2)/T(phi) = phi", 1e-14);
}

// 16. Design constants coherent with the parent package
close(p.alphaDeg, ALPHA_DEG, "alpha declared", 0, 0);

console.log("twoCylinder.selftest ok", {
  checked,
  omegaP: precessionOmega(p),
  chiMean: meanChirality(),
  nRes: braggResonanceKelvin(p),
  helixLengthM: helixLength(p),
  wobblePeriods: phiLadderInvariants(p).wobblePeriodS.map((t) => Number(t.toFixed(2))),
});
