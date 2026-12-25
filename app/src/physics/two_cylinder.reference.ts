// Reference anchors for the browser twin of lab/two_cylinder.py (2.12).
// Values are transcribed verbatim from the committed Python protocol
// lab/data/two_cylinder_corkscrew.json (17 identities, all_ok),
// produced by `python -m lab.two_cylinder` and reproduced byte-identically
// by the pipeline block `two_cylinder` (see lab/tests/test_pipeline_registry.py).
// The selftest twoCylinder.selftest.ts re-derives every anchor from the
// closed forms in twoCylinder.ts and fails if the browser formulas drift.
export const TWO_CYLINDER_REFERENCE = {
  source: "lab/data/two_cylinder_corkscrew.json",
  design: {
    k_h_rad_per_m: 0.009452136366029516,
    Omega_p_rad_s: 0.2626056561016273,
    wobble_period_s: 23.926313699610567,
    tremble_freq_hz: 0.250769929514786,
    flexural_wave_freq_hz: 0.033435990601971464,
    screwing_speed_m_s: 27.782677474419252,
    chi_max: 0.5,
    chi_mean_ln5_over_4: 0.40235947810852507,
    w_pump_max_ms: 33.725743908276556,
    w_pump_mean_ms: 26.360044566395718,
    helix_length_m: 1788.132620715344,
    straight_axis_length_m: 1218.511934262894,
    bragg_n_res: 3.6104501410374286,
    frenet_kappa_mid_m1: 0.004900918971376914,
    frenet_tau_mid_m1: 0.004978879814498923,
    Gamma2_over_Gamma1: 0.6180339887498948,
    V_peak1_ms: 83.79387850108918,
    V_peak2_ms: 82.85994394056353,
    r_peak_over_Rc: 1.1209064227785341,
    envelope_slope_m_per_m: 0.17632698070846498,
    omega1_LIA_rad_s: 1.2862070369784488,
    gamma_pi_certified_s1: 0.0013728838912813,
    Q1_quality: 936.8651239530851,
  },
  // Parent-measured wobble periods on the phi ladder (23.93 -> 38.71 -> 62.64 s):
  // the ratios of successive periods must equal phi to machine precision.
  phi_ladder_wobble_periods_s: [
    23.926313699610567,
    38.713588791462136,
    62.6399024910727,
  ],
} as const;
