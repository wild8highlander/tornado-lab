import { Console } from "./Console";
import { toggleSound } from "../scene/audio";
import { useEffect, useMemo, useRef, useState } from "react";
import { ChartLine, SceneCanvas } from "./SceneCanvas";
import type { SceneModel } from "../scene/scene";
import {
  ASPECT,
  DURATION_S,
  STORM_SPEED_MS,
  TRACK_BEARING_DEG,
  kelvinBand,
  liveOffset,
  liveSpeed,
  scalesFor,
  stationAzimuth,
} from "../physics/needles";
import {
  SCENARIO_MODES,
  VortexProfile,
  classifyModes,
  defaultModalParameters,
  modalGrowthRates,
  rayleighProfileReport,
  type ModalParameters,
  type ProfileName,
} from "../physics/vortex_core";
import { eigen, declaredFamilies, maxResidual } from "../physics/lattice_eigen";
import { localeNum, localeSci, translate, useLang, type Lang } from "../i18n";
import {
  DEFAULT_MASTER_CONTROLS,
  PHI,
  evaluateMasterEquation,
  radialProfiles,
  type MasterControls,
} from "../physics/masterEquation";
import { evaluateConjugateOperators } from "../physics/conjugateOperators";
import {
  TWO_PI,
  braggResonanceKelvin,
  chirality,
  helixLength,
  helixWavenumber,
  meanChirality,
  precessionOmega,
  pumpingVelocity,
  thrustRatio,
} from "../physics/twoCylinder";
import { CONJUGATE_OPERATOR_REFERENCE } from "../physics/conjugate_operators.reference";
import { DryFiniteVolume } from "../physics/atmosphericFv";
import { ATMOSPHERIC_FV_REFERENCE } from "../physics/atmospheric_fv.reference";

const PRESETS = [4, 8, 12, 1200] as const;

// Certified corkscrew readouts (2.12): closed forms of lab/two_cylinder.py
// recomputed by the browser twin; anchors cross-checked by twoCylinder.selftest.ts
// against lab/data/two_cylinder_corkscrew.json.
const CORK_W_PUMP_MAX = (() => {
  const n = 2001;
  const z0 = 1e-6;
  const H = 1200.0;
  let wMax = 0.0;
  for (let i = 0; i < n; i += 1) {
    const z = i === n - 1 ? H : z0 + ((H - z0) * i) / (n - 1);
    wMax = Math.max(wMax, pumpingVelocity(z));
  }
  return wMax;
})();

function StationMark({ n, aria }: { n: number; aria: string }) {
  const drawn = Math.min(n, 16);
  const ticks = [];
  for (let arm = 0; arm < drawn; arm += 1) {
    const theta = stationAzimuth(0, arm, drawn);
    ticks.push(
      <line
        key={arm}
        x1={50 + Math.cos(theta) * 26}
        y1={50 + Math.sin(theta) * 26}
        x2={50 + Math.cos(theta) * 38}
        y2={50 + Math.sin(theta) * 38}
        stroke="var(--copper)"
        strokeWidth="1.6"
      />,
    );
  }
  return (
    <svg viewBox="0 0 100 100" className="mark" role="img" aria-label={aria}>
      <circle cx="50" cy="50" r="26" fill="none" stroke="var(--line)" strokeWidth="1.5" />
      <circle cx="50" cy="50" r="8" fill="none" stroke="var(--fg)" strokeWidth="1" />
      {ticks}
    </svg>
  );
}

function LangSwitch({ lang, set }: { lang: Lang; set: (l: Lang) => void }) {
  return (
    <div className="lang-switch" role="group" aria-label={translate(lang, "ariaLangSwitch")}>
      {(["ru", "en"] as const).map((l) => (
        <button
          key={l}
          className={`btn ${lang === l ? "active" : ""}`}
          onClick={() => set(l)}
          aria-pressed={lang === l}
        >
          {l === "ru" ? "RU" : "EN"}
        </button>
      ))}
    </div>
  );
}

export function LabApp({ modelRef }: { modelRef: React.RefObject<SceneModel> }) {
  const [lang, setLang] = useLang();
  const [sound, setSound] = useState(false);
  const t = (key: string, params?: Record<string, string | number>) => translate(lang, key, params);
  const num = (v: number, d = 2) => localeNum(lang, v, d);
  const sci = (v: number) => localeSci(lang, v);
  const masterCopy = lang === "ru" ? {
    kicker: "МАСТЕР-УРАВНЕНИЕ · КОНИЧЕСКАЯ SI-ПРОЕКЦИЯ",
    subtitle: "r_c(z) · циклострофическое Δp · пылевое облако и подъём",
    swirl: "u_max у земли",
    cone: "Раскрытие конуса α",
    inflow: "Приток бокового цилиндра",
    cylinder: "Боковой цилиндр S_cyl",
    theta: "Угол Родрига θ",
    gain: "Сила гири g",
    macro: "Макро-закрутка игл",
    reynolds: "Число Рейнольдса Re",
    debris: "Загрузка пылью C_dust",
    circulation: "Сохранять циркуляцию Γ(z) = const",
    coreTop: "r_c наверху",
    coreThinned: "r_c у земли (утонч.)",
    vorticity: "ζ(0) точная",
    pressure: "Δp(0)",
    viscosity: "ν_eff / ν_base",
    funnelGround: "R_funnel(0)",
    funnelTop: "R_funnel(верх)",
    lift: "F_lift max",
    coneAngle: "α_eff",
    twist: "поворот Родрига",
    chartTheta: "u_θ(r) при 0.3 z_top",
    chartDust: "C_dust(r) при 0.3 z_top",
    chartPressure: "Δp(r) при 0.3 z_top",
    chartLift: "F_lift(r) при 0.3 z_top",
    caveat: "Точный браузерный перенос конической SI-подсистемы master_lab. Это не расчёт конечных объёмов (в atmospheric_fv.py пять консервативных переменных, без отдельного уравнения водяного пара), не двусторонняя связанная модель и не прогноз. Радиус конденсации — аналитическая зависимость от Δp_LCL = 850 Па, а не закон влаги. ζ(0) = 2√e·u_max/r_c; устаревшая формула 2·u_max/r_c оставлена только для сравнения. Сопряжённые операторы S_cyl, S_pierce и δu = ∇×A считаются в браузере односторонней последовательностью от общего конического состояния; обратной связи в решатель нет.",
    provenance: "Эталон: Python master_lab → export_app_reference.py (440 значений) и export_conjugate_reference.py (135 значений).",
    conjKicker: "СОПРЯЖЁННЫЕ ОПЕРАТОРЫ · C",
    conjSubtitle: "S_pierce + S_cyl → невязка и противоток; δu = ∇×A на 24³",
    conjCylRms: "S_cyl ускорение RMS",
    conjSwirl: "среднее число закрутки",
    conjCounterflow: "доля противотока",
    conjDowndraft: "макс. нисходящий поток",
    conjUpdraft: "макс. восходящий поток",
    conjHelicity: "средняя |спиральность|",
    conjCyclo: "невязка циклострофики",
    conjNeedleDiv: "‖∇·δu‖ / ‖∇δu‖",
    conjNeedleOmega: "ω_rms игл",
    conjNeedleSpeed: "max |δu| игл",
    conjCaveat: "Односторонняя оценка операторов из master_lab, а не совместное решение: S_cyl и S_pierce не меняют состояние решателя, δu = ∇×A бездивергентно по построению на 24³. Сайты игл — зафиксированная выборка Python default_rng(42); браузер считает сумму векторного потенциала и ротор на этих сайтах.",
    fvKicker: "АТМОСФЕРНЫЙ FV · БРАУЗЕРНЫЙ РЕШАТЕЛЬ (СУХОЙ)",
    fvSubtitle: "8³ закрытый ящик · Русанова поток · RK2 · Python-эталон",
    fvReset: "Сбросить и рассчитать начальное состояние",
    fvStep: "Шаг RK2",
    fvMass: "масса",
    fvSpeed: "max |u|",
    fvDiv: "‖∇·u‖_rms",
    fvEnergy: "полная энергия",
    fvEnstrophy: "энстрофия",
    fvTemp: "ΔT_rms",
    fvDt: "dt",
    fvTime: "время",
    fvCfl: "CFL",
    fvWebgpu: "WebGPU",
    fvCaveat: "Порт сухого пятикомпонентного ядра atmospheric_fv.py на TypeScript (Float64Array): периодические боковые стороны, движущаяся верхняя крышка, изотермическая гидростатика, LES выключен, без зондирования и влаги. Вычисления идут на CPU; WebGPU-бэкенд ещё не написан. Это не прогноз и не двусторонняя модель. Начальное возмущение — аналитический тест, а не φ-seed.",
    fvProvenance: "Эталон: Python atmospheric_fv → export_atmospheric_fv_reference.py (initial + 2 шага + 50 значений conservative state).",
  } : {
    kicker: "MASTER EQUATION · CONICAL SI PROJECTION",
    subtitle: "r_c(z) · cyclostrophic Δp · dust cloud and lift",
    swirl: "Ground u_max",
    cone: "Cone opening α",
    inflow: "Lateral-cylinder inflow",
    cylinder: "Lateral cylinder S_cyl",
    theta: "Rodrigues angle θ",
    gain: "Gyre gain g",
    macro: "Macro needle twist",
    reynolds: "Reynolds number Re",
    debris: "Dust loading C_dust",
    circulation: "Conserve circulation Γ(z) = const",
    coreTop: "r_c aloft",
    coreThinned: "r_c at ground (thinned)",
    vorticity: "Exact ζ(0)",
    pressure: "Δp(0)",
    viscosity: "ν_eff / ν_base",
    funnelGround: "R_funnel(0)",
    funnelTop: "R_funnel(top)",
    lift: "F_lift max",
    coneAngle: "α_eff",
    twist: "Rodrigues twist",
    chartTheta: "u_θ(r) at 0.3 z_top",
    chartDust: "C_dust(r) at 0.3 z_top",
    chartPressure: "Δp(r) at 0.3 z_top",
    chartLift: "F_lift(r) at 0.3 z_top",
    caveat: "Exact browser port of the conical SI master_lab subsystem. It is not a finite-volume solve (atmospheric_fv.py uses five conservative variables and has no separate water-vapour equation), not a two-way coupled model and not a forecast. The condensation radius is an analytic function of Δp_LCL = 850 Pa, not a moisture law. ζ(0) = 2√e·u_max/r_c; the legacy 2·u_max/r_c formula is kept only for comparison and tests. The conjugate operators S_cyl, S_pierce and δu = ∇×A are evaluated in the browser as a one-way sequence from the shared conical state; nothing feeds back into a solver.",
    provenance: "Reference: Python master_lab → export_app_reference.py (440 values) and export_conjugate_reference.py (135 values).",
    conjKicker: "CONJUGATE OPERATORS · C",
    conjSubtitle: "S_pierce + S_cyl → residual and counter-flow; δu = ∇×A on 24³",
    conjCylRms: "S_cyl acceleration RMS",
    conjSwirl: "mean swirl ratio",
    conjCounterflow: "counter-flow fraction",
    conjDowndraft: "max downdraft",
    conjUpdraft: "max updraft",
    conjHelicity: "mean |helicity|",
    conjCyclo: "cyclostrophic residual",
    conjNeedleDiv: "‖∇·δu‖ / ‖∇δu‖",
    conjNeedleOmega: "needle ω_rms",
    conjNeedleSpeed: "needle max |δu|",
    conjCaveat: "One-way evaluation of master_lab operators, not a jointly solved model: S_cyl and S_pierce do not change the solver state, and δu = ∇×A is divergence-free by construction on 24³. Needle sites are the committed Python default_rng(42) sample; the browser evaluates the vector-potential sum and curl on those sites.",
    fvKicker: "ATMOSPHERIC FV · BROWSER SOLVER (DRY)",
    fvSubtitle: "8³ closed box · Rusanov flux · RK2 · Python reference",
    fvReset: "Reset and compute initial state",
    fvStep: "RK2 step",
    fvMass: "mass",
    fvSpeed: "max |u|",
    fvDiv: "‖∇·u‖_rms",
    fvEnergy: "total energy",
    fvEnstrophy: "enstrophy",
    fvTemp: "ΔT_rms",
    fvDt: "dt",
    fvTime: "time",
    fvCfl: "CFL",
    fvWebgpu: "WebGPU",
    fvCaveat: "Port of the dry five-component atmospheric_fv.py core to TypeScript (Float64Array): periodic horizontal sides, moving top wall, isothermal hydrostatic background, LES disabled, no moisture or terrain. Runs on the CPU; a WebGPU backend is not written yet. Not a forecast and not a two-way model. The initial perturbation is an analytic test, not a φ-seed.",
    fvProvenance: "Reference: Python atmospheric_fv → export_atmospheric_fv_reference.py (initial + 2 steps + 50 conservative-state samples).",
  };

  const [nTheta, setNTheta] = useState(4);
  const [cN, setCN] = useState(1);
  const [w0, setW0] = useState(3);
  const [showSteel, setShowSteel] = useState(true);
  const [radar, setRadar] = useState(false);
  const [rain, setRain] = useState(true);
  const [playing, setPlaying] = useState(false);
  const [timeScale, setTimeScale] = useState(60);
  const [time, setTime] = useState(0);

  const [profileName, setProfileName] = useState<ProfileName>("lamb_oseen");
  const [modal, setModal] = useState<ModalParameters>(() => ({
    ...defaultModalParameters(),
    baseGrowth: 0.16,
    viscosity: 0.012,
    needleDamping: 0.12,
  }));

  const timeRef = useRef(0);
  const [ruler, setRuler] = useState(0);
  const [masterControls, setMasterControls] = useState<MasterControls>(() => ({ ...DEFAULT_MASTER_CONTROLS }));
  const masterState = useMemo(() => evaluateMasterEquation(masterControls), [masterControls]);
  const profiles = useMemo(() => radialProfiles(masterControls, 0.3), [masterControls]);
  const conjugate = useMemo(
    () => evaluateConjugateOperators(masterControls, CONJUGATE_OPERATOR_REFERENCE.cases[0].needle.sites),
    [masterControls],
  );

  const [fvDiag, setFvDiag] = useState<Record<string, number> | null>(null);
  const fvRef = useRef<DryFiniteVolume | null>(null);
  const webgpuAvailable = typeof navigator !== "undefined" && "gpu" in navigator;
  const resetFv = () => {
    const cfg = ATMOSPHERIC_FV_REFERENCE.config;
    const sim = new DryFiniteVolume({
      nx: cfg.nx as number, ny: cfg.ny as number, nz: cfg.nz as number,
      lxM: cfg.lx_m as number, lyM: cfg.ly_m as number, lzM: cfg.lz_m as number,
      pSurfacePa: cfg.p_surface_pa as number, temperatureK: cfg.temperature_k as number,
      gasConstantJKgK: cfg.gas_constant_j_kg_k as number, gamma: cfg.gamma as number,
      gravityMS2: cfg.gravity_m_s2 as number,
      dynamicViscosityPaS: cfg.dynamic_viscosity_pa_s as number,
      prandtl: cfg.prandtl as number,
      lesEnabled: cfg.les_enabled as boolean,
      smagorinskyCs: cfg.smagorinsky_cs as number,
      turbulentPrandtl: cfg.turbulent_prandtl as number,
      rotation: cfg.rotation as boolean,
      coriolisFS1: cfg.coriolis_f_s1 as number,
      rossby: cfg.rossby as number,
      cflTarget: cfg.cfl_target as number,
      topWallVelocityMs: cfg.top_wall_velocity_ms as number,
    });
    sim.setAnalyticState(ATMOSPHERIC_FV_REFERENCE.perturbation.u_ms, ATMOSPHERIC_FV_REFERENCE.perturbation.p_pa);
    fvRef.current = sim;
    setFvDiag(sim.diagnostics() as unknown as Record<string, number>);
  };
  const stepFv = () => {
    if (!fvRef.current) resetFv();
    const sim = fvRef.current!;
    const dt = sim.stableDt();
    sim.stepOnce(dt);
    setFvDiag(sim.diagnostics() as unknown as Record<string, number>);
  };

  const setParam = (key: string, value: number) => {
    const cur = masterControls as unknown as Record<string, unknown>;
    if (typeof cur[key] !== "number" || !Number.isFinite(value)) return "нет такого числового параметра или значения (params)";
    const next = { ...masterControls, [key]: value } as MasterControls;
    try { evaluateMasterEquation(next); } catch (err) { return String(err); }
    setMasterControls(next);
    return `${key} = ${value}`;
  };

  const scales = useMemo(() => scalesFor(nTheta, cN), [nTheta, cN]);
  const certified = nTheta === 4 && Math.abs(cN - 1) < 1e-9;
  const band = useMemo(() => kelvinBand(scales.betaMatrix), [scales.betaMatrix]);
  const settled = scales.eFolds > 40;
  const factorLabel = settled ? "→ 0" : `×${num(1 / scales.survival, 1)}`;
  const survivalLabel = settled ? "0" : num(scales.survival * 100, 2);

  // ---- section 2.8 diagnostics (browser twin of the Python protocol) ----
  const radii = useMemo(() => Array.from({ length: 240 }, (_, i) => 0.02 + (4.98 * i) / 239), []);
  const profile = useMemo(() => new VortexProfile(profileName), [profileName]);
  const rayleighSeries = useMemo(() => {
    const phi = profile.rayleighDiscriminant(radii);
    return [{ points: radii.map((r, i) => [r, phi[i]]) as [number, number][], color: "#c98a4b" }];
  }, [profile, radii]);
  const rayleighReport = useMemo(() => rayleighProfileReport(profile, radii), [profile, radii]);
  const modalRates = useMemo(() => modalGrowthRates(SCENARIO_MODES, modal), [modal]);
  const modalClass = useMemo(() => classifyModes(modalRates), [modalRates]);
  const modalMax = Math.max(...modalRates.values());

  // ---- section 2.10 (committed lattice-eigen protocol) ----
  const fams = useMemo(() => declaredFamilies(), []);
  const torn = eigen.tornado_spectrum;
  const resid = maxResidual(torn);

  // scene model sync
  useEffect(() => {
    modelRef.current = {
      time: timeRef.current,
      nTheta,
      cN,
      w0,
      gamma: scales.gamma,
      showSteel,
      radar,
      rain,
      playing,
      quality: "high",
      masterControls,
    };
  }, [modelRef, nTheta, cN, w0, scales.gamma, showSteel, radar, rain, playing, time, masterControls]);

  useEffect(() => {
    if (!playing) return;
    let raf = 0;
    let last = performance.now();
    let lastUi = 0;
    const step = (now: number) => {
      const dt = Math.min(0.05, (now - last) / 1000);
      last = now;
      timeRef.current = Math.min(DURATION_S, timeRef.current + dt * timeScale);
      modelRef.current.time = timeRef.current;
      if (timeRef.current >= DURATION_S) {
        setPlaying(false);
        setTime(DURATION_S);
        setRuler(DURATION_S);
        return;
      }
      if (now - lastUi > 100) {
        lastUi = now;
        setTime(timeRef.current);
        setRuler(timeRef.current);
      }
      raf = requestAnimationFrame(step);
    };
    raf = requestAnimationFrame(step);
    return () => cancelAnimationFrame(raf);
  }, [playing, timeScale, modelRef]);

  const scrub = (next: number) => {
    timeRef.current = next;
    modelRef.current.time = next;
    setTime(next);
    setRuler(next);
  };

  const liveM = liveOffset(scales.gamma, w0, time);
  const ghostM = w0 * time;
  const speedNow = liveSpeed(scales.gamma, w0, time);

  return (
    <div className="app">
      <header>
        <div>
          <p className="kicker">{t("kicker")}</p>
          <h1>{t("title")}</h1>
          <p className="lede">{t("lede")}</p>
        </div>
        <div className="header-actions">
          <button className="btn" onClick={() => document.body.classList.toggle("cinema")}>
            {lang === "ru" ? "Режим кино" : "Cinema mode"}
          </button>
          <button className={`btn ${sound ? "active" : ""}`} aria-pressed={sound} onClick={() => setSound(toggleSound())}>
            {lang === "ru" ? "Звук бури" : "Storm sound"}
          </button>
          <LangSwitch lang={lang} set={setLang} />
          <a className="btn primary" href="../../lab/docs/overview.md" target="_blank" rel="noreferrer">
            {t("report")}
          </a>
        </div>
      </header>

      <main>
        <section className="stage">
          <div className="canvas-wrap">
            <SceneCanvas modelRef={modelRef} />
            <Console params={masterControls} setParam={setParam} />
            <div className="hud">
              <span className="chip">{t("hudTrack", { deg: num(TRACK_BEARING_DEG, 1) })}</span>
              <span className="chip">{t("hudMeters")}</span>
              {radar && <span className="chip warn">{t("hudRadar")}</span>}
            </div>
            <div className="timeline">
              <button className="btn" onClick={() => setPlaying((v) => !v)}>
                {playing ? t("pause") : t("play")}
              </button>
              <button className="btn" onClick={() => { setPlaying(false); scrub(0); }}>{t("reset")}</button>
              <button className="btn" onClick={() => { setPlaying(false); scrub(DURATION_S); }}>{t("endOfEvent")}</button>
              {[30, 60, 180].map((s) => (
                <button key={s} className={`btn ${timeScale === s ? "active" : ""}`} onClick={() => setTimeScale(s)}>
                  ×{s}
                </button>
              ))}
              <input
                type="range"
                min={0}
                max={DURATION_S}
                step={1}
                value={ruler}
                onChange={(e) => { setPlaying(false); scrub(Number(e.target.value)); }}
                aria-label={t("timeLabel")}
              />
              <span className="time-label">
                {num(time / 60, 1)} / {num(DURATION_S / 60, 0)} {t("minutes")}
              </span>
            </div>
          </div>

          <div className="controls">
            <div className="row">
              {PRESETS.map((p) => (
                <button key={p} className={`btn ${nTheta === p ? "active" : ""}`} onClick={() => setNTheta(p)}>
                  {p === 1200 ? t("steel1200") : t("perTier", { n: p })}
                </button>
              ))}
              <button className={`btn ${showSteel ? "active" : ""}`} onClick={() => setShowSteel((v) => !v)}>
                {showSteel ? t("steelShown") : t("steelHidden")}
              </button>
              <button className={`btn ${radar ? "active" : ""}`} onClick={() => setRadar((v) => !v)}>
                {radar ? t("labView") : t("radarView")}
              </button>
              <button className={`btn ${rain ? "active" : ""}`} onClick={() => setRain((v) => !v)}>
                {rain ? t("rainOn") : t("rainOff")}
              </button>
            </div>
            <label className="slider">
              <span>{t("dragCoeff", { v: num(cN, 1) })}</span>
              <input type="range" min={0.2} max={2} step={0.1} value={cN}
                onChange={(e) => setCN(Number(e.target.value))} />
            </label>
            <label className="slider">
              <span>{t("drift0", { v: num(w0, 1) })}</span>
              <input type="range" min={0.5} max={8} step={0.5} value={w0}
                onChange={(e) => setW0(Number(e.target.value))} />
            </label>
          </div>
          <div className="controls master-controls">
            <div className="master-heading">
              <div><p className="panel-kicker">{masterCopy.kicker}</p><p className="panel-sub">{masterCopy.subtitle}</p></div>
              <span className="chip">φ = {PHI.toFixed(3)}</span>
            </div>
            <label className="slider"><span>{masterCopy.swirl} · {masterControls.uMaxRefMs.toFixed(0)} m/s</span>
              <input type="range" min={5} max={40} step={1} value={masterControls.uMaxRefMs} onChange={(e) => setMasterControls({ ...masterControls, uMaxRefMs: Number(e.target.value) })} />
            </label>
            <label className="slider"><span>{masterCopy.cone} · {masterControls.alphaC.toFixed(3)}</span>
              <input type="range" min={0.02} max={0.16} step={0.005} value={masterControls.alphaC} onChange={(e) => setMasterControls({ ...masterControls, alphaC: Number(e.target.value) })} />
            </label>
            <label className="slider"><span>{masterCopy.inflow} · {masterControls.uInflowMs.toFixed(0)} m/s</span>
              <input type="range" min={0} max={30} step={1} value={masterControls.uInflowMs} onChange={(e) => setMasterControls({ ...masterControls, uInflowMs: Number(e.target.value) })} />
            </label>
            <label className="slider"><span>{masterCopy.theta} · {(masterControls.thetaRad * 180 / Math.PI).toFixed(2)}°</span>
              <input type="range" min={0} max={12} step={0.05} value={masterControls.thetaRad * 180 / Math.PI} onChange={(e) => setMasterControls({ ...masterControls, thetaRad: Number(e.target.value) * Math.PI / 180 })} />
            </label>
            <label className="slider"><span>{masterCopy.gain} · {masterControls.gain.toFixed(2)}</span>
              <input type="range" min={0} max={1} step={0.01} value={masterControls.gain} onChange={(e) => setMasterControls({ ...masterControls, gain: Number(e.target.value) })} />
            </label>
            <label className="slider"><span>{masterCopy.macro} · {(masterControls.needleTwistMacroRad * 180 / Math.PI).toFixed(2)}°</span>
              <input type="range" min={1.5} max={12} step={0.05} value={masterControls.needleTwistMacroRad * 180 / Math.PI} onChange={(e) => setMasterControls({ ...masterControls, needleTwistMacroRad: Number(e.target.value) * Math.PI / 180 })} />
            </label>
            <label className="slider"><span>{masterCopy.reynolds} · {masterControls.reynolds.toFixed(0)}</span>
              <input type="range" min={100} max={1600} step={25} value={masterControls.reynolds} onChange={(e) => setMasterControls({ ...masterControls, reynolds: Number(e.target.value) })} />
            </label>
            <label className="slider"><span>{masterCopy.debris} · {masterControls.dustLoadingScale.toFixed(2)}</span>
              <input type="range" min={0} max={0.8} step={0.01} value={masterControls.dustLoadingScale} onChange={(e) => setMasterControls({ ...masterControls, dustLoadingScale: Number(e.target.value) })} />
            </label>
            <label className="checkline"><input type="checkbox" checked={masterControls.cylEnabled} onChange={(e) => setMasterControls({ ...masterControls, cylEnabled: e.target.checked })} /> {masterCopy.cylinder}</label>
            <label className="checkline"><input type="checkbox" checked={masterControls.conserveCirculation} onChange={(e) => setMasterControls({ ...masterControls, conserveCirculation: e.target.checked })} /> {masterCopy.circulation}</label>
            <div className="master-metrics">
              <span>{masterCopy.coreTop} <b>{masterState.coreRadiusTopM.toFixed(1)} m</b></span>
              <span>{masterCopy.coreThinned} <b>{masterState.coreRadiusGroundThinnedM.toFixed(2)} m</b></span>
              <span>{masterCopy.coneAngle} <b>{masterState.effectiveConeAlpha.toFixed(3)} · {masterState.coneAngleEffDeg.toFixed(2)}°</b></span>
              <span>u_θ(top) <b>{masterState.peakTangentialTopMs.toFixed(2)} m/s</b></span>
              <span>{masterCopy.vorticity} <b>{masterState.axisVorticityGroundS.toFixed(3)} s⁻¹</b></span>
              <span>{masterCopy.twist} <b>{masterState.twistRatio.toFixed(4)}</b></span>
              <span>{masterCopy.pressure} <b>{(masterState.pressureDeficitAxisPa / 1000).toFixed(2)} kPa</b></span>
              <span>{masterCopy.funnelGround} <b>{masterState.funnelRadiusGroundM.toFixed(2)} m</b></span>
              <span>{masterCopy.funnelTop} <b>{masterState.funnelRadiusTopM.toFixed(2)} m</b></span>
              <span>{masterCopy.viscosity} <b>{masterState.effectiveViscosityRatio.toFixed(3)}×</b></span>
              <span>{masterCopy.lift} <b>{masterState.liftAccelerationPeakMs2.toFixed(3)} m/s²</b></span>
            </div>
            <p className="note">{masterCopy.caveat}</p>
            <p className="note">{masterCopy.provenance}</p>
          </div>
        </section>

        <aside className="panels">
          <article className="panel">
            <p className="panel-kicker">{t("stabilizerKicker")}</p>
            <div className="panel-head">
              <p className="big">{factorLabel}</p>
              <StationMark n={nTheta} aria={t("ariaNeedleScheme")} />
            </div>
            <p className="note">{t("stabilizerNote", { pct: survivalLabel })}</p>
            <dl className="grid2">
              <div><dt>{t("gammaNeedles")}</dt><dd>{sci(scales.gamma)} с⁻¹</dd></div>
              <div><dt>{t("tau")}</dt><dd>{num(1 / scales.gamma / 60, 1)} {t("minutes")}</dd></div>
              <div><dt>{t("needles")}</dt><dd>{scales.nNeedles.toLocaleString(lang === "ru" ? "ru-RU" : "en-US")}</dd></div>
              <div><dt>{t("aspect")}</dt><dd>{ASPECT}</dd></div>
              <div><dt>{t("driftLive")}</dt><dd>{num(liveM, 0)} м</dd></div>
              <div><dt>{t("driftGhost")}</dt><dd>{num(ghostM, 0)} м</dd></div>
              <div><dt>{t("speedLive")}</dt><dd>{num(speedNow, 2)} м/с</dd></div>
              <div><dt>{t("speedGhost")}</dt><dd>{num(w0, 2)} м/с</dd></div>
            </dl>
            <p className={certified ? "badge ok" : "badge"}>{certified ? t("certOk") : t("certOther")}</p>
          </article>

          <article className="panel">
            <p className="panel-kicker">{t("coreKicker")}</p>
            <div className="row">
              {(["rankine", "lamb_oseen"] as const).map((p) => (
                <button key={p} className={`btn ${profileName === p ? "active" : ""}`} onClick={() => setProfileName(p)}>
                  {p === "rankine" ? t("rankine") : t("lambOseen")}
                </button>
              ))}
            </div>
            <ChartLine series={rayleighSeries} height={110} />
            <p className="note">
              {t("rayleighNote", {
                phi: rayleighReport.minRayleighDiscriminant.toExponential(2),
                verdict: rayleighReport.axisymmetricSignTest === "no-negative-region-detected"
                  ? t("rayleighOk") : t("rayleighBad"),
              })}
            </p>
            <table className="modal-table">
              <thead>
                <tr><th>{t("colM")}</th><th>{t("colSigma")}</th><th>{t("colClass")}</th></tr>
              </thead>
              <tbody>
                {SCENARIO_MODES.map((m) => (
                  <tr key={m}>
                    <td>{m}</td>
                    <td className="tabular">{modalRates.get(m)!.toFixed(3)}</td>
                    <td>
                      {modalClass.get(m) === "growing" ? t("growing")
                        : modalClass.get(m) === "decaying" ? t("decaying") : t("neutral")}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
            <div className="sliders-mini">
              <label>
                {t("g0")} · <b>{modal.baseGrowth.toFixed(2)}</b>
                <input type="range" min={-0.2} max={0.4} step={0.01} value={modal.baseGrowth}
                  onChange={(e) => setModal({ ...modal, baseGrowth: Number(e.target.value) })} />
              </label>
              <label>
                {t("nu")} · <b>{modal.viscosity.toFixed(3)}</b>
                <input type="range" min={0} max={0.05} step={0.001} value={modal.viscosity}
                  onChange={(e) => setModal({ ...modal, viscosity: Number(e.target.value) })} />
              </label>
              <label>
                {t("needleDamping")} · <b>{modal.needleDamping.toFixed(2)}</b>
                <input type="range" min={0} max={0.3} step={0.01} value={modal.needleDamping}
                  onChange={(e) => setModal({ ...modal, needleDamping: Number(e.target.value) })} />
              </label>
            </div>
            <p className={modalMax <= 0 ? "badge ok" : "badge warn"}>
              {t("modalBadge", {
                max: modalMax.toFixed(3),
                verdict: modalMax <= 0 ? t("modalBadgeAllDecay") : t("modalBadgeGrowing"),
              })}
            </p>
          </article>

          <article className="panel">
            <p className="panel-kicker">{t("eigenKicker")}</p>
            <p className="panel-sub">{t("eigenTitle")}</p>
            <p className="note">
              {t("eigenNote", {
                abscissa: localeSci(lang, torn.growth_rate_max_s1),
                grid: eigen.grid.join("×"),
                control: localeSci(lang, eigen.control_resting.growth_rate_max_s1),
              })}
            </p>
            <table className="modal-table">
              <thead>
                <tr>
                  <th>{t("eigenColFamily")}</th>
                  <th>{t("eigenColLattice")}</th>
                  <th>{t("eigenColClosure")}</th>
                  <th>{t("eigenColVerdict")}</th>
                </tr>
              </thead>
              <tbody>
                {fams.map((f) => (
                  <tr key={f.m}>
                    <td>{f.m}</td>
                    <td className="tabular">{f.lattice === null ? "—" : f.lattice.toExponential(2)}</td>
                    <td className="tabular">{f.closure === null ? "—" : f.closure.toFixed(3)}</td>
                    <td>
                      {f.verdict === "both-growing" ? t("verdictBothGrowing")
                        : f.verdict === "both-decaying" ? t("verdictBothDecaying")
                        : f.verdict === "mismatch" ? t("verdictMismatch") : t("verdictUndecided")}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
            <p className="note">
              {t("eigenConfront", {
                agree: eigen.closure_confrontation.sign_agreements,
                decided: eigen.closure_confrontation.decided,
              })}
            </p>
            <p className={eigen.closure_confrontation.sign_agreements === eigen.closure_confrontation.decided ? "badge ok" : "badge"}>
              {t("eigenBadge", {
                nnz: torn.matrix_nnz.toLocaleString(lang === "ru" ? "ru-RU" : "en-US"),
                resid: resid > 0 ? resid.toExponential(1) : "—",
              })}
            </p>
          </article>

          <article className="panel">
            <p className="panel-kicker">{t("kelvinKicker")}</p>
            <ChartLine
              series={[{ points: band.map((b) => [b.k, b.omega]) as [number, number][], color: "#c98a4b" }]}
              height={100}
            />
            <p className="note">
              {t("kelvinNote", { omega: num(scales.omegaBend, 2) })}
            </p>
          </article>

          <article className="panel">
            <p className="panel-kicker">{masterCopy.conjKicker}</p>
            <p className="panel-sub">{masterCopy.conjSubtitle}</p>
            <dl className="grid2">
              <div><dt>{masterCopy.conjCylRms}</dt><dd>{num(conjugate.metrics.cyl_coupling_accel_rms, 3)} m/s²</dd></div>
              <div><dt>{masterCopy.conjSwirl}</dt><dd>{num(conjugate.metrics.swirl_ratio_mean, 3)}</dd></div>
              <div><dt>{masterCopy.conjCounterflow}</dt><dd>{num(conjugate.metrics.counterflow_area_fraction * 100, 2)} %</dd></div>
              <div><dt>{masterCopy.conjDowndraft}</dt><dd>{num(conjugate.metrics.max_downdraft_ms, 2)} m/s</dd></div>
              <div><dt>{masterCopy.conjUpdraft}</dt><dd>{num(conjugate.metrics.max_updraft_ms, 2)} m/s</dd></div>
              <div><dt>{masterCopy.conjHelicity}</dt><dd>{num(conjugate.metrics.mean_abs_helicity, 3)} s⁻²</dd></div>
              <div><dt>{masterCopy.conjCyclo}</dt><dd>{sci(conjugate.metrics.cyclostrophic_residual_pa_per_m)} Pa/m</dd></div>
              <div><dt>{masterCopy.conjNeedleDiv}</dt><dd>{sci(conjugate.needle.div_to_grad_ratio)}</dd></div>
              <div><dt>{masterCopy.conjNeedleOmega}</dt><dd>{num(conjugate.needle.omega_rms, 4)} s⁻¹</dd></div>
              <div><dt>{masterCopy.conjNeedleSpeed}</dt><dd>{num(conjugate.needle.max_speed_ms, 2)} m/s</dd></div>
            </dl>
            <p className="note">{masterCopy.conjCaveat}</p>
          </article>

          <article className="panel">
            <p className="panel-kicker">{masterCopy.fvKicker}</p>
            <p className="panel-sub">{masterCopy.fvSubtitle}</p>
            <div style={{ display: "flex", gap: 8, flexWrap: "wrap", marginBottom: 8 }}>
              <button className="btn" onClick={resetFv}>{masterCopy.fvReset}</button>
              <button className="btn" onClick={stepFv}>{masterCopy.fvStep}</button>
            </div>
            <dl className="grid2">
              <div><dt>{masterCopy.fvMass}</dt><dd>{fvDiag ? sci(fvDiag.mass_kg) : "—"} kg</dd></div>
              <div><dt>{masterCopy.fvSpeed}</dt><dd>{fvDiag ? num(fvDiag.speed_max_ms, 3) : "—"} m/s</dd></div>
              <div><dt>{masterCopy.fvDiv}</dt><dd>{fvDiag ? sci(fvDiag.divergence_rms) : "—"} s⁻¹</dd></div>
              <div><dt>{masterCopy.fvEnergy}</dt><dd>{fvDiag ? num(fvDiag.total_energy_j_kg, 2) : "—"} J/kg</dd></div>
              <div><dt>{masterCopy.fvEnstrophy}</dt><dd>{fvDiag ? num(fvDiag.enstrophy, 3) : "—"}</dd></div>
              <div><dt>{masterCopy.fvTemp}</dt><dd>{fvDiag ? num(fvDiag.temperature_anomaly_rms_k, 3) : "—"} K</dd></div>
              <div><dt>{masterCopy.fvDt}</dt><dd>{num(ATMOSPHERIC_FV_REFERENCE.dt_s, 4)} s (reference)</dd></div>
              <div><dt>{masterCopy.fvTime}</dt><dd>{fvDiag ? num(fvDiag.time_s, 4) : "—"} s</dd></div>
              <div><dt>{masterCopy.fvCfl}</dt><dd>{fvDiag ? num(fvDiag.cfl_estimate, 3) : "—"}</dd></div>
              <div><dt>{masterCopy.fvWebgpu}</dt><dd>{webgpuAvailable ? "detected" : "not detected"}</dd></div>
            </dl>
            <p className="note">{masterCopy.fvCaveat}</p>
            <p className="note">{masterCopy.fvProvenance}</p>
          </article>

          <article className="panel">
            <p className="panel-kicker">MASTER EQUATION · SECTIONS</p>
            <p className="panel-sub">{masterCopy.chartTheta}</p>
            <ChartLine series={[{ points: profiles.r.map((r, i) => [r, profiles.uTheta[i]] as [number, number]), color: "#c98a4b" }]} height={86} />
            <p className="panel-sub">{masterCopy.chartDust}</p>
            <ChartLine series={[{ points: profiles.r.map((r, i) => [r, profiles.cDust[i]] as [number, number]), color: "#8a9a6a" }]} height={86} />
            <p className="panel-sub">{masterCopy.chartPressure}</p>
            <ChartLine series={[{ points: profiles.r.map((r, i) => [r, profiles.deltaP[i]] as [number, number]), color: "#9aa3ad" }]} height={86} />
            <p className="panel-sub">{masterCopy.chartLift}</p>
            <ChartLine series={[{ points: profiles.r.map((r, i) => [r, profiles.lift[i]] as [number, number]), color: "#c9704b" }]} height={86} />
          </article>

          <article className="panel">
            <p className="panel-kicker">{t("corkKicker")}</p>
            <p className="panel-sub">{t("corkTitle")}</p>
            <dl className="grid2">
              <div><dt>{t("corkChiMax")}</dt><dd>{num(chirality(600), 3)} (β* = 45°)</dd></div>
              <div><dt>{t("corkChiMean")}</dt><dd>{num(meanChirality(), 6)} = ln(5)/4</dd></div>
              <div><dt>{t("corkCotBeta")}</dt><dd>{num(thrustRatio(0), 1)} → {num(thrustRatio(1200), 1)}</dd></div>
              <div><dt>{t("corkKh")}</dt><dd>{sci(helixWavenumber())} rad/m</dd></div>
              <div><dt>{t("corkOmegaP")}</dt><dd>{num(precessionOmega(), 6)} rad/s</dd></div>
              <div><dt>{t("corkWobble")}</dt><dd>{num(TWO_PI / precessionOmega(), 2)} s</dd></div>
              <div><dt>{t("corkNRes")}</dt><dd>{num(braggResonanceKelvin(), 4)}</dd></div>
              <div><dt>{t("corkWpump")}</dt><dd>{num(CORK_W_PUMP_MAX, 2)} m/s</dd></div>
              <div><dt>{t("corkLhelix")}</dt><dd>{num(helixLength(), 1)} m</dd></div>
            </dl>
            <p className="note">{t("corkNote")}</p>
            <p className="badge ok">{t("corkBadge")}</p>
          </article>

          <article className="panel scope">
            <p className="panel-kicker">{t("scopeKicker")}</p>
            <ul>
              <li>{t("scope1")}</li>
              <li>{t("scope2")}</li>
              <li>{t("scope3")}</li>
              <li>{t("scope4")}</li>
              <li>{t("scope5", { speed: num(STORM_SPEED_MS, 2) })}</li>
            </ul>
          </article>
        </aside>
      </main>
    </div>
  );
}
