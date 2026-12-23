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

const PRESETS = [4, 8, 12, 1200] as const;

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
  const t = (key: string, params?: Record<string, string | number>) => translate(lang, key, params);
  const num = (v: number, d = 2) => localeNum(lang, v, d);
  const sci = (v: number) => localeSci(lang, v);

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
    };
  }, [modelRef, nTheta, cN, w0, scales.gamma, showSteel, radar, rain, playing, time]);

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
