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

const PRESETS = [4, 8, 12, 1200] as const;

function num(value: number, digits = 2): string {
  return value.toLocaleString("ru-RU", { minimumFractionDigits: digits, maximumFractionDigits: digits });
}

function sci(value: number): string {
  if (!Number.isFinite(value)) return "—";
  const [head, exp] = value.toExponential(3).split("e");
  const power = Number(exp);
  return `${head.replace(".", ",")}·10${power < 0 ? "⁻" : ""}${String(Math.abs(power))
    .split("")
    .map((d) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[Number(d)])
    .join("")}`;
}

function StationMark({ n }: { n: number }) {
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
    <svg viewBox="0 0 100 100" className="mark" role="img" aria-label="Схема одного яруса игл">
      <circle cx="50" cy="50" r="26" fill="none" stroke="var(--line)" strokeWidth="1.5" />
      <circle cx="50" cy="50" r="8" fill="none" stroke="var(--fg)" strokeWidth="1" />
      {ticks}
    </svg>
  );
}

export function LabApp({ modelRef }: { modelRef: React.RefObject<SceneModel> }) {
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
          <p className="kicker">TORNADO LAB · СТАДИЯ 2 · 2.7 + 2.8</p>
          <h1>Иглы ствола и устойчивость ядра</h1>
          <p className="lede">
            Кинематографичная сцена — визуализация. Все числа справа считаются браузерными
            близнецами сертифицированных модулей репозитория: <code>lab/stage2/pi_needles.py</code>{" "}
            (2.7) и <code>lab/stage2/vortex_core_stability.py</code> (2.8). Самотесты сверяют их
            с закоммиченными протоколами Python.
          </p>
        </div>
        <a className="btn primary" href="../../lab/stage2/STAGE2_REPORT.md" target="_blank" rel="noreferrer">
          Отчёт Stage 2
        </a>
      </header>

      <main>
        <section className="stage">
          <div className="canvas-wrap">
            <SceneCanvas modelRef={modelRef} />
            <div className="hud">
              <span className="chip">трек Мура, азимут {num(TRACK_BEARING_DEG, 1)}°</span>
              <span className="chip">метры справа — истинные, поперечный сдвиг сжат</span>
              {radar && <span className="chip warn">вид радара: иглы невидимы (первый момент = 0)</span>}
            </div>
            <div className="timeline">
              <button className="btn" onClick={() => setPlaying((v) => !v)}>
                {playing ? "Пауза" : "Прогон"}
              </button>
              <button className="btn" onClick={() => { setPlaying(false); scrub(0); }}>Сброс</button>
              <button className="btn" onClick={() => { setPlaying(false); scrub(DURATION_S); }}>Конец события</button>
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
                aria-label="Время"
              />
              <span className="time-label">
                {num(time / 60, 1)} / {num(DURATION_S / 60, 0)} мин
              </span>
            </div>
          </div>

          <div className="controls">
            <div className="row">
              {PRESETS.map((p) => (
                <button key={p} className={`btn ${nTheta === p ? "active" : ""}`} onClick={() => setNTheta(p)}>
                  {p === 1200 ? "сталь 1200" : `${p} на ярус`}
                </button>
              ))}
              <button className={`btn ${showSteel ? "active" : ""}`} onClick={() => setShowSteel((v) => !v)}>
                {showSteel ? "сталь видна" : "сталь скрыта"}
              </button>
              <button className={`btn ${radar ? "active" : ""}`} onClick={() => setRadar((v) => !v)}>
                {radar ? "вид лаборатории" : "вид радара"}
              </button>
              <button className={`btn ${rain ? "active" : ""}`} onClick={() => setRain((v) => !v)}>
                {rain ? "дождь" : "без дождя"}
              </button>
            </div>
            <label className="slider">
              <span>Коэффициент сопротивления Cₙ · {num(cN, 1)}</span>
              <input type="range" min={0.2} max={2} step={0.1} value={cN}
                onChange={(e) => setCN(Number(e.target.value))} />
            </label>
            <label className="slider">
              <span>Начальный боковой снос · {num(w0, 1)} м/с</span>
              <input type="range" min={0.5} max={8} step={0.5} value={w0}
                onChange={(e) => setW0(Number(e.target.value))} />
            </label>
          </div>
        </section>

        <aside className="panels">
          <article className="panel">
            <p className="panel-kicker">СТАБИЛИЗАТОР · 2.7</p>
            <div className="panel-head">
              <p className="big">{factorLabel}</p>
              <StationMark n={nTheta} />
            </div>
            <p className="note">
              Во столько раз падает боковая скорость за 39 минут Мура. Дожитие {survivalLabel}%.
            </p>
            <dl className="grid2">
              <div><dt>γ игл</dt><dd>{sci(scales.gamma)} с⁻¹</dd></div>
              <div><dt>τ = 1/γ</dt><dd>{num(1 / scales.gamma / 60, 1)} мин</dd></div>
              <div><dt>игл</dt><dd>{scales.nNeedles.toLocaleString("ru-RU")}</dd></div>
              <div><dt>удлинение</dt><dd>{ASPECT}</dd></div>
              <div><dt>уход с иглами</dt><dd>{num(liveM, 0)} м</dd></div>
              <div><dt>уход голого</dt><dd>{num(ghostM, 0)} м</dd></div>
              <div><dt>скорость меди</dt><dd>{num(speedNow, 2)} м/с</dd></div>
              <div><dt>скорость голого</dt><dd>{num(w0, 2)} м/с</dd></div>
            </dl>
            <p className={certified ? "badge ok" : "badge"}>
              {certified
                ? "Совпадает с сертификатом Python: γ = 1,373·10⁻³ с⁻¹."
                : "Пересчитано той же формулой; сертификат снят при 4 иглах и Cₙ = 1."}
            </p>
          </article>

          <article className="panel">
            <p className="panel-kicker">УСТОЙЧИВОСТЬ ЯДРА · 2.8</p>
            <div className="row">
              {(["rankine", "lamb_oseen"] as const).map((p) => (
                <button key={p} className={`btn ${profileName === p ? "active" : ""}`} onClick={() => setProfileName(p)}>
                  {p === "rankine" ? "Рэнкин" : "Лэмб–Озеен"}
                </button>
              ))}
            </div>
            <ChartLine series={rayleighSeries} height={110} />
            <p className="note">
              Φ(r) = 2Ωζ. min Φ = {rayleighReport.minRayleighDiscriminant.toExponential(2)};{" "}
              {rayleighReport.axisymmetricSignTest === "no-negative-region-detected"
                ? "отрицательных областей нет (знак центробежной устойчивости)"
                : "есть отрицательная область"}.
              Локальный знак — не полное доказательство.
            </p>
            <table className="modal-table">
              <thead>
                <tr><th>m</th><th>σ_m</th><th>класс</th></tr>
              </thead>
              <tbody>
                {SCENARIO_MODES.map((m) => (
                  <tr key={m}>
                    <td>{m}</td>
                    <td className="tabular">{modalRates.get(m)!.toFixed(3)}</td>
                    <td>
                      {modalClass.get(m) === "growing" ? "рост" : modalClass.get(m) === "decaying" ? "затухание" : "нейтр."}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
            <div className="sliders-mini">
              <label>
                g₀ · <b>{modal.baseGrowth.toFixed(2)}</b>
                <input type="range" min={-0.2} max={0.4} step={0.01} value={modal.baseGrowth}
                  onChange={(e) => setModal({ ...modal, baseGrowth: Number(e.target.value) })} />
              </label>
              <label>
                ν · <b>{modal.viscosity.toFixed(3)}</b>
                <input type="range" min={0} max={0.05} step={0.001} value={modal.viscosity}
                  onChange={(e) => setModal({ ...modal, viscosity: Number(e.target.value) })} />
              </label>
              <label>
                демпфирование игл · <b>{modal.needleDamping.toFixed(2)}</b>
                <input type="range" min={0} max={0.3} step={0.01} value={modal.needleDamping}
                  onChange={(e) => setModal({ ...modal, needleDamping: Number(e.target.value) })} />
              </label>
            </div>
            <p className={modalMax <= 0 ? "badge ok" : "badge warn"}>
              σ_m = g₀ − ν(k²+m²) − d_m + cross_m — декларированное замыкание,
              не задача на собственные значения НС. max σ = {modalMax.toFixed(3)}:{" "}
              {modalMax <= 0 ? "все моды затухают" : "есть растущая мода"}.
            </p>
          </article>

          <article className="panel">
            <p className="panel-kicker">ЧАСТОТЫ КЕЛЬВИНА</p>
            <ChartLine
              series={[{ points: band.map((b) => [b.k, b.omega]) as [number, number][], color: "#c98a4b" }]}
              height={100}
            />
            <p className="note">
              Вещественная часть всех 60 собственных чисел равна −γ; на графике только частоты
              изгиба ωₖ = β|μₖ|. Первая: {num(scales.omegaBend, 2)} рад/с. Иглы сдвигают спектр
              влево на γ, не перестраивая частоты.
            </p>
          </article>

          <article className="panel scope">
            <p className="panel-kicker">ЧТО ЭТО НЕ ДОКАЗЫВАЕТ</p>
            <ul>
              <li>Cₙ = 1 не измерен на Муре; γ пропорционален Cₙ.</li>
              <li>R_c — прокси куплета (половина разделения), не ширина по разрушениям; P4 открыт.</li>
              <li>Сцена — визуализация, не физический расчёт; физика живёт в сертификатах Stage 2.</li>
              <li>Модальное замыкание 2.8 — феноменологическое; структурные коэффициенты — гипотезы.</li>
              <li>Шторм идёт {num(STORM_SPEED_MS, 2)} м/с; призрак — мода Голдстоуна.</li>
            </ul>
          </article>
        </aside>
      </main>
    </div>
  );
}
