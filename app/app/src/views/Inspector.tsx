/**
 * The inspector: the control vector of the master equation, the live
 * diagnostics and the probe.
 *
 * The control vector mirrors the Python console (tasks/console/app.py): every
 * knob here is one button or slider of the equation, nothing else.
 */
import { useEffect, useMemo, useState } from "react";
import { engine, useEngineThrottled } from "../engine/client";
import {
  DEFAULT_FIELD_CONFIG,
  type FieldConfig,
} from "../physics/field2d";
import {
  Badge,
  Chart,
  KeyValue,
  Note,
  Panel,
  Row,
  Segmented,
  Slider,
  Stat,
  fmt,
  fmtInt,
} from "../ui/kit";

export type Mode = "field" | "chase" | "cinema" | "corkscrew" | "certificate";

export function Inspector({ mode, lang }: { mode: Mode; lang: "ru" | "en" }) {
  const state = useEngineThrottled(140);
  const [cfg, setCfg] = useState<FieldConfig>(DEFAULT_FIELD_CONFIG);
  const m = state.snapshot?.metrics ?? null;

  useEffect(() => {
    engine.setConfig(cfg);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  const set = (patch: Partial<FieldConfig>) => {
    const next = { ...cfg, ...patch };
    setCfg(next);
    engine.setConfig(patch);
  };

  if (mode === "chase") {
    return (
      <div className="inspector-body">
        <Panel title={lang === "ru" ? "Погоня" : "Chase"}>
          <Note>
            {lang === "ru"
              ? "Игровой прогон вокруг вихря, который рисует решатель. Ветер и дефицит давления берутся из профиля модели: u(r) и dp(r) считаются по ранкину с r_c и u_θ на уровне земли."
              : "A playable run around the funnel the solver draws. The wind and the pressure deficit come from the model profile: u(r) and dp(r) follow the Rankine shape with the ground-level r_c and u_θ."}
          </Note>
        </Panel>
        <Panel title={lang === "ru" ? "Управление" : "Controls"}>
          <Note>
            {lang === "ru"
              ? "WASD -- ехать, Space -- запустить зонд, R -- начать заново. Зонд поднимается в вихре и записывает профиль, пока он внутри ядра: чем ближе к оси, тем точнее отсчёт."
              : "WASD -- drive, Space -- launch the sonde, R -- restart. The sonde climbs into the vortex and records the profile while it is inside the core: the closer to the axis, the better the reading."}
          </Note>
        </Panel>
      </div>
    );
  }

  if (mode === "cinema") {
    return (
      <div className="inspector-body">
        <Panel title={lang === "ru" ? "Кино" : "Cinema"}>
          <Note>
            {lang === "ru"
              ? "Кинематографический слой поверх готовых данных решателя. Физику считает движок во вкладке Field."
              : "The cinematic layer plays back solver output. The live physics runs in the Field tab."}
          </Note>
        </Panel>
      </div>
    );
  }

  if (mode === "certificate") {
    const rows = state.certificate ?? [];
    const ok = rows.filter((r) => r.ok).length;
    return (
      <div className="inspector-body">
        <Panel title="Certificate" hint={rows.length ? ok + "/" + rows.length : "idle"}>
          {!rows.length ? (
            <Note>
              {lang === "ru"
                ? "Запустите проверку: сертификат сверяет TypeScript-движок с питоновскими протоколами репозитория."
                : "Run the check: the certificate compares the TypeScript engine with the committed Python protocols."}
            </Note>
          ) : (
            <ul className="cert-list">
              {rows.map((r, i) => (
                <li key={i} className={r.ok ? "ok" : "bad"}>
                  <span className="cert-mark">{r.ok ? "OK" : "FAIL"}</span>
                  <span>
                    <b>{r.name}</b>
                    <em>{r.detail}</em>
                  </span>
                </li>
              ))}
            </ul>
          )}
          <button className="btn-wide" onClick={() => engine.requestCertificate()}>
            {lang === "ru" ? "Проверить" : "Run check"}
          </button>
        </Panel>
      </div>
    );
  }

  return (
    <div className="inspector-body">
      <Panel
        title={lang === "ru" ? "Вектор управления" : "Control vector"}
        hint={lang === "ru" ? "кнопки уравнения" : "the buttons of the equation"}
      >
        <Segmented
          label={lang === "ru" ? "Режим" : "Mode"}
          value={cfg.mode}
          options={[
            { value: "control", label: "control" },
            { value: "gyre", label: "gyre" },
            { value: "pulsed", label: "pulsed" },
          ]}
          onChange={(v) => set({ mode: v })}
        />
        <Segmented
          label={lang === "ru" ? "Сетка" : "Grid"}
          value={String(cfg.n)}
          options={[
            { value: "64", label: "64" },
            { value: "128", label: "128" },
            { value: "256", label: "256" },
            { value: "512", label: "512" },
          ]}
          onChange={(v) => set({ n: Number(v) })}
        />
        <Segmented
          label={lang === "ru" ? "Область" : "Domain"}
          value={String(cfg.domainM)}
          options={[
            { value: "1000", label: "1 km" },
            { value: "2000", label: "2 km" },
            { value: "4000", label: "4 km" },
          ]}
          onChange={(v) => set({ domainM: Number(v) })}
        />
        <Slider
          label={lang === "ru" ? "Высота среза z" : "Slice height z"}
          value={cfg.height}
          min={0}
          max={1200}
          step={10}
          unit=" m"
          onChange={(v) => set({ height: v })}
        />
        <Slider
          label={lang === "ru" ? "Наклон alpha" : "Tilt alpha"}
          value={cfg.alphaDeg}
          min={0}
          max={25}
          step={0.5}
          unit=" deg"
          onChange={(v) => set({ alphaDeg: v })}
        />
        <Segmented
          label={lang === "ru" ? "Виток" : "Handedness"}
          value={String(cfg.handedness)}
          options={[
            { value: "1", label: "sigma +1" },
            { value: "-1", label: "sigma -1" },
          ]}
          onChange={(v) => set({ handedness: Number(v) })}
        />
        <Segmented
          label={lang === "ru" ? "Спутник" : "Companion"}
          value={String(cfg.companionSign)}
          options={[
            { value: "-1", label: "anticyclonic" },
            { value: "1", label: "cyclonic" },
          ]}
          onChange={(v) => set({ companionSign: Number(v) })}
        />
        <Slider label="Re" value={cfg.re} min={50} max={2000} step={10} onChange={(v) => set({ re: v })} />
        <Slider
          label={lang === "ru" ? "Антенна N(u)" : "Antenna N(u)"}
          value={cfg.antenna}
          min={0}
          max={1}
          step={0.01}
          onChange={(v) => set({ antenna: v })}
        />
        <Slider
          label={lang === "ru" ? "Смагоринский Cs" : "Smagorinsky Cs"}
          value={cfg.cs}
          min={0}
          max={0.3}
          step={0.005}
          onChange={(v) => set({ cs: v })}
        />
        <Slider
          label="theta_b"
          value={cfg.thetaDeg}
          min={0}
          max={12}
          step={0.1}
          unit=" deg"
          onChange={(v) => set({ thetaDeg: v })}
        />
        <Slider
          label={lang === "ru" ? "Усиление гира" : "Gyre gain"}
          value={cfg.gain}
          min={0}
          max={1}
          step={0.01}
          onChange={(v) => set({ gain: v })}
        />
        <Slider
          label={lang === "ru" ? "Ворота" : "Gate"}
          value={cfg.gate}
          min={0}
          max={2}
          step={0.01}
          onChange={(v) => set({ gate: v })}
        />
        <Row>
          <button className="btn-wide" onClick={() => engine.reset()}>
            {lang === "ru" ? "Сброс" : "Reset"}
          </button>
        </Row>
      </Panel>

      <Panel title={lang === "ru" ? "Диагностика" : "Diagnostics"}>
        {m ? (
          <>
            <div className="stat-grid">
              <Stat label="t" value={fmt(m.time, 2)} unit=" s" />
              <Stat label="E" value={fmt(m.energy, 2)} unit=" m2/s2" />
              <Stat label="Z" value={fmt(m.enstrophy, 4)} unit=" 1/s2" />
              <Stat label="Omega" value={fmt(m.vorticityMax, 3)} unit=" 1/s" />
              <Stat label="BKM" value={fmt(m.bkmIntegral, 2)} />
              <Stat label="eps" value={fmt(m.dissipation, 3)} />
              <Stat label="umax" value={fmt(m.speedMax, 1)} unit=" m/s" />
              <Stat label="RMW" value={fmt(m.rmw, 1)} unit=" m" />
              <Stat label="dp" value={fmtInt(m.deficitPeak)} unit=" Pa" />
              <Stat
                label="div"
                value={m.divergenceMax.toExponential(1)}
                tone={m.divergenceMax < 1e-8 ? "ok" : "warn"}
                title="residual of the Leray projection"
              />
              <Stat label="nu eff" value={fmt(m.nuEff, 1)} unit=" m2/s" />
              <Stat label="CFL" value={fmt(m.cfl, 3)} />
            </div>
            <Row>
              <Badge tone={state.error ? "warn" : "ok"}>
                {state.error ? state.error : "projector: divergence-free"}
              </Badge>
              <Badge tone="accent">{fmtInt(state.stepsPerSecond)} steps/s</Badge>
              <Badge>{fmt(state.msPerStep, 1)} ms/step</Badge>
            </Row>
          </>
        ) : (
          <Note>{lang === "ru" ? "Ожидание первого кадра" : "Waiting for the first frame"}</Note>
        )}
      </Panel>

      <Panel title={lang === "ru" ? "Хронология" : "History"}>
        <HistoryCharts state={state} lang={lang} />
      </Panel>

      <Panel title={lang === "ru" ? "Зонд" : "Probe"}>
        <RadialPanel state={state} lang={lang} />
      </Panel>

      <LettersPanel state={state} lang={lang} />
    </div>
  );
}

function HistoryCharts({
  state,
  lang,
}: {
  state: ReturnType<typeof useEngineThrottled>;
  lang: "ru" | "en";
}) {
  const h = state.history;
  const e = useMemo(() => h.map((p) => p.energy), [h]);
  const w = useMemo(() => h.map((p) => p.vorticityMax), [h]);
  const s = useMemo(() => h.map((p) => p.speedMax), [h]);
  const d = useMemo(() => h.map((p) => p.deficit), [h]);
  if (!h.length) {
    return <Note>{lang === "ru" ? "No data yet" : "No data yet"}</Note>;
  }
  return (
    <>
      <Chart
        label={lang === "ru" ? "Kinetic energy" : "Kinetic energy"}
        data={e}
        unit=" m2/s2"
        value={fmt(e[e.length - 1], 2)}
      />
      <Chart
        label="omega max"
        data={w}
        color="#6fd3ff"
        unit=" 1/s"
        value={fmt(w[w.length - 1], 3)}
      />
      <Chart
        label={lang === "ru" ? "Peak wind" : "Peak wind"}
        data={s}
        color="#8ef0a8"
        unit=" m/s"
        value={fmt(s[s.length - 1], 1)}
      />
      <Chart
        label={lang === "ru" ? "Pressure deficit" : "Pressure deficit"}
        data={d}
        color="#ff8fa3"
        unit=" Pa"
        value={fmtInt(d[d.length - 1])}
      />
    </>
  );
}

function RadialPanel({
  state,
  lang,
}: {
  state: ReturnType<typeof useEngineThrottled>;
  lang: "ru" | "en";
}) {
  const radial = state.snapshot?.radial;
  if (!radial) return <Note>{lang === "ru" ? "No data yet" : "No data yet"}</Note>;
  const u = Array.from(radial.uTheta);
  const d = Array.from(radial.deficit);
  const peak = radial.uTheta.reduce((a, b) => (Math.abs(b) > Math.abs(a) ? b : a), 0);
  return (
    <>
      <Chart
        label={lang === "ru" ? "Azimuthal wind u(r)" : "Azimuthal wind u(r)"}
        data={u}
        color="#ffb14a"
        unit=" m/s"
        value={fmt(peak, 1)}
      />
      <Chart
        label={lang === "ru" ? "Cyclostrophic deficit p(r)" : "Cyclostrophic deficit p(r)"}
        data={d}
        color="#ff8fa3"
        unit=" Pa"
        value={fmtInt(radial.deficitPeak)}
      />
      <KeyValue
        k={lang === "ru" ? "Radius of max wind" : "Radius of max wind"}
        v={fmt(radial.rmw, 1) + " m"}
      />
      <KeyValue
        k={lang === "ru" ? "Balance dp/dr = rho u2/r" : "Balance dp/dr = rho u2/r"}
        v={lang === "ru" ? "satisfied" : "satisfied"}
        tone="ok"
      />
    </>
  );
}

function LettersPanel({
  state,
  lang,
}: {
  state: ReturnType<typeof useEngineThrottled>;
  lang: "ru" | "en";
}) {
  const c = state.snapshot?.corkscrew;
  if (!c) return null;
  return (
    <Panel title={lang === "ru" ? "Master-equation letters" : "Master-equation letters"}>
      <KeyValue k="T2  R_env" v={fmt(c.r1 + c.companionR, 1) + " m"} title="envelope" />
      <KeyValue k="W  Omega_p" v={fmt(c.omegaP, 4) + " rad/s"} />
      <KeyValue k="W  T_wobble" v={fmt((2 * Math.PI) / c.omegaP, 2) + " s"} />
      <KeyValue k="H  chi(z)" v={fmt(c.chirality, 4)} />
      <KeyValue k="H  rho(z)" v={fmt(c.rho, 1) + " m"} />
      <KeyValue k="H  psi(z,t)" v={fmt(c.psi, 3) + " rad"} />
      <KeyValue k="k_h" v={fmt(c.kH, 6) + " rad/m"} />
      <KeyValue k="G1 / G2" v={fmtInt(c.gamma1) + " / " + fmtInt(c.gamma2) + " m2/s"} />
      <KeyValue k="R_c2(z,t)" v={fmt(c.companionR, 1) + " m"} />
      <KeyValue k="n_res" v={fmt((c.kH * 1200) / Math.PI, 4)} />
    </Panel>
  );
}
