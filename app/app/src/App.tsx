/**
 * Tornado Lab -- the master-equation engine console.
 *
 * Four modes over one engine:
 *   Field      the live solver on a zoomable grid (the working surface)
 *   Cinema     the cinematic three.js layer over the committed run
 *   Corkscrew  the analytic layer of the master equation
 *   Certificate the cross-language proof against the Python protocols
 */
import { useCallback, useEffect, useMemo, useState } from "react";
import { engine, useEngineThrottled } from "./engine/client";
import { FieldView } from "./views/FieldView";
import { CinemaView } from "./views/CinemaView";
import { CorkscrewView } from "./views/CorkscrewView";
import { CertificateStage } from "./views/CertificateStage";
import { ChaseView } from "./views/ChaseView";
import { Inspector, type Mode } from "./views/Inspector";
import { CommandPalette, type Command } from "./ui/CommandPalette";
import { Badge, KeyHint, fmt } from "./ui/kit";
import { StormOverlay } from "./visuals/StormOverlay";

const MODES: { id: Mode; label: string; sub: string }[] = [
  { id: "field", label: "Field", sub: "живой решатель" },
  { id: "chase", label: "Chase", sub: "погоня за вихрем" },
  { id: "cinema", label: "Cinema", sub: "кинематограф" },
  { id: "corkscrew", label: "Corkscrew", sub: "аналитика" },
  { id: "certificate", label: "Certificate", sub: "сверка" },
];

export function App() {
  const [mode, setMode] = useState<Mode>("field");
  const [lang, setLang] = useState<"ru" | "en">("ru");
  const [palette, setPalette] = useState(false);
  const [storm, setStorm] = useState(true);
  const state = useEngineThrottled(160);

  useEffect(() => {
    engine.start();
  }, []);

  const toggleRun = useCallback(() => {
    engine.setRunning(!engine.getState().running);
  }, []);

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const el = e.target as HTMLElement | null;
      if (el && (el.tagName === "INPUT" || el.tagName === "TEXTAREA")) return;
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === "k") {
        e.preventDefault();
        setPalette((v) => !v);
        return;
      }
      // the chase owns its keys, but the modes stay on the digits
      if (mode === "chase") {
        const chaseDigit = /^Digit([1-5])$/.exec(e.code);
        if (chaseDigit) setMode(MODES[Number(chaseDigit[1]) - 1].id);
        return;
      }
      if (mode === "cinema") return;
      if (e.code === "Space") {
        e.preventDefault();
        toggleRun();
      }
      if (e.key.toLowerCase() === "r") engine.reset();
      if (e.key.toLowerCase() === "l") setLang((v) => (v === "ru" ? "en" : "ru"));
      const digit = /^Digit([1-5])$/.exec(e.code);
      if (digit) setMode(MODES[Number(digit[1]) - 1].id);
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [mode, toggleRun]);

  const commands: Command[] = useMemo(() => {
    const list: Command[] = MODES.map((m, i) => ({
      id: "mode-" + m.id,
      label: "Mode: " + m.label,
      hint: m.sub,
      run: () => setMode(m.id),
    }));
    list.push(
      { id: "run", label: "Run / pause the solver", hint: "space", run: toggleRun },
      { id: "reset", label: "Reset the field", hint: "R", run: () => engine.reset() },
      {
        id: "cert",
        label: "Run the engine certificate",
        hint: "cross-language check",
        run: () => {
          setMode("certificate");
          engine.requestCertificate();
        },
      },
      {
        id: "export",
        label: "Export the history as CSV",
        run: () => {
          const h = engine.getState().history;
          const csv =
            "t_s,energy,vorticity_max,speed_max,bkm,deficit_pa,rmw_m\n" +
            h
              .map((p) =>
                [
                  p.t.toFixed(3),
                  p.energy.toFixed(6),
                  p.vorticityMax.toFixed(6),
                  p.speedMax.toFixed(4),
                  p.bkm.toFixed(6),
                  p.deficit.toFixed(2),
                  p.rmw.toFixed(2),
                ].join(","),
              )
              .join("\n");
          const blob = new Blob([csv], { type: "text/csv" });
          const a = document.createElement("a");
          a.href = URL.createObjectURL(blob);
          a.download = "tornado-lab-field.csv";
          a.click();
          URL.revokeObjectURL(a.href);
        },
      },
      {
        id: "lang",
        label: "Toggle language (RU / EN)",
        run: () => setLang((v) => (v === "ru" ? "en" : "ru")),
      },
      {
        id: "storm",
        label: "Atmosphere: the storm layer",
        hint: "on / off",
        run: () => setStorm((v) => !v),
      },
    );
    return list;
  }, [toggleRun]);

  const m = state.snapshot?.metrics ?? null;
  const running = state.running;

  return (
    <div className={"app mode-" + mode}>
      <header className="topbar">
        <div className="brand">
          <span className="brand-mark" aria-hidden="true" />
          <span className="brand-text">
            <b>TORNADO LAB</b>
            <em>master equation engine</em>
          </span>
        </div>

        <nav className="modes" role="tablist">
          {MODES.map((m2, i) => (
            <button
              key={m2.id}
              role="tab"
              aria-selected={mode === m2.id}
              className={mode === m2.id ? "is-active" : undefined}
              onClick={() => setMode(m2.id)}
              title={m2.sub}
            >
              <span>{m2.label}</span>
              <i>{i + 1}</i>
            </button>
          ))}
        </nav>

        <div className="top-actions">
          <button
            className="icon-btn"
            aria-pressed={storm}
            onClick={() => setStorm((v) => !v)}
            title={lang === "en" ? "Atmosphere: the storm layer" : "Атмосфера: слой грозы"}
          >
            ATM
          </button>
          <button
            className="icon-btn"
            onClick={toggleRun}
            title={running ? "Pause the solver (space)" : "Run the solver (space)"}
          >
            {running ? "||" : ">"}
          </button>
          <button className="icon-btn" onClick={() => engine.reset()} title="Reset (R)">
            {"o"}
          </button>
          <button className="icon-btn" onClick={() => setLang((v) => (v === "ru" ? "en" : "ru"))}>
            {lang.toUpperCase()}
          </button>
          <button className="icon-btn" onClick={() => setPalette(true)} title="Commands (Ctrl K)">
            {"Ctrl K"}
          </button>
        </div>
      </header>

      <main className="stage">
        {mode === "field" ? <FieldView /> : null}
        {mode === "chase" ? <ChaseView /> : null}
        {mode === "cinema" ? <CinemaView /> : null}
        {mode === "corkscrew" ? <CorkscrewView /> : null}
        {mode === "certificate" ? <CertificateStage lang={lang} /> : null}
      </main>

      <aside className="inspector">
        <Inspector mode={mode} lang={lang} />
      </aside>

      <footer className="statusbar">
        <div className="status-left">
          <Badge tone={state.connected ? "ok" : "warn"}>
            {state.connected
              ? state.inline
                ? "engine inline"
                : "engine online"
              : "engine offline"}
          </Badge>
          {m ? (
            <>
              <span>
                t = <b>{fmt(m.time, 2)}</b> s
              </span>
              <span>
                step = <b>{m.step}</b>
              </span>
              <span>
                CFL = <b>{fmt(m.cfl, 3)}</b>
              </span>
              <span>
                |div u| = <b>{m.divergenceMax.toExponential(1)}</b>
              </span>
              <span>
                grid = <b>{state.snapshot?.n ?? "--"}</b>
              </span>
            </>
          ) : null}
        </div>
        <div className="status-right">
          <span>
            <b>{fmt(state.stepsPerSecond, 0)}</b> steps/s
          </span>
          <span>
            <b>{fmt(state.msPerStep, 1)}</b> ms/step
          </span>
          <span className="hints">
            <KeyHint>space</KeyHint> run
            <KeyHint>R</KeyHint> reset
            <KeyHint>Ctrl K</KeyHint> commands
          </span>
        </div>
      </footer>

      <CommandPalette
        open={palette}
        commands={commands}
        onClose={() => setPalette(false)}
      />

      <StormOverlay mode={mode} enabled={storm} />
    </div>
  );
}
