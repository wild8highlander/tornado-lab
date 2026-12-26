/**
 * The chase HUD: the readouts of the vehicle, the radar, the profile chart
 * and the result of the round. Everything shown here comes from the model:
 * the numbers are the solver's own, read at the vehicle's position.
 */
import { useEffect, useRef, useState } from "react";
import { sound } from "../scene/sound";
import type { ChaseState } from "./chase";

/** the funnel stands on the axis: inside its contact radius the run ends */
function dangerRadius(s: ChaseState): number {
  return s.core;
}

/** the warning ring, a little outside the contact radius */
function warningRadius(s: ChaseState): number {
  return s.core * 1.35;
}

export function Radar({ state }: { state: ChaseState }) {
  const ref = useRef<HTMLCanvasElement>(null);
  useEffect(() => {
    const c = ref.current;
    if (!c) return;
    const g = c.getContext("2d")!;
    const S = c.width;
    const R = S / 2 - 8;
    const range = 340;
    const k = R / range;
    g.clearRect(0, 0, S, S);
    // the range rings
    g.strokeStyle = "rgba(255,255,255,0.1)";
    g.lineWidth = 1;
    for (const r of [100, 200, 300]) {
      g.beginPath();
      g.arc(S / 2, S / 2, r * k, 0, 6.28318);
      g.stroke();
    }
    // the core of the storm
    g.fillStyle = "rgba(255,177,74,0.2)";
    g.beginPath();
    g.arc(S / 2, S / 2, Math.max(3, state.core * k), 0, 6.28318);
    g.fill();
    g.strokeStyle = "rgba(255,177,74,0.65)";
    g.stroke();
    // the danger ring
    g.strokeStyle = "rgba(255,143,163,0.8)";
    g.setLineDash([3, 3]);
    g.beginPath();
    g.arc(S / 2, S / 2, Math.max(2, warningRadius(state) * k), 0, 6.28318);
    g.stroke();
    g.setLineDash([]);
    // the sonde
    if (state.sonde) {
      g.fillStyle = "#6fd3ff";
      g.beginPath();
      g.arc(S / 2 - (state.z / range) * R, S / 2 - (state.x / range) * R, 3, 0, 6.28318);
      g.fill();
    }
    // the vehicle
    const vx = S / 2 - (state.z / range) * R;
    const vy = S / 2 - (state.x / range) * R;
    g.save();
    g.translate(vx, vy);
    g.rotate(-state.heading + Math.PI / 2);
    g.fillStyle = "#ded8ca";
    g.beginPath();
    g.moveTo(0, -6);
    g.lineTo(4, 5);
    g.lineTo(-4, 5);
    g.closePath();
    g.fill();
    g.restore();
    // the axis
    g.fillStyle = "rgba(255,255,255,0.35)";
    g.fillRect(S / 2 - 1, S / 2 - 1, 2, 2);
  }, [state]);
  return <canvas ref={ref} width={150} height={150} className="chase-radar" />;
}

/** the banked readings against the reference profile of the model */
export function ProfileChart({ state }: { state: ChaseState }) {
  const { z, u } = state.reference;
  if (!z.length) return <p className="chase-hint">the run is loading…</p>;
  const top = Math.max(...u, 1);
  const px = (v: number) => 6 + (v / top) * 138;
  const py = (zz: number) => 116 - ((zz - z[0]) / (z[z.length - 1] - z[0] || 1)) * 104;
  const line = z.map((zz, i) => `${px(u[i])},${py(zz)}`).join(" ");
  return (
    <svg viewBox="0 0 152 124" className="chase-chart">
      <polyline points={line} stroke="#8a93a0" strokeWidth="1" fill="none" />
      {state.banked.map((s, i) => (
        <circle key={i} cx={px(s.u)} cy={py(s.z)} r="2.4" fill="#ffb14a" />
      ))}
      <text x="6" y="122" fill="#5d6674" fontSize="7">z, m</text>
      <text x="120" y="122" fill="#5d6674" fontSize="7">u, m/s</text>
    </svg>
  );
}

export function ChaseHud({ state }: { state: ChaseState }) {
  const [audio, setAudio] = useState(false);
  const danger = dangerRadius(state);
  const close = state.r < danger;
  const tone = state.stress > 0.7 ? "hot" : state.stress > 0.35 ? "warn" : "ok";
  return (
    <div className="chase-hud">
      <div className="chase-top">
        <span className={"chase-timer" + (state.time < 10 ? " is-low" : "")}>
          {state.time.toFixed(0)} s
        </span>
        <span className="chase-score">{state.score.toLocaleString("ru-RU")} pts</span>
        <span className="chase-launches">sondes: {state.launches}</span>
        <button
          className="chase-audio"
          onClick={() => {
            sound.toggle();
            setAudio((v) => !v);
          }}
        >
          {audio ? "sound on" : "sound off"}
        </button>
      </div>

      <div className="chase-left">
        <div className="chase-readout">
          <span>speed</span>
          <b>{state.speed.toFixed(1)}</b>
          <i>m/s</i>
        </div>
        <div className="chase-readout">
          <span>wind at the vehicle</span>
          <b>{state.wind.toFixed(1)}</b>
          <i>m/s</i>
        </div>
        <div className="chase-readout">
          <span>deficit</span>
          <b>{state.deficit.toFixed(0)}</b>
          <i>Pa</i>
        </div>
        <div className="chase-readout">
          <span>distance to the axis</span>
          <b>{state.r.toFixed(0)}</b>
          <i>m</i>
        </div>
        <div className="chase-readout">
          <span>core r_c</span>
          <b>{state.core.toFixed(0)}</b>
          <i>m</i>
        </div>
        <div className={"chase-load is-" + tone}>
          <span>load</span>
          <div className="chase-bar">
            <i style={{ width: (state.stress * 100).toFixed(0) + "%" }} />
          </div>
          <em>{close ? "under the funnel" : "clear"}</em>
        </div>
      </div>

      <div className="chase-right">
        <Radar state={state} />
        <div className="chase-sonde">
          {state.sonde ? (
            <>
              <span>sonde</span>
              <b>{state.sonde.height.toFixed(0)}</b>
              <i>m · {state.sonde.samples} readings</i>
              <em className={state.sonde.captured ? "ok" : "warn"}>
                {state.sonde.captured ? "in the core" : "drifting"}
              </em>
            </>
          ) : (
            <>
              <span>sonde</span>
              <b>--</b>
              <i>press Space to launch</i>
            </>
          )}
        </div>
        <ProfileChart state={state} />
        <p className="chase-hint">WASD -- drive · Space -- sonde · R -- restart</p>
      </div>

      {state.status !== "running" ? (
        <div className="chase-over">
          <div className="chase-over-card">
            <h3>{state.status === "lost" ? "The vehicle is lost" : "The round is over"}</h3>
            <p>
              {state.status === "lost"
                ? "The pressure deficit reached the limit of the vehicle. The sonde stayed in the field."
                : "The storm ran its course. The readings are banked."}
            </p>
            <div className="chase-over-stats">
              <span>
                score <b>{state.score.toLocaleString("ru-RU")}</b>
              </span>
              <span>
                readings <b>{state.banked.length}</b>
              </span>
              <span>
                best error <b>{(state.best * 100).toFixed(0)}%</b>
              </span>
            </div>
            <ProfileChart state={state} />
            <button onClick={() => window.dispatchEvent(new KeyboardEvent("keydown", { code: "KeyR" }))}>
              Restart (R)
            </button>
          </div>
        </div>
      ) : null}
    </div>
  );
}
