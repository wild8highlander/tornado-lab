/**
 * The Field Deck: the zoomable grid.
 *
 * A live slice of the master-equation solver, drawn with WebGL2 and
 * navigated like a map: wheel to zoom at the cursor, drag to pan, F to fit,
 * Z to snap to the vortex axis. The HUD reports the physical scale, the
 * cursor position and the values under the cursor.
 */
import { useCallback, useEffect, useRef, useState } from "react";
import { engine } from "../engine/client";
import {
  CINEMATIC_LOOK,
  CLEAN_LOOK,
  FieldRenderer,
  CHANNEL_LABEL,
  CHANNEL_UNIT,
  type FieldChannel,
} from "../render/fieldRenderer";
import type { FieldSnapshot } from "../physics/field2d";
import { Badge } from "../ui/kit";

const CHANNELS: FieldChannel[] = ["omega", "speed", "deficit", "u", "v"];
const COLORMAPS = ["Turbo", "Viridis", "Diverging", "Inferno", "Storm"];

interface Probe {
  x: number;
  y: number;
  omega: number;
  speed: number;
  deficit: number;
}

export function FieldView() {
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const rendererRef = useRef<FieldRenderer | null>(null);
  const lastSnap = useRef<FieldSnapshot | null>(null);
  const channelRef = useRef<FieldChannel>("omega");
  const [channel, setChannel] = useState<FieldChannel>("omega");
  // the default channel is signed (vorticity): the storm map keeps the
  // structures glowing out of a dark background
  const [colormap, setColormap] = useState(4);
  const [zoom, setZoom] = useState(1);
  const [probe, setProbe] = useState<Probe | null>(null);
  const [hint, setHint] = useState<string | null>(null);
  const [cinema, setCinema] = useState(false);
  const [drift, setDrift] = useState(false);
  const drag = useRef<{ x: number; y: number; active: boolean }>({ x: 0, y: 0, active: false });
  const touched = useRef(0);

  channelRef.current = channel;
  const driftRef = useRef(drift);
  driftRef.current = drift;

  useEffect(() => {
    rendererRef.current?.setLook(cinema ? CINEMATIC_LOOK : CLEAN_LOOK);
  }, [cinema]);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    let renderer: FieldRenderer;
    try {
      renderer = new FieldRenderer(canvas);
    } catch (error) {
      setHint(error instanceof Error ? error.message : "WebGL2 unavailable");
      return;
    }
    rendererRef.current = renderer;
    (window as unknown as { __tl?: unknown }).__tl = renderer;
    renderer.fit();
    renderer.setColormap(colormap);
    renderer.setLook(CINEMATIC_LOOK);
    let raf = 0;
    const loop = () => {
      raf = requestAnimationFrame(loop);
      const state = engine.getState();
      const snap = state.snapshot;
      if (snap && snap !== lastSnap.current) {
        renderer.setData(snap, channelRef.current);
        lastSnap.current = snap;
        const view = renderer.getView();
        setZoom((z) => (Math.abs(z - 1 / view.mpp) > 1e-6 ? 1 / view.mpp : z));
      }
      // the slow push-in of the cinema: the camera drifts towards the core
      // until the viewer takes over
      if (driftRef.current && performance.now() - touched.current > 2500) {
        const view = renderer.getView();
        renderer.setView({ mpp: Math.max(0.05, view.mpp * 0.9994) });
      }
      renderer.draw();
      if (state.running) engine.pump(1);
    };
    raf = requestAnimationFrame(loop);
    return () => {
      cancelAnimationFrame(raf);
      renderer.stop();
      rendererRef.current = null;
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  useEffect(() => {
    rendererRef.current?.setColormap(colormap);
  }, [colormap]);

  useEffect(() => {
    engine.setRunning(true);
    return () => engine.setRunning(false);
  }, []);

  const onWheel = useCallback((e: React.WheelEvent<HTMLCanvasElement>) => {
    const r = rendererRef.current;
    if (!r) return;
    touched.current = performance.now();
    const rect = e.currentTarget.getBoundingClientRect();
    const factor = Math.exp(-e.deltaY * 0.0015);
    r.zoomAt(e.clientX - rect.left, e.clientY - rect.top, factor);
    const view = r.getView();
    setZoom(1 / view.mpp);
  }, []);

  const onPointerDown = useCallback((e: React.PointerEvent<HTMLCanvasElement>) => {
    touched.current = performance.now();
    e.currentTarget.setPointerCapture(e.pointerId);
    drag.current = { x: e.clientX, y: e.clientY, active: true };
  }, []);

  const onPointerMove = useCallback((e: React.PointerEvent<HTMLCanvasElement>) => {
    const r = rendererRef.current;
    if (!r) return;
    const rect = e.currentTarget.getBoundingClientRect();
    if (drag.current.active) {
      r.panPixels(e.clientX - drag.current.x, e.clientY - drag.current.y);
      drag.current = { x: e.clientX, y: e.clientY, active: true };
      const view = r.getView();
      setZoom(1 / view.mpp);
      return;
    }
    const d = r.screenToDomain(e.clientX - rect.left, e.clientY - rect.top);
    const snap = engine.getState().snapshot;
    if (!snap) return;
    const n = snap.n;
    const cell = snap.domainM / n;
    const half = snap.domainM / 2;
    // the field is centred on the origin: x, y in [-L/2, L/2]
    const wrap = (v: number) => (((v + half) % snap.domainM) + snap.domainM) % snap.domainM;
    const i = Math.floor(wrap(d.x) / cell);
    const j = Math.floor(wrap(d.y) / cell);
    const idx = i * n + j;
    setProbe({
      x: d.x,
      y: d.y,
      omega: snap.omega[idx] ?? 0,
      speed: snap.speed[idx] ?? 0,
      deficit: snap.deficit[idx] ?? 0,
    });
  }, []);

  const onPointerUp = useCallback(() => {
    drag.current.active = false;
  }, []);

  const pickChannel = useCallback((c: FieldChannel) => {
    setChannel(c);
    // signed fields get the storm map, unsigned ones a sequential map
    setColormap(c === "omega" || c === "u" || c === "v" ? 4 : 0);
  }, []);

  const onDoubleClick = useCallback((e: React.MouseEvent<HTMLCanvasElement>) => {
    const r = rendererRef.current;
    if (!r) return;
    const rect = e.currentTarget.getBoundingClientRect();
    r.zoomAt(e.clientX - rect.left, e.clientY - rect.top, 2);
    setZoom(1 / r.getView().mpp);
  }, []);

  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      const tag = (e.target as HTMLElement)?.tagName;
      if (tag === "INPUT" || tag === "TEXTAREA") return;
      const r = rendererRef.current;
      if (!r) return;
      if (e.key === "f" || e.key === "F" || e.key === "а" || e.key === "А") {
        r.fit();
        setZoom(1 / r.getView().mpp);
      }
      if (e.key === "z" || e.key === "Z" || e.key === "ж" || e.key === "Ж") {
        r.centreOnAxis();
      }
      if (e.key === "c" || e.key === "C" || e.key === "с" || e.key === "С") {
        setCinema((v) => !v);
      }
      if (e.key === "+" || e.key === "=") {
        r.zoomAt((r.canvas.clientWidth || 1) / 2, (r.canvas.clientHeight || 1) / 2, 1.6);
        setZoom(1 / r.getView().mpp);
      }
      if (e.key === "-" || e.key === "_") {
        r.zoomAt((r.canvas.clientWidth || 1) / 2, (r.canvas.clientHeight || 1) / 2, 1 / 1.6);
        setZoom(1 / r.getView().mpp);
      }
    };
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, []);

  const scale = niceScale(1 / zoom);
  const range = rendererRef.current?.getRange() ?? [0, 1];

  return (
    <div className={"field-stage" + (cinema ? " is-cinema" : "")}>
      <canvas
        ref={canvasRef}
        className="field-canvas"
        onWheel={onWheel}
        onPointerDown={onPointerDown}
        onPointerMove={onPointerMove}
        onPointerUp={onPointerUp}
        onPointerLeave={onPointerUp}
        onDoubleClick={onDoubleClick}
      />
      <div className="field-hud hud-tl">
        <div className="chip-row">
          {CHANNELS.map((c) => (
            <button
              key={c}
              type="button"
              className="chip"
              aria-pressed={channel === c}
              onClick={() => pickChannel(c)}
            >
              {CHANNEL_LABEL[c]}
            </button>
          ))}
        </div>
        <div className="chip-row">
          {COLORMAPS.map((name, i) => (
            <button
              key={name}
              type="button"
              className="chip chip-ghost"
              aria-pressed={colormap === i}
              onClick={() => setColormap(i)}
            >
              {name}
            </button>
          ))}
          <button
            type="button"
            className="chip chip-cinema"
            aria-pressed={cinema}
            title="the cinema look: letterbox, bloom, film grade"
            onClick={() => setCinema((v) => !v)}
          >
            Cinema
          </button>
          <button
            type="button"
            className="chip chip-ghost"
            aria-pressed={drift}
            title="a slow push-in towards the core"
            onClick={() => setDrift((v) => !v)}
          >
            Drift
          </button>
        </div>
      </div>

      <div className="field-hud hud-tr">
        <div className="readout">
          <span className="readout-label">Scale</span>
          <b>
            {zoom < 1 ? zoom.toFixed(2) : Math.round(zoom)}x
          </b>
          <i>{(1 / zoom).toFixed(2)} m/px</i>
        </div>
        <div className="readout">
          <span className="readout-label">{CHANNEL_LABEL[channel]}</span>
          <b>
            {range[0].toFixed(2)} … {range[1].toFixed(2)}
          </b>
          <i>{CHANNEL_UNIT[channel]}</i>
        </div>
        {probe ? (
          <div className="readout readout-probe">
            <span className="readout-label">Probe</span>
            <b>
              {probe.x.toFixed(0)}, {probe.y.toFixed(0)} m
            </b>
            <i>
              omega {probe.omega.toFixed(3)} · |u| {probe.speed.toFixed(1)} m/s · dp{" "}
              {probe.deficit.toFixed(0)} Pa
            </i>
          </div>
        ) : null}
      </div>

      <div className="field-hud hud-bl">
        <div className="scale-bar">
          <span className="scale-line" style={{ width: Math.round(scale.px) + "px" }} />
          <span className="scale-text">{scale.label}</span>
        </div>
      </div>

      <div className="field-hud hud-br">
        <Badge tone="neutral">wheel -- zoom</Badge>
        <Badge tone="neutral">drag -- pan</Badge>
        <Badge tone="neutral">F -- fit</Badge>
        <Badge tone="neutral">Z -- axis</Badge>
      </div>

      {hint ? <div className="field-error">{hint}</div> : null}
      <Timecode />
    </div>
  );
}

/** The slate of the cinema: the timecode in the corner of the frame. */
function Timecode() {
  const [t, setT] = useState(0);
  useEffect(() => {
    const id = window.setInterval(() => {
      const m = engine.getState().snapshot?.metrics;
      if (m) setT(m.time);
    }, 160);
    return () => window.clearInterval(id);
  }, []);
  const frames = Math.floor(t * 24);
  return (
    <div className="field-slate">
      <span className="slate-title">TORNADO LAB · FIELD</span>
      <span className="slate-time">
        {String(Math.floor(t / 60)).padStart(2, "0")}:
        {(t % 60).toFixed(2).padStart(5, "0")}:{String(frames % 24).padStart(2, "0")}
      </span>
    </div>
  );
}

/** A "nice" scale bar: the longest round length under 150 px. */
function niceScale(metresPerPixel: number): { px: number; label: string } {
  const candidates = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000];
  let best = candidates[0];
  for (const c of candidates) {
    if (c / metresPerPixel <= 150) best = c;
  }
  return { px: best / metresPerPixel, label: best >= 1000 ? best / 1000 + " km" : best + " m" };
}
