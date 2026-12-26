import { useEffect, useRef, useState } from "react";
import { createScene } from "../scene/scene";
import { at, clock, DURATION, runs, sample, sky, ui } from "../scene/data";
import { sound } from "../scene/sound";
import { record, recording, save } from "../scene/record";
import { director } from "../scene/director";
import { Console } from "../components/Console";
import { L, lang, toggleLang } from "../i18n";

/** Solid: model. Dashed: control. */
function Plot({ title, x, a, b, mark }: { title: string; x: number[]; a: number[]; b: number[]; mark?: number }) {
  const all = a.concat(b), lo = Math.min(...all), hi = Math.max(...all);
  const px = (v: number) => ((v - x[0]) / (x[x.length - 1] - x[0])) * 300;
  const line = (y: number[]) => y.map((v, i) => `${px(x[i])},${74 - ((v - lo) / (hi - lo || 1)) * 68}`).join(" ");
  return (
    <section>
      <h4>{title} <small>{lo.toFixed(1)}…{hi.toFixed(1)}</small></h4>
      <svg viewBox="0 0 300 80">
        <polyline points={line(b)} stroke="#8a93a0" strokeDasharray="4 3" />
        <polyline points={line(a)} stroke="#ffb14a" />
        {mark !== undefined && <line x1={px(mark)} x2={px(mark)} y1="0" y2="80" stroke="#fff5" />}
      </svg>
    </section>
  );
}

const cinema = () => document.body.classList.toggle("cinema");
const set = (key: string, v: number) => {
  if (!Number.isFinite(v)) return L("нужно число", "number required");
  if (key === "time") clock.t = Math.min(DURATION - 0.1, Math.max(0, v));
  else if (key === "rate") ui.rate = Math.min(8, Math.max(0.1, v));
  else if (key === "z") ui.z = Math.min(460, Math.max(6, v));
  else return "time | rate | z";
  return "ok";
};

export function CinemaView() {
  const host = useRef<HTMLDivElement>(null);
  const [, tick] = useState(0);
  useEffect(() => createScene(host.current!), []);
  useEffect(() => {
    const id = setInterval(() => tick((n) => n + 1), 200);
    const key = (e: KeyboardEvent) => {
      const el = e.target as HTMLInputElement;
      if (el.tagName === "INPUT" && el.type === "text") return;
      if (e.code === "KeyC") cinema();
      if (e.code === "KeyR") record();
      if (e.code === "Space") { e.preventDefault(); clock.playing = !clock.playing; }
      if (/^Digit[1-4]$/.test(e.code)) ui.view = +e.code.slice(5) - 1;
      if (e.code === "Escape") document.body.classList.remove("cinema");
    };
    window.addEventListener("keydown", key);
    return () => { clearInterval(id); window.removeEventListener("keydown", key); };
  }, []);
  const d = sample(clock.t), c = sample(clock.t, "natural"), run = runs.network, ctl = runs.natural;
  const probe = d ? { rc: at(d.z, d.rc, ui.z), v: at(d.z, d.v, ui.z), dp: at(d.z, d.dp, ui.z) } : null;
  const panel = () => {
    if (!d || !c || !run || !ctl || !probe) return <p>{L("Загрузка данных…", "Loading data…")}</p>;
    type F = (typeof runs)["network"] extends { f: (infer T)[] } | undefined ? T : never;
    const times = run.f.map((_, i) => i * run.step);
    const series = (title: string, f: (q: F) => number) => <Plot title={title} x={times} a={run.f.map(f)} b={ctl.f.map(f)} mark={d.t} />;
    const jump = (label: string, f: (q: F) => number) => (
      <button onClick={() => { const all = run.f.map(f); clock.t = Math.min(DURATION - 0.1, all.indexOf(Math.max(...all)) * run.step); clock.playing = false; }}>{label}</button>
    );
    const csv = () => save(new Blob(["t_s,z_m,rc_m,u_ms,deficit_pa\n" + run.f.map((q, i) => [times[i].toFixed(1), ui.z, at(d.z, q.rc, ui.z).toFixed(2), at(d.z, q.v, ui.z).toFixed(2), at(d.z, q.dp, ui.z).toFixed(2)].join()).join("\n")], { type: "text/csv" }), "probe.csv");
    const skyAt = (k: "b" | "base") => sky![k].reduce((p, q) => (q.t <= d.t ? q : p)).g;
    return (
      <>
        <button onClick={() => (clock.playing = !clock.playing)}>{clock.playing ? L("Пауза", "Pause") : L("Пуск", "Play")}</button>
        {[0.25, 1, 4].map((r) => <button key={r} aria-pressed={ui.rate === r} onClick={() => (ui.rate = r)}>×{r}</button>)}
        <input type="range" min={0} max={DURATION - 0.1} step={0.1} value={d.t} aria-label="time" onChange={(e) => (clock.t = +e.target.value)} />
        <h4>{L("Моменты", "Moments")}</h4>
        {jump(L("Макс. ветер", "Peak wind"), (q) => Math.max(...q.v))}
        {jump(L("Макс. дефицит", "Peak deficit"), (q) => Math.max(...q.dp))}
        {jump(L("Крупнейшая сеть", "Largest network"), (q) => q.s[2])}
        <h4>{L("Камера (1–4)", "Camera (1–4)")}</h4>
        {[L("Обзор", "Wide"), L("Погоня", "Chase"), L("Сверху", "Top"), L("Вблизи", "Close")].map((n, i) => <button key={i} aria-pressed={ui.view === i} onClick={() => (ui.view = i)}>{n}</button>)}
        <button onClick={cinema}>{L("Кино (C)", "Cinema (C)")}</button>
        <button onClick={() => sound.toggle()}>{L("Звук", "Sound")}</button>
        <button onClick={() => (ui.snap = true)}>{L("Фото", "Photo")}</button>
        <button onClick={record}>{recording() ? L("Стоп запись (R)", "Stop (R)") : L("Запись (R)", "Record (R)")}</button>
        <h4>{L("Режиссёр", "Director")} · {director.count()} {L("точек", "points")}</h4>
        <button onClick={director.add}>{L("+ Точка", "+ Point")}</button>
        <button disabled={director.count() < 2} onClick={() => director.play(false)}>{L("Пролёт", "Fly")}</button>
        <button disabled={director.count() < 2} onClick={() => director.play(true)}>{L("Пролёт с записью", "Fly and record")}</button>
        <button onClick={() => director.clear()}>{L("Очистить", "Clear")}</button>
        <h4>{L("Инженерный вид (по данным)", "Engineering view (data)")}</h4>
        <button aria-pressed={ui.eng} onClick={() => (ui.eng = !ui.eng)}>{L("Включить", "Enable")}</button>
        <button onClick={() => (ui.color = ui.color === "v" ? "dp" : "v")}>{ui.color === "v" ? L("Цвет: скорость", "Colour: speed") : L("Цвет: давление", "Colour: pressure")}</button>
        <button onClick={() => (ui.gltf = true)}>{L("Экспорт glTF", "Export glTF")}</button>
        {ui.eng && <>
          <p>{L("Синий", "Blue")} {ui.range[0].toFixed(1)} → {L("красный", "red")} {ui.range[1].toFixed(1)} {ui.color === "v" ? "m/s" : "Pa"}. {L("Разрез", "Cutaway")}:</p>
          <input type="range" min={0} max={0.75} step={0.01} value={ui.cut} aria-label="cutaway" onChange={(e) => (ui.cut = +e.target.value)} />
        </>}
        <h4>{L("Художественный слой (не расчёт)", "Art layer (not computed)")}</h4>
        <button aria-pressed={ui.art} onClick={() => (ui.art = !ui.art)}>{L("Мир и обломки", "World and debris")}</button>
        <h4>{L("Слои", "Layers")}</h4>
        {(["wall", "flow", "rain"] as const).map((k) => <button key={k} aria-pressed={ui[k]} onClick={() => (ui[k] = !ui[k])}>{{ wall: L("Сеть", "Network"), flow: L("Поток", "Flow"), rain: L("Дождь", "Rain") }[k]}</button>)}
        <h4>{L("Зонд на высоте", "Probe at height")} {ui.z.toFixed(0)} {L("м", "m")}</h4>
        <input type="range" min={6} max={460} value={ui.z} aria-label="height" onChange={(e) => (ui.z = +e.target.value)} />
        <p>r_c {probe.rc.toFixed(1)} m · u_θ {probe.v.toFixed(1)} m/s · Δp {probe.dp.toFixed(0)} Pa <button onClick={csv}>CSV</button></p>
        <p>{L("Узлы", "Nodes")} {d.s[0]} · {L("компоненты", "components")} {d.s[1]} · {L("крупнейшая", "largest")} {d.s[2]}<br />{L("Сплошная: модель. Пунктир: контроль.", "Solid: model. Dashed: control.")}</p>
        {series(L("u_θ у зонда во времени", "u_θ at probe over time"), (q) => at(d.z, q.v, ui.z))}
        {series(L("Дефицит у зонда", "Deficit at probe"), (q) => at(d.z, q.dp, ui.z))}
        {series(L("Крупнейшая компонента", "Largest component"), (q) => q.s[2])}
        {series(L("Кинетическая энергия, МДж", "Kinetic energy, MJ"), (q) => q.s[4] / 1e6)}
        <Plot title={L("r_c по высоте, м", "r_c by height, m")} x={d.z} a={d.rc} b={c.rc} />
        <Plot title={L("u_θ по высоте, м/с", "u_θ by height, m/s")} x={d.z} a={d.v} b={c.v} />
        <Plot title={L("Дефицит по высоте, Па", "Deficit by height, Pa")} x={d.z} a={d.dp} b={c.dp} />
        {sky && <Plot title={L("Верхний слой (отдельный опыт, 18 с): Γ", "Upper layer (separate run, 18 s): Γ")} x={sky.z} a={skyAt("b")} b={skyAt("base")} />}
      </>
    );
  };
  return (
    <>
      <div ref={host} className="scene" />
      <h1>Tornado Lab</h1>
      <aside><button onClick={toggleLang}>{lang === "ru" ? "EN" : "RU"}</button>{panel()}</aside>
      <Console params={d && probe ? { time: d.t.toFixed(1), rate: ui.rate, z: ui.z, ...probe } : {}} setParam={set} />
      {d && <footer>t = {d.t.toFixed(1)} s · r_c = {d.rc[3].toFixed(1)} m · u_θ max = {Math.max(...d.v).toFixed(1)} m/s</footer>}
    </>
  );
}
