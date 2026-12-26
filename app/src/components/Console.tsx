import { useEffect, useRef, useState } from "react";
import { drive, setMult, stop, home, LIMITS, MULT, type Mult } from "../scene/drive";
import { L } from "../i18n";

const help = () => `size 3 | width 2 | height 1.5 | spin 2 | speed 3 | dust 2
go 40 -25  ${L("ехать в точку", "drive to point")}
stop, home, cinema, clear
params     ${L("текущие значения", "current values")}
set time 24 | set rate 2 | set z 150`;
const ALIAS: Record<string, string> = { размер: "size", ширина: "width", высота: "height", вращение: "spin", скорость: "speed", пыль: "dust", идти: "go", стоп: "stop", домой: "home", помощь: "help", кино: "cinema", параметры: "params", задать: "set" };
const LABEL: Record<Mult, string> = { size: "Размер", width: "Ширина", height: "Высота", spin: "Вращение", speed: "Скорость", dust: "Пыль" };
const KEYS: Record<string, string> = { ArrowUp: "up", KeyW: "up", ArrowDown: "down", KeyS: "down", ArrowLeft: "left", KeyA: "left", ArrowRight: "right", KeyD: "right", ShiftLeft: "boost", ShiftRight: "boost" };
const PAD = { up: "▲", left: "◀", down: "▼", right: "▶" };

export function Console({ params, setParam }: { params: object; setParam: (k: string, v: number) => string }) {
  const [open, setOpen] = useState(false);
  const [log, setLog] = useState([help()]);
  const [line, setLine] = useState("");
  const [, refresh] = useState(0);
  const past = useRef<string[]>([]);
  const at = useRef(0);

  useEffect(() => {
    const down = (e: KeyboardEvent) => {
      if (e.code === "Backquote") { e.preventDefault(); setOpen((o) => !o); return; }
      const el = e.target as HTMLInputElement;
      if (!KEYS[e.code] || e.ctrlKey || e.metaKey) return;
      if (el.tagName === "INPUT" && (el.type !== "range" || e.code.startsWith("Arrow"))) return;
      e.preventDefault();
      drive.keys.add(KEYS[e.code]);
    };
    const up = (e: KeyboardEvent) => { drive.keys.delete(KEYS[e.code]); };
    const blur = () => drive.keys.clear();
    window.addEventListener("keydown", down);
    window.addEventListener("keyup", up);
    window.addEventListener("blur", blur);
    return () => {
      window.removeEventListener("keydown", down);
      window.removeEventListener("keyup", up);
      window.removeEventListener("blur", blur);
    };
  }, []);

  const run = (text: string) => {
    const [raw, ...args] = text.trim().split(/\s+/);
    if (!raw) return;
    past.current.push(text);
    at.current = past.current.length;
    setLine("");
    const cmd = ALIAS[raw.toLowerCase()] ?? raw.toLowerCase();
    const nums = args.map((a) => Number(a.replace(",", ".")));
    let out = "ok";
    if (cmd in MULT) out = Number.isFinite(nums[0]) ? `${cmd} = ×${setMult(cmd as Mult, nums[0])}` : L("нужно число", "number required");
    else if (cmd === "go" && nums.length === 2 && nums.every(Number.isFinite)) drive.goal = { x: nums[0], z: nums[1] };
    else if (cmd === "stop") stop();
    else if (cmd === "home") home();
    else if (cmd === "cinema") document.body.classList.toggle("cinema");
    else if (cmd === "clear") { setLog([]); return; }
    else if (cmd === "help") out = help();
    else if (cmd === "params") out = Object.entries(params).map(([k, v]) => `${k} = ${v}`).join("\n");
    else if (cmd === "set") out = setParam(args[0], nums[1]);
    else out = `${L("неизвестная команда", "unknown command")}: ${raw} (help)`;
    setLog((l) => [...l.slice(-60), `> ${text}`, out]);
  };

  return (
    <>
      <div className="dpad">
        {(Object.keys(PAD) as (keyof typeof PAD)[]).map((d) => (
          <button key={d} className={`btn ${d}`} aria-label={d}
            onPointerDown={() => drive.keys.add(d)} onPointerUp={() => drive.keys.delete(d)}
            onPointerLeave={() => drive.keys.delete(d)} onPointerCancel={() => drive.keys.delete(d)}>{PAD[d]}</button>
        ))}
      </div>
      <div className="console">
        <button className="btn" onClick={() => setOpen((o) => !o)}>{open ? L("Скрыть консоль", "Hide console") : L("Консоль (ё)", "Console (`)")}</button>
        {open && (
          <div className="console-body">
            {(Object.keys(MULT) as Mult[]).map((k) => (
              <label key={k}>{L(LABEL[k], k)} ×{drive.m[k]}
                <input type="range" min={LIMITS[k][0]} max={LIMITS[k][1]} step={0.1} value={drive.m[k]}
                  onChange={(e) => { setMult(k, Number(e.target.value)); refresh((n) => n + 1); }} />
              </label>
            ))}
            <pre ref={(el) => { if (el) el.scrollTop = el.scrollHeight; }}>{log.join("\n")}</pre>
            <input autoFocus value={line} placeholder={L("например: size 3", "e.g. size 3")} aria-label="command"
              onChange={(e) => setLine(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === "Enter") run(line);
                if (e.key === "ArrowUp" || e.key === "ArrowDown") {
                  e.preventDefault();
                  at.current = Math.max(0, Math.min(past.current.length, at.current + (e.key === "ArrowUp" ? -1 : 1)));
                  setLine(past.current[at.current] ?? "");
                }
              }} />
          </div>
        )}
      </div>
    </>
  );
}
