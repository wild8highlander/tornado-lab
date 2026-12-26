/**
 * The interface kit: the small, reusable pieces of the Tornado Lab console.
 *
 * One visual language for the whole product -- thin rules, tabular numerals,
 * a single amber accent, and typography that stays out of the way of the
 * physics.
 */
import { useId, type ReactNode } from "react";

/* ------------------------------------------------------------------ */
/* Panel                                                               */
/* ------------------------------------------------------------------ */

export function Panel({
  title,
  hint,
  right,
  children,
  dense,
}: {
  title: string;
  hint?: string;
  right?: ReactNode;
  children?: ReactNode;
  dense?: boolean;
}) {
  return (
    <section className={"panel" + (dense ? " panel-dense" : "")}>
      <header className="panel-head">
        <h3>
          {title}
          {hint ? <em>{hint}</em> : null}
        </h3>
        {right ? <div className="panel-right">{right}</div> : null}
      </header>
      <div className="panel-body">{children}</div>
    </section>
  );
}

/* ------------------------------------------------------------------ */
/* Stat                                                                */
/* ------------------------------------------------------------------ */

export function Stat({
  label,
  value,
  unit,
  tone,
  title,
}: {
  label: string;
  value: string | number;
  unit?: string;
  tone?: "ok" | "warn" | "hot";
  title?: string;
}) {
  return (
    <div className={"stat" + (tone ? " stat-" + tone : "")} title={title}>
      <span className="stat-label">{label}</span>
      <span className="stat-value">
        {value}
        {unit ? <i>{unit}</i> : null}
      </span>
    </div>
  );
}

/* ------------------------------------------------------------------ */
/* Slider                                                              */
/* ------------------------------------------------------------------ */

export function Slider({
  label,
  value,
  min,
  max,
  step,
  unit,
  format,
  onChange,
  disabled,
}: {
  label: string;
  value: number;
  min: number;
  max: number;
  step: number;
  unit?: string;
  format?: (v: number) => string;
  onChange: (v: number) => void;
  disabled?: boolean;
}) {
  const id = useId();
  const shown = format ? format(value) : String(value);
  return (
    <label className={"slider" + (disabled ? " is-disabled" : "")} htmlFor={id}>
      <span className="slider-head">
        <span>{label}</span>
        <b>
          {shown}
          {unit ? <i>{unit}</i> : null}
        </b>
      </span>
      <input
        id={id}
        type="range"
        min={min}
        max={max}
        step={step}
        value={value}
        disabled={disabled}
        onChange={(e) => onChange(Number(e.target.value))}
      />
    </label>
  );
}

/* ------------------------------------------------------------------ */
/* Segmented / Toggle                                                  */
/* ------------------------------------------------------------------ */

export function Segmented<T extends string>({
  label,
  value,
  options,
  onChange,
}: {
  label?: string;
  value: T;
  options: { value: T; label: string; title?: string }[];
  onChange: (v: T) => void;
}) {
  return (
    <div className="segmented-wrap">
      {label ? <span className="field-label">{label}</span> : null}
      <div className="segmented" role="group">
        {options.map((o) => (
          <button
            key={o.value}
            type="button"
            title={o.title}
            aria-pressed={value === o.value}
            onClick={() => onChange(o.value)}
          >
            {o.label}
          </button>
        ))}
      </div>
    </div>
  );
}

export function Toggle({
  label,
  checked,
  onChange,
  title,
}: {
  label: string;
  checked: boolean;
  onChange: (v: boolean) => void;
  title?: string;
}) {
  return (
    <button
      type="button"
      className={"toggle" + (checked ? " is-on" : "")}
      aria-pressed={checked}
      title={title}
      onClick={() => onChange(!checked)}
    >
      <span className="toggle-dot" />
      <span>{label}</span>
    </button>
  );
}

/* ------------------------------------------------------------------ */
/* Badge / KeyHint                                                     */
/* ------------------------------------------------------------------ */

export function Badge({
  children,
  tone = "neutral",
  title,
}: {
  children: ReactNode;
  tone?: "neutral" | "ok" | "warn" | "hot" | "accent";
  title?: string;
}) {
  return (
    <span className={"badge badge-" + tone} title={title}>
      {children}
    </span>
  );
}

export function KeyHint({ children }: { children: ReactNode }) {
  return <kbd className="kbd">{children}</kbd>;
}

/* ------------------------------------------------------------------ */
/* Chart                                                               */
/* ------------------------------------------------------------------ */

/**
 * A compact area chart. The series is normalised to its own range so the
 * shape of the signal always reads, whatever the units.
 */
export function Chart({
  data,
  height = 62,
  color = "#ffb14a",
  label,
  value,
  unit,
  markIndex,
  fill = true,
}: {
  data: number[];
  height?: number;
  color?: string;
  label?: string;
  value?: string | number;
  unit?: string;
  markIndex?: number;
  fill?: boolean;
}) {
  const w = 300;
  const h = height;
  const pad = 3;
  const uid = useId().replace(/:/g, "");
  if (!data.length) {
    return (
      <div className="chart">
        {label ? <span className="chart-label">{label}</span> : null}
        <svg viewBox={"0 0 " + w + " " + h} className="chart-svg" preserveAspectRatio="none" />
      </div>
    );
  }
  let lo = Infinity;
  let hi = -Infinity;
  for (const v of data) {
    if (!Number.isFinite(v)) continue;
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  if (!Number.isFinite(lo)) {
    lo = 0;
    hi = 1;
  }
  if (hi - lo < 1e-12) hi = lo + 1;
  const px = (i: number) => (i / Math.max(data.length - 1, 1)) * w;
  const py = (v: number) => h - pad - ((v - lo) / (hi - lo)) * (h - pad * 2);
  const line = data
    .map((v, i) => (i === 0 ? "M" : "L") + px(i).toFixed(2) + " " + py(v).toFixed(2))
    .join(" ");
  const area = line + " L" + w + " " + h + " L0 " + h + " Z";
  return (
    <div className="chart">
      <div className="chart-head">
        {label ? <span className="chart-label">{label}</span> : null}
        {value !== undefined ? (
          <span className="chart-value">
            {value}
            {unit ? <i>{unit}</i> : null}
          </span>
        ) : null}
      </div>
      <svg viewBox={"0 0 " + w + " " + h} className="chart-svg" preserveAspectRatio="none">
        <defs>
          <linearGradient id={"g" + uid} x1="0" y1="0" x2="0" y2="1">
            <stop offset="0%" stopColor={color} stopOpacity="0.30" />
            <stop offset="100%" stopColor={color} stopOpacity="0" />
          </linearGradient>
        </defs>
        {fill ? <path d={area} fill={"url(#g" + uid + ")"} /> : null}
        <path
          d={line}
          fill="none"
          stroke={color}
          strokeWidth="1.4"
          vectorEffect="non-scaling-stroke"
        />
        {markIndex !== undefined && markIndex >= 0 && markIndex < data.length ? (
          <line
            x1={px(markIndex)}
            x2={px(markIndex)}
            y1="0"
            y2={h}
            stroke="#ffffff"
            strokeOpacity="0.35"
            strokeWidth="1"
            vectorEffect="non-scaling-stroke"
          />
        ) : null}
      </svg>
    </div>
  );
}

/* ------------------------------------------------------------------ */
/* Misc                                                                */
/* ------------------------------------------------------------------ */

export function Row({ children }: { children: ReactNode }) {
  return <div className="row">{children}</div>;
}

export function Note({ children }: { children: ReactNode }) {
  return <p className="note">{children}</p>;
}

export function KeyValue({
  k,
  v,
  tone,
  title,
}: {
  k: string;
  v: string | number;
  tone?: "ok" | "warn" | "hot";
  title?: string;
}) {
  return (
    <div className="kv" title={title}>
      <span>{k}</span>
      <b className={tone ? "tone-" + tone : undefined}>{v}</b>
    </div>
  );
}

export function fmt(v: number, digits = 2): string {
  if (!Number.isFinite(v)) return "--";
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e6)) return v.toExponential(digits);
  return v.toFixed(digits);
}

export function fmtInt(v: number): string {
  if (!Number.isFinite(v)) return "--";
  return Math.round(v).toLocaleString("en-US");
}
