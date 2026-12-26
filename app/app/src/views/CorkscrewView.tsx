/**
 * The corkscrew: the analytic layer of the master equation.
 *
 * A live drawing of the two-cylinder corkscrew -- the tilted axis wound onto
 * the trunk by the differential rotation (letter W), the conical envelope
 * (T2), the chiral coupling (H) and the Kelvin tie-in (K). Nothing here is
 * interpolated: every curve is the closed form of lab/master_equation.py.
 */
import { useEffect, useMemo, useRef, useState } from "react";
import {
  defaultCorkscrewParams,
  gamma2,
  helixWavenumber,
  lateralCoreRadius,
  precessionOmega,
  straightAxisOffset,
  thrustRatio,
  chirality,
  braggResonanceKelvin,
  helixLength,
  kelvinLiaOmega,
  meanChirality,
  pumpingVelocity,
} from "../physics/corkscrew";
import { KeyValue, Panel, Row, Slider, fmt } from "../ui/kit";

const W = 520;
const H = 420;

export function CorkscrewView() {
  const p0 = defaultCorkscrewParams();
  const [alpha, setAlpha] = useState(p0.alphaDeg);
  const [hand, setHand] = useState(1);
  const [phase, setPhase] = useState(0);
  const raf = useRef(0);

  const p = useMemo(
    () => ({ ...p0, alphaDeg: alpha, handedness: hand }),
    [p0, alpha, hand],
  );

  useEffect(() => {
    const tick = () => {
      raf.current = requestAnimationFrame(tick);
      setPhase((v) => v + 0.004);
    };
    raf.current = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(raf.current);
  }, []);

  const kh = helixWavenumber(p);
  const omegaP = precessionOmega(p);
  const t = (phase * 6) / omegaP;
  const scale = Math.min(W / 2 / (p.H * Math.tan((alpha * Math.PI) / 180) + 260), (H - 60) / p.H);
  // slow rotation of the viewing angle: the thread reads as a screw, not a wave
  const viewAngle = 0.55 + phase * 0.35;

  // sample the helix
  const N = 220;
  const pts: { x: number; y: number; z: number; depth: number }[] = [];
  for (let i = 0; i <= N; i++) {
    const z = (i / N) * p.H;
    const rho = straightAxisOffset(z, p);
    const psi = p.handedness * (kh * z - omegaP * t);
    const view = psi + viewAngle;
    pts.push({
      x: W / 2 + rho * Math.cos(view) * scale,
      y: H - 40 - z * scale,
      z,
      depth: rho * Math.sin(view),
    });
  }

  // depth-sorted segments: the far turns are drawn first
  const segs = pts.slice(0, -1).map((q, i) => ({
    a: q,
    b: pts[i + 1],
    depth: (q.depth + pts[i + 1].depth) / 2,
  }));
  segs.sort((x, y) => x.depth - y.depth);

  const sliceZ = 300;
  const sliceRho = straightAxisOffset(sliceZ, p);
  const slicePsi = p.handedness * (kh * sliceZ - omegaP * t);
  const sliceX = W / 2 + sliceRho * Math.cos(slicePsi + viewAngle) * scale;
  const sliceY = H - 40 - sliceZ * scale;

  const profile = buildProfile(p.H);

  return (
    <div className="cork-stage">
      <div className="cork-canvas">
        <svg viewBox={"0 0 " + W + " " + H} className="cork-svg">
          <defs>
            <radialGradient id="vortexGlow">
              <stop offset="0%" stopColor="#ffb14a" stopOpacity="0.85" />
              <stop offset="100%" stopColor="#ffb14a" stopOpacity="0" />
            </radialGradient>
            <linearGradient id="threadGrad" x1="0" y1="1" x2="0" y2="0">
              <stop offset="0%" stopColor="#6fd3ff" />
              <stop offset="100%" stopColor="#d9b3ff" />
            </linearGradient>
          </defs>

          <ellipse
            cx={W / 2}
            cy={H - 40}
            rx={p.R1 * scale * 2.6}
            ry={p.R1 * scale * 0.7}
            fill="none"
            stroke="#ffffff18"
            strokeWidth="1"
          />
          <line
            x1={W / 2}
            y1={H - 40}
            x2={W / 2}
            y2={H - 40 - p.H * scale}
            stroke="#ffffff2e"
            strokeWidth="1.5"
          />
          <text x={W / 2 + 6} y={H - 44 - p.H * scale} className="cork-label">
            trunk axis
          </text>

          {segs.map((s, i) => {
            const t01 = (s.depth / Math.max(p.H * Math.tan((alpha * Math.PI) / 180), 1) + 1) / 2;
            const op = 0.22 + 0.78 * t01;
            return (
              <line
                key={i}
                x1={s.a.x}
                y1={s.a.y}
                x2={s.b.x}
                y2={s.b.y}
                stroke="url(#threadGrad)"
                strokeWidth={(0.9 + 2.1 * t01).toFixed(2)}
                strokeOpacity={op.toFixed(3)}
                strokeLinecap="round"
              />
            );
          })}

          <circle cx={sliceX} cy={sliceY} r="22" fill="url(#vortexGlow)" />
          <circle cx={sliceX} cy={sliceY} r="4" fill="#fff2dd" />
          <line
            x1={W / 2}
            y1={sliceY}
            x2={sliceX}
            y2={sliceY}
            stroke="#ffb14a55"
            strokeDasharray="3 4"
          />
          <text x={W / 2 + 8} y={sliceY - 8} className="cork-label amber">
            companion on A2(z,t)
          </text>

          {profile.envelope.map((e, i) => (
            <line
              key={i}
              x1={W / 2 + e.x * scale}
              y1={H - 40 - e.z * scale}
              x2={W / 2 + e.x * scale}
              y2={H - 40 - (e.z + 1) * scale}
              stroke="#8ef0a8"
              strokeWidth="2"
              strokeOpacity="0.8"
            />
          ))}
        </svg>
        <div className="cork-hint">
          Two-cylinder corkscrew -- field, axes, cores, phase, envelope
        </div>
      </div>

      <div className="cork-side">
        <Panel title="Controls">
          <Slider
            label="tilt alpha"
            value={alpha}
            min={0}
            max={25}
            step={0.25}
            unit=" deg"
            onChange={setAlpha}
          />
          <Slider
            label="handedness sigma"
            value={hand}
            min={-1}
            max={1}
            step={2}
            onChange={setHand}
          />
          <Row>
            <span className="field-label">t = {fmt(t, 1)} s</span>
          </Row>
        </Panel>

        <Panel title="Letters">
          <KeyValue k="W  Omega_p" v={fmt(omegaP, 6) + " rad/s"} />
          <KeyValue k="W  T_wobble" v={fmt((2 * Math.PI) / omegaP, 3) + " s"} />
          <KeyValue k="H  k_h" v={fmt(kh, 6) + " rad/m"} />
          <KeyValue k="H  chi_mean" v={fmt(meanChirality(p), 6)} />
          <KeyValue k="H  chi_max" v="0.5 at z/H = 0.5" />
          <KeyValue k="H  cot(beta)" v="2 z / H" />
          <KeyValue k="T2  slope" v={fmt(Math.tan((alpha * Math.PI) / 180), 6)} />
          <KeyValue k="T2  L_helix" v={fmt(helixLength(p), 2) + " m"} />
          <KeyValue k="G1 / G2" v={fmt(p.gamma1, 0) + " / " + fmt(gamma2(p), 1)} />
          <KeyValue k="K  omega_1" v={fmt(kelvinLiaOmega(1), 6) + " rad/s"} />
          <KeyValue k="K  n_res" v={fmt(braggResonanceKelvin(p), 4)} />
        </Panel>

        <Panel title="Profiles">
          <ProfileChart
            title="chi(z) = 2Hz/(4z^2+H^2)"
            data={profile.chi}
            color="#d9b3ff"
            max={0.5}
          />
          <ProfileChart
            title="cot(beta(z)) = 2z/H"
            data={profile.cot}
            color="#6fd3ff"
            max={2}
          />
          <ProfileChart
            title="w_cs(z) pumping"
            data={profile.pump}
            color="#ffb14a"
            max={Math.max(...profile.pump.map(Math.abs))}
          />
          <KeyValue
            k="R_c2(z,t)"
            v={fmt(lateralCoreRadius(sliceZ, p, t), 2) + " m"}
          />
          <KeyValue k="rho(z)" v={fmt(straightAxisOffset(sliceZ, p), 2) + " m"} />
          <KeyValue k="chiral pump" v={fmt(pumpingVelocity(sliceZ, p, t), 3) + " m/s"} />
          <KeyValue k="thrust ratio" v={fmt(thrustRatio(sliceZ, p), 4)} />
        </Panel>
      </div>
    </div>
  );
}

function buildProfile(height: number) {
  const N = 120;
  const chi: number[] = [];
  const cot: number[] = [];
  const pump: number[] = [];
  const envelope: { z: number; x: number }[] = [];
  const p = defaultCorkscrewParams();
  for (let i = 0; i <= N; i++) {
    const z = (i / N) * height;
    chi.push(chirality(z, p));
    cot.push(thrustRatio(z, p));
    pump.push(pumpingVelocity(z, p, 0));
    envelope.push({ z, x: straightAxisOffset(z, p) + lateralCoreRadius(z, p, 0) });
  }
  return { chi, cot, pump, envelope };
}

function ProfileChart({
  title,
  data,
  color,
  max,
}: {
  title: string;
  data: number[];
  color: string;
  max: number;
}) {
  const w = 300;
  const h = 46;
  const lo = Math.min(...data);
  const hi = Math.max(...data);
  const span = Math.max(Math.abs(hi), Math.abs(lo), max * 0.2);
  const px = (i: number) => (i / Math.max(data.length - 1, 1)) * w;
  const py = (v: number) => h / 2 - (v / span) * (h / 2 - 3);
  const d = data.map((v, i) => (i === 0 ? "M" : "L") + px(i).toFixed(1) + " " + py(v).toFixed(1)).join(" ");
  return (
    <div className="profile">
      <span className="chart-label">{title}</span>
      <svg viewBox={"0 0 " + w + " " + h} preserveAspectRatio="none">
        <line x1="0" y1={h / 2} x2={w} y2={h / 2} stroke="#ffffff14" strokeWidth="1" />
        <path d={d} fill="none" stroke={color} strokeWidth="1.5" vectorEffect="non-scaling-stroke" />
      </svg>
    </div>
  );
}
