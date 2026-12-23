import { useEffect, useRef } from "react";
import { createScene, type SceneHandle, type SceneModel } from "../scene/scene";

export function SceneCanvas({ modelRef }: { modelRef: React.RefObject<SceneModel> }) {
  const hostRef = useRef<HTMLDivElement>(null);
  useEffect(() => {
    const host = hostRef.current;
    if (!host) return;
    const scene: SceneHandle = createScene(host, modelRef);
    return () => scene.dispose();
  }, [modelRef]);
  return <div ref={hostRef} className="scene-host" />;
}

/** Small canvas line chart (Kelvin band / Rayleigh profile). */
export function ChartLine({
  series,
  yZero = true,
  height = 120,
}: {
  series: { points: [number, number][]; color: string; label?: string }[];
  yZero?: boolean;
  height?: number;
}) {
  const ref = useRef<HTMLCanvasElement>(null);
  useEffect(() => {
    const canvas = ref.current;
    if (!canvas) return;
    const parent = canvas.parentElement!;
    const w = parent.clientWidth;
    const h = height;
    canvas.width = w * window.devicePixelRatio;
    canvas.height = h * window.devicePixelRatio;
    canvas.style.width = `${w}px`;
    canvas.style.height = `${h}px`;
    const ctx = canvas.getContext("2d")!;
    ctx.scale(window.devicePixelRatio, window.devicePixelRatio);
    ctx.clearRect(0, 0, w, h);
    const all = series.flatMap((s) => s.points);
    const xs = all.map((p) => p[0]);
    const ys = all.map((p) => p[1]);
    const xMin = Math.min(...xs);
    const xMax = Math.max(...xs);
    const yMin = Math.min(...ys, yZero ? 0 : Number.POSITIVE_INFINITY);
    const yMax = Math.max(...ys, yZero ? 0 : Number.NEGATIVE_INFINITY);
    const px = (x: number) => 34 + ((x - xMin) / (xMax - xMin || 1)) * (w - 40);
    const py = (y: number) => 8 + (1 - (y - yMin) / (yMax - yMin || 1)) * (h - 22);
    ctx.strokeStyle = "rgba(160,170,180,0.35)";
    ctx.lineWidth = 1;
    if (yZero && yMin < 0 && yMax > 0) {
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.moveTo(34, py(0));
      ctx.lineTo(w - 6, py(0));
      ctx.stroke();
      ctx.setLineDash([]);
    }
    for (const s of series) {
      ctx.strokeStyle = s.color;
      ctx.lineWidth = 1.8;
      ctx.beginPath();
      s.points.forEach(([x, y], i) => {
        if (i === 0) ctx.moveTo(px(x), py(y));
        else ctx.lineTo(px(x), py(y));
      });
      ctx.stroke();
    }
    // axis labels
    ctx.fillStyle = "rgba(160,170,180,0.8)";
    ctx.font = "10px 'IBM Plex Sans', sans-serif";
    ctx.fillText(fmtNum(xMax), 34, h - 2);
    ctx.fillText(fmtNum(xMin), 30, 10);
  }, [series, yZero, height]);
  return <canvas ref={ref} />;
}

function fmtNum(v: number): string {
  if (Math.abs(v) >= 100) return v.toFixed(0);
  if (Math.abs(v) >= 1) return v.toFixed(1);
  return v.toExponential(1);
}
