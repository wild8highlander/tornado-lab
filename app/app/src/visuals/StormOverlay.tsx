/**
 * The outer visual skin of the console.
 *
 * The storm is painted on a canvas above every mode: a cumulonimbus ceiling
 * over the upper band, rain over the whole frame, a lightning bolt down to
 * the prairie and a screen-wide flash. The film grain and the vignette are
 * plain CSS layers on top of it.
 *
 * The intensity follows the mode -- the data modes carry the full storm, the
 * 3-D cinema keeps its own sky and only gets the rain.
 */
import { useEffect, useMemo, useRef } from "react";
import { createStorm, STORM_PRESETS, type StormHandle } from "./storm";

/** a small tile of film grain, baked once per session */
function grainTile(): string {
  const size = 96;
  const canvas = document.createElement("canvas");
  canvas.width = size;
  canvas.height = size;
  const ctx = canvas.getContext("2d")!;
  const img = ctx.createImageData(size, size);
  for (let i = 0; i < img.data.length; i += 4) {
    const v = 104 + Math.random() * 96;
    img.data[i] = v;
    img.data[i + 1] = v;
    img.data[i + 2] = v;
    img.data[i + 3] = 255;
  }
  ctx.putImageData(img, 0, 0);
  return canvas.toDataURL("image/png");
}

export function StormOverlay({ mode, enabled }: { mode: string; enabled: boolean }) {
  const canvas = useRef<HTMLCanvasElement>(null);
  const handle = useRef<StormHandle | null>(null);
  const grain = useMemo(() => grainTile(), []);

  useEffect(() => {
    const el = canvas.current;
    if (!el || !enabled) return;
    const storm = createStorm(el);
    handle.current = storm;
    // the scenery belongs to the working surface, not to the inspector
    const stage = document.querySelector(".stage") as HTMLElement | null;
    const sync = () => {
      const r = stage?.getBoundingClientRect();
      storm.setWindow(
        r
          ? { left: r.left, top: r.top, width: r.width, height: r.height }
          : { left: 0, top: 0, width: window.innerWidth, height: window.innerHeight },
      );
    };
    sync();
    const observer = new ResizeObserver(sync);
    if (stage) observer.observe(stage);
    window.addEventListener("resize", sync);
    return () => {
      observer.disconnect();
      window.removeEventListener("resize", sync);
      handle.current = null;
      storm.dispose();
    };
  }, [enabled]);

  useEffect(() => {
    handle.current?.setPreset(STORM_PRESETS[mode] ?? STORM_PRESETS.field);
  }, [mode, enabled]);

  if (!enabled) return null;
  return (
    <div className="storm" aria-hidden="true">
      <canvas ref={canvas} className="storm-canvas" />
      <div className="storm-grain" style={{ backgroundImage: `url(${grain})` }} />
      <div className="storm-vignette" />
    </div>
  );
}
