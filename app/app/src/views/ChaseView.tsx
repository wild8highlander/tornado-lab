/**
 * The chase view: the playable scene and its HUD.
 */
import { useEffect, useRef, useState } from "react";
import { createChase, type ChaseState, type ChaseHandle } from "../game/chase";
import { ChaseHud } from "../game/hud";

const EMPTY: ChaseState = {
  x: 0,
  z: 0,
  r: 0,
  dp0: 0,
  u0: 0,
  core: 0,
  speed: 0,
  heading: 0,
  wind: 0,
  deficit: 0,
  stress: 0,
  time: 0,
  score: 0,
  best: 1,
  launches: 0,
  status: "running",
  banked: [],
  sonde: null,
  reference: { z: [], rc: [], u: [], dp: [] },
};

export function ChaseView() {
  const host = useRef<HTMLDivElement>(null);
  const handle = useRef<ChaseHandle | null>(null);
  const [state, setState] = useState<ChaseState>(EMPTY);
  useEffect(() => {
    const el = host.current;
    if (!el) return;
    const chase = createChase(el, setState);
    handle.current = chase;
    return () => {
      handle.current = null;
      chase.dispose();
    };
  }, []);
  return (
    <>
      <div ref={host} className="scene chase-scene" />
      <ChaseHud state={state} />
    </>
  );
}
