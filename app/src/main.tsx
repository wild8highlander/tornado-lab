import { StrictMode } from "react";
import { createRoot } from "react-dom/client";
import { useRef } from "react";
import "./styles.css";
import "./cinematic.css";
import { LabApp } from "./components/LabApp";
import type { SceneModel } from "./scene/scene";
import { DEFAULT_MASTER_CONTROLS } from "./physics/masterEquation";

function Root() {
  const modelRef = useRef<SceneModel>({
    time: 0,
    nTheta: 4,
    cN: 1,
    w0: 3,
    gamma: 0.0013728838912813,
    showSteel: true,
    radar: false,
    rain: true,
    playing: false,
    quality: "high",
    masterControls: { ...DEFAULT_MASTER_CONTROLS },
  });
  return <LabApp modelRef={modelRef} />;
}

createRoot(document.getElementById("root")!).render(
  <StrictMode>
    <Root />
  </StrictMode>,
);
