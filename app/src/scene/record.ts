export function save(blob: Blob, name: string) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
let rec: MediaRecorder | null = null;
export const recording = () => !!rec;
export function record() {
  if (rec) { rec.stop(); rec = null; return; }
  const canvas = document.querySelector<HTMLCanvasElement>(".scene canvas");
  if (!canvas || !window.MediaRecorder) return;
  const parts: Blob[] = [], r = new MediaRecorder(canvas.captureStream(30), { videoBitsPerSecond: 12e6 });
  r.ondataavailable = (e) => parts.push(e.data);
  r.onstop = () => save(new Blob(parts, { type: r.mimeType }), r.mimeType.includes("mp4") ? "tornado.mp4" : "tornado.webm");
  r.start();
  rec = r;
}
