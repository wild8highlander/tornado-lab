/** Artistic sound, not acoustics: wind follows peak speed, thunder follows lightning. */
let ctx: AudioContext | null = null, buf: AudioBuffer, gain: GainNode, filter: BiquadFilterNode;
function voice(a: AudioContext) {
  const src = a.createBufferSource(), f = a.createBiquadFilter(), g = a.createGain();
  src.buffer = buf;
  src.loop = true;
  g.gain.value = 0;
  src.connect(f).connect(g).connect(a.destination);
  src.start();
  return { src, f, g };
}
export const sound = {
  toggle() {
    if (ctx) { void ctx.close(); ctx = null; return; }
    ctx = new AudioContext();
    buf = ctx.createBuffer(1, ctx.sampleRate * 3, ctx.sampleRate);
    const d = buf.getChannelData(0);
    for (let i = 0, y = 0; i < d.length; i++) { y = (y + 0.02 * (Math.random() * 2 - 1)) / 1.02; d[i] = y * 3.5; }
    ({ f: filter, g: gain } = voice(ctx));
  },
  wind(v: number) {
    if (!ctx) return;
    filter.frequency.setTargetAtTime(150 + v * 20, ctx.currentTime, 0.3);
    gain.gain.setTargetAtTime(Math.min(0.6, v / 50), ctx.currentTime, 0.3);
  },
  thunder() {
    if (!ctx) return;
    const t = ctx.currentTime + 0.5, x = voice(ctx);
    x.f.frequency.value = 120;
    x.g.gain.setValueAtTime(1, t);
    x.g.gain.exponentialRampToValueAtTime(0.01, t + 2.5);
    x.src.stop(t + 2.5);
  },
};
