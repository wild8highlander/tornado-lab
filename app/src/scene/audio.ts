/** Procedural storm sound (no audio files): wind, plus thunder on each strike. */
let ctx: AudioContext | null = null;
let noise: AudioBuffer | null = null;

function chain(ac: AudioContext, type: BiquadFilterType, freq: number) {
  const src = ac.createBufferSource();
  src.buffer = noise;
  src.loop = true;
  const filter = ac.createBiquadFilter();
  filter.type = type;
  filter.frequency.value = freq;
  const gain = ac.createGain();
  src.connect(filter).connect(gain).connect(ac.destination);
  return { src, filter, gain };
}

export function toggleSound(): boolean {
  if (ctx) { void ctx.close(); ctx = null; return false; }
  const ac = new AudioContext();
  ctx = ac;
  noise = ac.createBuffer(1, ac.sampleRate * 4, ac.sampleRate);
  const data = noise.getChannelData(0);
  let v = 0;
  for (let i = 0; i < data.length; i += 1) {
    v = (v + 0.02 * (Math.random() * 2 - 1)) / 1.02;
    data[i] = v * 3.5;
  }
  const wind = chain(ac, "bandpass", 320);
  wind.gain.gain.value = 0.6;
  const lfo = ac.createOscillator();
  lfo.frequency.value = 0.13;
  const depth = ac.createGain();
  depth.gain.value = 170;
  lfo.connect(depth).connect(wind.filter.frequency);
  lfo.start();
  wind.src.start();
  return true;
}

export function thunder(): void {
  if (!ctx) return;
  const t = ctx.currentTime + 0.3 + Math.random();
  const { src, filter, gain } = chain(ctx, "lowpass", 900);
  filter.frequency.setValueAtTime(900, t);
  filter.frequency.exponentialRampToValueAtTime(70, t + 2);
  gain.gain.value = 0;
  gain.gain.setValueAtTime(0.001, t);
  gain.gain.exponentialRampToValueAtTime(1.8, t + 0.08);
  gain.gain.exponentialRampToValueAtTime(0.001, t + 3.5);
  src.start(t);
  src.stop(t + 3.6);
}
