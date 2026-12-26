/**
 * Certificate: the FFT against a naive DFT and the inverse transform against
 * the identity. The spectral engine is only as trustworthy as its transform.
 */
import { fft2, fft3, plan } from "./fft";
import type { SelfTest } from "./selftest.types";

function naiveDft(re: Float64Array, im: Float64Array): { re: Float64Array; im: Float64Array } {
  const n = re.length;
  const or_ = new Float64Array(n);
  const oi = new Float64Array(n);
  for (let k = 0; k < n; k++) {
    let sr = 0;
    let si = 0;
    for (let j = 0; j < n; j++) {
      const a = (-2 * Math.PI * j * k) / n;
      const c = Math.cos(a);
      const s = Math.sin(a);
      sr += re[j] * c - im[j] * s;
      si += re[j] * s + im[j] * c;
    }
    or_[k] = sr;
    oi[k] = si;
  }
  return { re: or_, im: oi };
}

export const fftSelfTest: SelfTest = {
  name: "fft: transform against the naive DFT, round-trip identity",
  run() {
    const out: { name: string; ok: boolean; detail: string }[] = [];

    let worstDft = 0;
    for (const n of [4, 8, 16, 32]) {
      const re = new Float64Array(n);
      const im = new Float64Array(n);
      for (let i = 0; i < n; i++) {
        re[i] = Math.sin(i * 1.7) + 0.3 * Math.cos(i * 0.41);
        im[i] = Math.cos(i * 2.3);
      }
      const ref = naiveDft(re, im);
      const gr = new Float64Array(re);
      const gi = new Float64Array(im);
      plan(n).transform(gr, gi, false);
      for (let i = 0; i < n; i++) {
        worstDft = Math.max(worstDft, Math.abs(gr[i] - ref.re[i]), Math.abs(gi[i] - ref.im[i]));
      }
    }
    out.push({
      name: "forward transform equals the naive DFT (n = 4, 8, 16, 32)",
      ok: worstDft < 1e-10,
      detail: `max abs error ${worstDft.toExponential(3)}`,
    });

    let worstRt = 0;
    for (const n of [8, 16, 32, 64]) {
      const re = new Float64Array(n * n);
      const im = new Float64Array(n * n);
      for (let i = 0; i < n * n; i++) {
        re[i] = Math.sin(i * 0.013) + Math.cos(i * 0.007);
        im[i] = Math.sin(i * 0.021) * 0.5;
      }
      const orig = Float64Array.from(re);
      fft2(re, im, n, false);
      fft2(re, im, n, true);
      for (let i = 0; i < n * n; i++) worstRt = Math.max(worstRt, Math.abs(re[i] - orig[i]));
    }
    out.push({
      name: "2-D round trip is the identity",
      ok: worstRt < 1e-12,
      detail: `max abs error ${worstRt.toExponential(3)}`,
    });

    let worstRt3 = 0;
    const n3 = 16;
    const re3 = new Float64Array(n3 ** 3);
    const im3 = new Float64Array(n3 ** 3);
    for (let i = 0; i < re3.length; i++) re3[i] = Math.sin(i * 0.0031) + Math.cos(i * 0.0017);
    const orig3 = Float64Array.from(re3);
    fft3(re3, im3, n3, false);
    fft3(re3, im3, n3, true);
    for (let i = 0; i < re3.length; i++) worstRt3 = Math.max(worstRt3, Math.abs(re3[i] - orig3[i]));
    out.push({
      name: "3-D round trip is the identity (16^3)",
      ok: worstRt3 < 1e-11,
      detail: `max abs error ${worstRt3.toExponential(3)}`,
    });

    return out;
  },
};
