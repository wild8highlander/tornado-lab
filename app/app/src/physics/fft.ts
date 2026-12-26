/**
 * Radix-2 complex FFT on strided lines.
 *
 * The browser engine needs 1D/2D/3D spectral transforms at interactive speed.
 * This is a plain iterative Cooley-Tukey implementation over Float64Array with
 * precomputed twiddle factors and bit-reversal tables, matching the numpy
 * `fft` convention used by the Python solver:
 *
 *   f_hat[k] = sum_j f[j] exp(-2 pi i j k / n)      (forward)
 *   f[j]     = (1/n) sum_k f_hat[k] exp(+2 pi i j k / n)   (inverse)
 *
 * A numpy `fftn` over axes (1,2,3) is reproduced by transforming every line
 * along the fastest axis first, then the next, then the slowest.
 */
export class FFT1D {
  readonly n: number;
  private readonly cos: Float64Array;
  private readonly sin: Float64Array;
  private readonly rev: Uint32Array;
  private readonly tr: Float64Array;
  private readonly ti: Float64Array;

  constructor(n: number) {
    if (n < 2 || (n & (n - 1)) !== 0) throw new Error(`FFT size must be a power of two, got ${n}`);
    this.n = n;
    this.cos = new Float64Array(n / 2);
    this.sin = new Float64Array(n / 2);
    for (let k = 0; k < n / 2; k++) {
      this.cos[k] = Math.cos((2 * Math.PI * k) / n);
      this.sin[k] = Math.sin((2 * Math.PI * k) / n);
    }
    this.rev = new Uint32Array(n);
    const bits = Math.log2(n) | 0;
    for (let i = 0; i < n; i++) {
      let r = 0;
      for (let b = 0; b < bits; b++) if (i & (1 << b)) r |= 1 << (bits - 1 - b);
      this.rev[i] = r;
    }
    this.tr = new Float64Array(n);
    this.ti = new Float64Array(n);
  }

  /**
   * Transform one strided line of `re`/`im` in place.
   * @param stride distance between consecutive samples
   * @param offset index of the first sample
   * @param inverse true for the inverse (conjugated) transform
   */
  line(re: Float64Array, im: Float64Array, stride: number, offset: number, inverse: boolean): void {
    const n = this.n;
    const { rev, cos, sin, tr, ti } = this;
    const sgn = inverse ? -1 : 1;
    for (let i = 0; i < n; i++) {
      const j = rev[i];
      tr[i] = re[offset + j * stride];
      ti[i] = inverse ? -im[offset + j * stride] : im[offset + j * stride];
    }
    for (let len = 2; len <= n; len <<= 1) {
      const half = len >> 1;
      const step = n / len;
      for (let i = 0; i < n; i += len) {
        for (let j = 0; j < half; j++) {
          const c = cos[j * step];
          const s = sin[j * step];
          const a = i + j;
          const b = i + j + half;
          const br = tr[b];
          const bi = ti[b];
          const wr = c * br + s * bi;
          const wi = c * bi - s * br;
          tr[b] = tr[a] - wr;
          ti[b] = ti[a] - wi;
          tr[a] += wr;
          ti[a] += wi;
        }
      }
    }
    // The gather applied the bit-reversal permutation; after the butterflies
    // the transform is in natural order, so the scatter is the identity map.
    const scale = inverse ? 1 / n : 1;
    for (let i = 0; i < n; i++) {
      re[offset + i * stride] = tr[i] * scale;
      im[offset + i * stride] = inverse ? -ti[i] * scale : ti[i] * scale;
    }
    void sgn;
  }

  /** 1-D transform of a packed array (stride 1). */
  transform(re: Float64Array, im: Float64Array, inverse = false): void {
    this.line(re, im, 1, 0, inverse);
  }
}

/** Cache of FFT plans so repeated transforms of the same size are cheap. */
const plans = new Map<number, FFT1D>();
export function plan(n: number): FFT1D {
  let p = plans.get(n);
  if (!p) {
    p = new FFT1D(n);
    plans.set(n, p);
  }
  return p;
}

/**
 * 2-D transform of an `n x n` field stored row-major (`index = i*n + j`).
 * Transforms along j first (stride 1), then along i (stride n).
 */
export function fft2(
  re: Float64Array,
  im: Float64Array,
  n: number,
  inverse = false,
): void {
  const p = plan(n);
  for (let i = 0; i < n; i++) p.line(re, im, 1, i * n, inverse);
  for (let j = 0; j < n; j++) p.line(re, im, n, j, inverse);
}

/**
 * 3-D transform of an `n x n x n` field stored row-major
 * (`index = (i*n + j)*n + k`). Fastest axis first, as in numpy `fftn`.
 */
export function fft3(
  re: Float64Array,
  im: Float64Array,
  n: number,
  inverse = false,
): void {
  const p = plan(n);
  const n2 = n * n;
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) p.line(re, im, 1, i * n2 + j * n, inverse);
  }
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < n; k++) p.line(re, im, n, i * n2 + k, inverse);
  }
  for (let j = 0; j < n; j++) {
    for (let k = 0; k < n; k++) p.line(re, im, n2, j * n + k, inverse);
  }
}
