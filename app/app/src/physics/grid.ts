/**
 * Spectral grids: wavenumbers, dealiasing masks and the differential
 * operators of the master equation (Leray projection, curl, divergence,
 * Laplacian).
 *
 * The conventions reproduce `tasks/solver/solver.py` exactly:
 *
 *   - domain is periodic with length `length` (2*pi for the dimensionless
 *     Python protocol, metres for the SI field);
 *   - the spectral wavenumber of index m is k = 2*pi*m / length;
 *   - the 2/3 dealiasing mask keeps |m| <= n/3;
 *   - the Leray projection removes the divergence-free-violating part:
 *     u_hat <- u_hat - k (k . u_hat) / k^2, with the k = 0 mode zeroed.
 */
import { fft2, fft3 } from "./fft";

/** Complex field: real and imaginary parts of a spectral array. */
export interface Spectrum {
  re: Float64Array;
  im: Float64Array;
}

export function spectrum(n: number): Spectrum {
  return { re: new Float64Array(n), im: new Float64Array(n) };
}

/** Integer mode numbers of an `n`-point periodic axis (numpy fftfreq order). */
export function modes(n: number): Int32Array {
  const m = new Int32Array(n);
  for (let i = 0; i < n; i++) m[i] = i < n / 2 ? i : i - n;
  return m;
}

/**
 * 2-D horizontal spectral grid (x, y).
 *
 * The horizontal plane is the reduction of the 3-D protocol to z-invariance:
 * the operator keeps the same letters (u x omega, Coriolis, the phase-gyre
 * correction, viscosity), only the vertical component is dropped.
 */
export class SpectralGrid2 {
  readonly n: number;
  readonly length: number;
  readonly kx: Float64Array;
  readonly ky: Float64Array;
  readonly k2: Float64Array;
  readonly mask: Uint8Array;
  private readonly m: Int32Array;
  /** reusable scratch for inverse transforms (avoids per-call allocation) */
  private readonly scratch: Spectrum;

  constructor(n: number, length: number) {
    if (n < 8 || (n & (n - 1)) !== 0) throw new Error(`grid must be a power of two, got ${n}`);
    this.n = n;
    this.length = length;
    this.m = modes(n);
    this.kx = new Float64Array(n);
    this.ky = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      const k = (2 * Math.PI * this.m[i]) / length;
      this.kx[i] = k;
      this.ky[i] = k;
    }
    this.k2 = new Float64Array(n * n);
    this.mask = new Uint8Array(n * n);
    this.scratch = spectrum(n * n);
    const kmax = n / 3;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        const idx = i * n + j;
        this.k2[idx] = this.kx[i] * this.kx[i] + this.ky[j] * this.ky[j];
        this.mask[idx] =
          Math.abs(this.m[i]) <= kmax && Math.abs(this.m[j]) <= kmax ? 1 : 0;
      }
    }
  }

  /** Forward transform of a real field into `out` (in place semantics on out). */
  forward(src: Float64Array, out: Spectrum): void {
    out.re.set(src);
    out.im.fill(0);
    fft2(out.re, out.im, this.n, false);
  }

  /** Inverse transform of a spectrum into a real field. */
  inverse(src: Spectrum, out: Float64Array): void {
    const tmp = this.scratch;
    tmp.re.set(src.re);
    tmp.im.set(src.im);
    fft2(tmp.re, tmp.im, this.n, true);
    for (let i = 0; i < out.length; i++) out[i] = tmp.re[i];
  }

  /**
   * Spectral divergence of a 2-component horizontal velocity:
   * div_hat = i (k_x u_hat + k_y v_hat).
   */
  divergence2(u: Spectrum, v: Spectrum, out: Spectrum): void {
    const n = this.n;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        const idx = i * n + j;
        const dr = this.kx[i] * u.re[idx] + this.ky[j] * v.re[idx];
        const di = this.kx[i] * u.im[idx] + this.ky[j] * v.im[idx];
        out.re[idx] = -di;
        out.im[idx] = dr;
      }
    }
  }

  /** omega_z_hat = i (k_x v_hat - k_y u_hat) */
  curl(u: Spectrum, v: Spectrum, out: Spectrum): void {
    const n = this.n;
    for (let i = 0; i < n; i++) {
      const kxv = this.kx[i];
      for (let j = 0; j < n; j++) {
        const idx = i * n + j;
        const kyv = this.ky[j];
        const br = kxv * v.re[idx] - kyv * u.re[idx];
        const bi = kxv * v.im[idx] - kyv * u.im[idx];
        out.re[idx] = -bi;
        out.im[idx] = br;
      }
    }
  }

  /**
   * Leray projection of the 2-component velocity, in place.
   * Removes the pressure gradient part and applies the dealiasing mask.
   */
  project(u: Spectrum, v: Spectrum): void {
    const n = this.n;
    const inv = new Float64Array(n * n);
    for (let idx = 0; idx < n * n; idx++) inv[idx] = this.k2[idx] === 0 ? 0 : 1 / this.k2[idx];
    for (let i = 0; i < n; i++) {
      const kxv = this.kx[i];
      for (let j = 0; j < n; j++) {
        const idx = i * n + j;
        const dot = kxv * u.re[idx] + this.ky[j] * v.re[idx];
        const doti = kxv * u.im[idx] + this.ky[j] * v.im[idx];
        const s = inv[idx];
        u.re[idx] -= kxv * dot * s;
        u.im[idx] -= kxv * doti * s;
        v.re[idx] -= this.ky[j] * dot * s;
        v.im[idx] -= this.ky[j] * doti * s;
        if (this.k2[idx] === 0) {
          u.re[idx] = 0;
          u.im[idx] = 0;
          v.re[idx] = 0;
          v.im[idx] = 0;
        }
      }
    }
    for (let idx = 0; idx < n * n; idx++) {
      if (!this.mask[idx]) {
        u.re[idx] = 0;
        u.im[idx] = 0;
        v.re[idx] = 0;
        v.im[idx] = 0;
      }
    }
  }
}

/**
 * 3-D spectral grid (x, y, z) -- the faithful twin of
 * `tasks/solver/solver.py`. Supports the protocol grids 8, 16, 24, 32.
 */
export class SpectralGrid3 {
  readonly n: number;
  readonly length: number;
  readonly kx: Float64Array;
  readonly ky: Float64Array;
  readonly kz: Float64Array;
  readonly k2: Float64Array;
  readonly mask: Uint8Array;
  private readonly m: Int32Array;
  /** reusable scratch for inverse transforms */
  private readonly scratch: Spectrum;

  constructor(n: number, length: number = 2 * Math.PI) {
    if (n < 4 || (n & (n - 1)) !== 0) throw new Error(`grid must be a power of two, got ${n}`);
    this.n = n;
    this.length = length;
    this.m = modes(n);
    this.kx = new Float64Array(n);
    this.ky = new Float64Array(n);
    this.kz = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      const k = (2 * Math.PI * this.m[i]) / length;
      this.kx[i] = k;
      this.ky[i] = k;
      this.kz[i] = k;
    }
    const n3 = n * n * n;
    this.k2 = new Float64Array(n3);
    this.mask = new Uint8Array(n3);
    this.scratch = spectrum(n3);
    const kmax = n / 3;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        for (let k = 0; k < n; k++) {
          const idx = (i * n + j) * n + k;
          this.k2[idx] =
            this.kx[i] * this.kx[i] + this.ky[j] * this.ky[j] + this.kz[k] * this.kz[k];
          this.mask[idx] =
            Math.abs(this.m[i]) <= kmax &&
            Math.abs(this.m[j]) <= kmax &&
            Math.abs(this.m[k]) <= kmax
              ? 1
              : 0;
        }
      }
    }
  }

  index(i: number, j: number, k: number): number {
    return (i * this.n + j) * this.n + k;
  }

  /** Forward transform of one component. */
  forward(src: Float64Array, out: Spectrum): void {
    out.re.set(src);
    out.im.fill(0);
    fft3(out.re, out.im, this.n, false);
  }

  /** Inverse transform of one component into a real field. */
  inverse(src: Spectrum, out: Float64Array): void {
    const tmp = this.scratch;
    tmp.re.set(src.re);
    tmp.im.set(src.im);
    fft3(tmp.re, tmp.im, this.n, true);
    for (let i = 0; i < out.length; i++) out[i] = tmp.re[i];
  }

  /** omega_hat = i k x u_hat for a 3-component velocity. */
  curl(u: Spectrum[], out: Spectrum[]): void {
    const n = this.n;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        for (let k = 0; k < n; k++) {
          const idx = (i * n + j) * n + k;
          const kx = this.kx[i];
          const ky = this.ky[j];
          const kz = this.kz[k];
          const a = u[0];
          const b = u[1];
          const c = u[2];
          // i x (k x u):  wy = i(ky*uz - kz*uy); wz = i(kz*ux - kx*uz); wx = i(kx*uy - ky*ux)
          out[0].re[idx] = -(kx * b.im[idx] - ky * a.im[idx]);
          out[0].im[idx] = kx * b.re[idx] - ky * a.re[idx];
          out[1].re[idx] = -(ky * c.im[idx] - kz * b.im[idx]);
          out[1].im[idx] = ky * c.re[idx] - kz * b.re[idx];
          out[2].re[idx] = -(kz * a.im[idx] - kx * c.im[idx]);
          out[2].im[idx] = kz * a.re[idx] - kx * c.re[idx];
        }
      }
    }
  }

  /** Leray projection of a 3-component velocity, in place. */
  project(u: Spectrum[]): void {
    const n = this.n;
    const n3 = n * n * n;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        for (let k = 0; k < n; k++) {
          const idx = (i * n + j) * n + k;
          const kx = this.kx[i];
          const ky = this.ky[j];
          const kz = this.kz[k];
          const k2 = this.k2[idx];
          if (k2 === 0) {
            for (const c of u) {
              c.re[idx] = 0;
              c.im[idx] = 0;
            }
            continue;
          }
          const dot =
            kx * u[0].re[idx] + ky * u[1].re[idx] + kz * u[2].re[idx];
          const doti =
            kx * u[0].im[idx] + ky * u[1].im[idx] + kz * u[2].im[idx];
          const s = 1 / k2;
          u[0].re[idx] -= kx * dot * s;
          u[0].im[idx] -= kx * doti * s;
          u[1].re[idx] -= ky * dot * s;
          u[1].im[idx] -= ky * doti * s;
          u[2].re[idx] -= kz * dot * s;
          u[2].im[idx] -= kz * doti * s;
        }
      }
    }
    for (let idx = 0; idx < n3; idx++) {
      if (!this.mask[idx]) {
        for (const c of u) {
          c.re[idx] = 0;
          c.im[idx] = 0;
        }
      }
    }
  }
}
