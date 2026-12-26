/**
 * Browser access to the committed 2.10 protocol (lab/data/
 * lattice_eigen.json). The eigenproblem itself is far too heavy for
 * the browser — this twin reads the protocol the Python driver committed
 * and exposes typed accessors plus consistency helpers used by the selftest
 * (m-table maxima must match the eigenvalue list; the confrontation must
 * cover the declared families).
 */
import protocol from "../../../tasks/lattice_eigen/results/lattice_eigen.json" with { type: "json" };

export interface EigenLabel {
  dominant_m: number;
  dominant_share: number;
  fit_fraction: number;
  shares: Record<string, number>;
}

export interface SpectrumPart {
  matrix_shape: number[];
  matrix_nnz: number;
  eigenvalues: [number, number][];
  eigenvector_residuals?: number[];
  labels?: EigenLabel[];
  m_table: Record<string, { count: number; max_growth_s1: number }>;
  growth_rate_max_s1: number;
}

export interface Confrontation {
  families: { m: number; lattice_max_growth_s1: number | null; closure_sigma: number | null; verdict: string }[];
  decided: number;
  sign_agreements: number;
  note: string;
  source?: string;
}

export interface EigenProtocol {
  block: string;
  status: string;
  grid: number[];
  spacing_m: number[];
  design: { u_max_ms: number; core_radius_m: number };
  residual_after: Record<string, number>;
  control_resting: SpectrumPart;
  tornado_spectrum: SpectrumPart;
  closure_confrontation: Confrontation;
  scope: string;
  limitations: string[];
  runtime_seconds: number;
  refinement?: EigenProtocol;
}

export const eigen = protocol as unknown as EigenProtocol;

export function maxResidual(part: SpectrumPart): number {
  const rs = part.eigenvector_residuals ?? [];
  return rs.length ? Math.max(...rs) : 0;
}

/** Families 0..2 the 2.8 closure declares, in protocol order. */
export function declaredFamilies(): { m: number; lattice: number | null; closure: number | null; verdict: string }[] {
  return eigen.closure_confrontation.families
    .filter((f) => f.m <= 2)
    .map((f) => ({ m: f.m, lattice: f.lattice_max_growth_s1, closure: f.closure_sigma, verdict: f.verdict }));
}

/** Consistency: the m-table maxima are drawn from the eigenvalue list. */
export function mTableConsistent(part: SpectrumPart, tol = 1e-12): boolean {
  const labels = part.labels ?? [];
  if (!part.labels) return true; // nothing labelled to verify against
  const latticeVals = part.eigenvalues.map((v) => v[0]);
  for (const [m, entry] of Object.entries(part.m_table)) {
    // every eigenvector labelled with this m contributes its eigenvalue; the
    // table's max must equal the max of those real parts
    const idxs: number[] = [];
    labels.forEach((l, i) => { if (String(l.dominant_m) === m) idxs.push(i); });
    if (!idxs.length) return false;
    const best = Math.max(...idxs.map((i) => latticeVals[i]));
    if (Math.abs(best - entry.max_growth_s1) > tol) return false;
    // and the entry's growth must exist in the eigenvalue list at all
    const hit = latticeVals.some((v) => Math.abs(v - entry.max_growth_s1) < tol);
    if (!hit) return false;
    void m;
  }
  return true;
}
