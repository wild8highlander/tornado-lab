#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""build_tornado_corpus.py — tornado formula corpus for the TORNADO-9 round.

A faithful adaptation of RCDA-9's build_formula_corpus.py (rmt-llm-research)
to the tornado-lab laboratory. Sources, in order of assembly:

  1. lab/tornado_master_equation_united/Tornado Master-Phys.py — the file the
     user pinned: docstring blocks + per-function FORMULA entries via AST,
     tagged by the file's own SECTION map;
  2. RULE — one-line symbolic rules per physics family, with constants read
     from the module itself (no hand-typed numbers);
  3. Computed pairs "func(params) => result" from the library itself on three
     parameter grids: train / val / held-out QA (deterministic);
  4. Formula-dense lines from the lab prose: README.md, FEATURES.md,
     docs/master_equation.md (the monograph analogue);
  5. universal_tornado_net.json — the lab's own recognition net, described.

Splits: train = modules + RULES + train-grid pairs + prose (train part);
        val   = held-out families (moisture + Kelvin + pi-needle)
                + val-grid pairs + net description (PPL on unseen blocks);
        qa    = held-out pairs on a third parameter grid.

Outputs (lab2/data/): tornado_corpus_train.txt, tornado_corpus_val.txt,
tornado_qa_heldout.jsonl, tornado_corpus.jsonl (LlamaFactory pt rows),
corpus_stats.json, corpus_manifest.json, dataset_info.json.
"""
import ast
import hashlib
import importlib.util
import inspect
import json
import math
import os
import re
import sys
from pathlib import Path

# repo-relative by default (works from any tornado-lab checkout:
# <repo>/ml-direction/tornado-master-net/scripts/ -> <repo>/lab/...);
# override with TORNADO_LAB_ROOT / TORNADO_NET_DIR env vars
_HERE = Path(__file__).resolve().parent
_DEFAULT_NET = _HERE.parent
_REPO_CANDIDATES = [p for p in
                    [_DEFAULT_NET.parent.parent, *_DEFAULT_NET.parents[1:4]]
                    if (p / 'lab' / 'tornado_master_equation_united').exists()]
TOR = Path(os.environ.get(
    'TORNADO_LAB_ROOT',
    str(_REPO_CANDIDATES[0] / 'lab' / 'tornado_master_equation_united')
    if _REPO_CANDIDATES else str(_DEFAULT_NET.parent.parent / 'lab'
                                 / 'tornado_master_equation_united')))
MASTER = TOR / 'Tornado Master-Phys.py'
OUT = Path(os.environ.get('TORNADO_NET_DIR', str(_DEFAULT_NET))) / 'data'
OUT.mkdir(parents=True, exist_ok=True)

spec = importlib.util.spec_from_file_location('master_phys', str(MASTER))
M = importlib.util.module_from_spec(spec)
sys.modules['master_phys'] = M
spec.loader.exec_module(M)

SECTION_RE = re.compile(r'^#\s*SECTION\s+(\d+)\s+(.*)$')

# ---------------------------------------------------------------------------
# 1. doc blocks from Tornado Master-Phys.py, tagged by SECTION
# ---------------------------------------------------------------------------
SKIP_PREFIX = ('_',)
SECTION_SKIP = {0, 1}   # numeric shims / generic solvers: not tornado physics


def section_marks(tree):
    marks = []
    for node in tree.body:
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            try:
                src = ast.unparse(node)
            except Exception:
                continue
            for line in src.splitlines():
                mm = SECTION_RE.match(line.strip())
                if mm:
                    marks.append((node.lineno, int(mm.group(1)), mm.group(2)))
    return marks


def current_section(lineno, marks):
    sec = (99, 'tail')
    for ln, n, title in marks:
        if ln <= lineno:
            sec = (n, title)
    return sec


def doc_blocks():
    src = MASTER.read_text(encoding='utf-8')
    tree = ast.parse(src)
    marks = section_marks(tree)
    mod_doc = (M.__doc__ or '').strip()
    head = ["# MODULE TORNADO_MASTER_PHYS",
            mod_doc.split('~RU~')[0].strip()[:1200]]
    blocks = ["\n".join(head)]
    n_formula = 0
    seen = set()
    for node in tree.body:
        name = getattr(node, 'name', None)
        if not name or name.startswith(SKIP_PREFIX):
            continue
        sec, sec_title = current_section(node.lineno, marks)
        if sec in SECTION_SKIP:
            continue
        obj = getattr(M, name, None)
        if obj is None:
            continue
        entry_lines = []
        if isinstance(node, ast.ClassDef):
            entry_lines.append(f"FORMULA CLASS {name}")
        else:
            try:
                sig = str(inspect.signature(obj))
            except (TypeError, ValueError):
                sig = "(...)"
            entry_lines.append(f"FORMULA {name}{sig}")
        fdoc = (inspect.getdoc(obj) or '').strip()
        if fdoc:
            entry_lines += [l for l in fdoc.splitlines()[:7]]
        for sub in ast.walk(node):
            if isinstance(sub, ast.Assign) and isinstance(sub.value, ast.BinOp):
                code = ast.unparse(sub).strip()
                if len(code) < 130:
                    entry_lines.append(f"code: {code}")
                break
        text = "\n".join(entry_lines)
        if len(text) < 40:
            continue
        if name in seen:
            continue
        seen.add(name)
        tag = f"[SECTION {sec}: {sec_title.strip(' #:')}]\n" if sec != 99 else ""
        blocks.append(tag + text)
        n_formula += 1
    return blocks, n_formula


# ---------------------------------------------------------------------------
# 2. RULE — canonical rules, constants read from the module
# ---------------------------------------------------------------------------
def code_const(name, default):
    v = getattr(M, name, None)
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v) if v is not None else default


def build_rules():
    e = math.e
    V = code_const('V_MOORE', '55')
    RC = code_const('RC_MOORE', '2500')
    NST = code_const('N_STATIONS', '30')
    PI_A = code_const('PI_A', '?')
    PI_L = code_const('PI_L', '?')
    S_TH = code_const('SHEAR_S_THETA', '?')
    brp = M.burgers_rott_peak_x()
    return [
        ("design_profile",
         "u_theta(r) = u_max (r/rc) exp(-(r^2-rc^2)/(2 rc^2)); maximum at r = rc"),
        ("design_pressure_deficit",
         f"Delta p(r) = -0.5*e*rho*u_max^2*exp(-r^2/rc^2), e = {e:.6f} "
         "(cyclostrophic identity)"),
        ("design_core_vorticity",
         f"zeta(0) = 2*sqrt(e)*u_max/rc = {2*math.sqrt(e):.6f}*u_max/rc "
         "(solid-core limit)"),
        ("design_circulation",
         "Gamma(R) = 2*pi*R*u_theta(R) (Stokes identity)"),
        ("core_diffusion",
         "R_c^2(t) = R_c0^2 + 4*nu*t (exact Navier-Stokes core-diffusion law)"),
        ("rayleigh_discriminant",
         "Phi_R = 2*Omega*zeta; Phi_R > 0 => centrifugally stable, "
         "Phi_R < 0 => unstable"),
        ("modal_growth",
         "sigma_m = g0 - nu*(k^2 + m^2) - d_m + cross_m"),
        ("bkm_integral",
         "dBKM = 0.5*(Omega_inf^n + Omega_inf^(n+1))*dt (trapezoid accumulation)"),
        ("precession_letter_W",
         "Omega_p = kappa_w*Gamma1/(2*pi*R1^2) (m=1 precession of the tilted axis)"),
        ("tremble_letter",
         "omega_t = m_trem*Omega_p with m_trem = 6"),
        ("flexural_letter_K",
         "omega_w = omega_w_rel*Omega_p with omega_w_rel = 0.8 (snake letter)"),
        ("helix_closure",
         "k_h = 2/(H*tan(alpha)); chirality optimum beta(H/2) = 45 deg"),
        ("kelvin_local_induction",
         f"omega_k = (2*S_theta/pi_L^2)*ln(1/Pi_a)*sin^2(pi*k/(2*N)) with "
         f"N = {NST} tiers, S_theta = {S_TH}, Pi_a = {PI_A}, Pi_l = {PI_L}"),
        ("kelvin_quality",
         "Q1 = omega_1/gamma (quality factor of the fundamental bending mode)"),
        ("needle_gamma_certified",
         f"gamma = n_theta*C_n*V*Pi_a*ln(1+Pi_l)/(pi*R*Pi_l) on the Moore "
         f"couplet anchor, V = {V} m/s, R = {RC} m"),
        ("needle_core_growth",
         "a^2(t) = a0^2 + 4*nu*t (viscous core growth of a needle filament)"),
        ("moisture_identities",
         "r_vs = r_v/RH and T_v = T*theta_v/theta (on common Exner factors)"),
        ("smagorinsky_les",
         "mu_t = rho*(Cs*Delta)^2*|S| with Delta = (dx*dy*dz)^(1/3)"),
        ("mode_switch",
         "s_mode(t): control -> 0, gyre -> 1, pulsed -> 1 inside window "
         "t in [0.75, 2.15], else 0"),
        ("lamb_oseen",
         "u_theta(r) = Gamma/(2*pi*r)*(1 - exp(-r^2/rc^2)); Burgers-Rott peak "
         f"x* = {brp:.6f} rc"),
        ("corkscrew_geometry",
         "CorkscrewParams: cone H, R1 -> R2, alpha_deg, Gamma1, nu, kappa_w, "
         "A_snake, omega_w_rel, m_trem; scale_params(p, s) scales lengths and Gamma"),
    ]


# ---------------------------------------------------------------------------
# 3. computed pairs on three grids
# ---------------------------------------------------------------------------
def _f(x):
    try:
        return f"{float(x):.6f}"
    except (TypeError, ValueError):
        return str(x)


def make_params(H, R1, R2, alpha, G1, nu=1.0, kw=0.08):
    return M.CorkscrewParams(H=H, R1=R1, R2=R2, alpha_deg=alpha, Gamma1=G1,
                             nu=nu, kappa_w=kw)


def eval_pairs(grid):
    if grid == "train":
        umaxes = [30.0, 45.0, 60.0, 75.0]
        rcs = [30.0, 50.0, 80.0]
        rhos = [1.0, 1.2]
        rads = [100.0, 300.0, 900.0]
        omegas = [0.2, 0.5, 0.9]
        zetas = [0.5, 1.0, 1.5]
        ms = [0, 1, 2]
        g0s = [0.15, 0.3]
        nus = [0.01, 0.05]
        kks = [0.2, 0.6]
        rc0s = [20.0, 50.0]
        nut = [1.0, 2.5]
        ts = [10.0, 30.0, 60.0]
        gs = [22000.0, 33000.0, 44000.0]
        Hs = [(1200.0, 40.0, 25.0, 10.0), (900.0, 35.0, 18.0, 8.0),
              (1500.0, 50.0, 30.0, 12.0)]
        ws = [(8.0, 12.0, 0.5), (3.0, 6.0, 1.0), (15.0, 10.0, 0.25)]
        ns = [2, 4, 6]
        cns = [0.8, 1.0, 1.2]
        moist = [(0.012, 85.0, 300.0, 302.0), (0.008, 60.0, 310.0, 308.0),
                 (0.016, 95.0, 295.0, 299.0)]
    elif grid == "val":
        umaxes = [35.0, 70.0]
        rcs = [40.0, 65.0]
        rhos = [1.1]
        rads = [200.0]
        omegas = [0.35]
        zetas = [0.75]
        ms = [1]
        g0s = [0.22]
        nus = [0.03]
        kks = [0.4]
        rc0s = [35.0]
        nut = [1.5]
        ts = [20.0]
        gs = [27500.0]
        Hs = [(1100.0, 45.0, 22.0, 9.0)]
        ws = [(5.0, 9.0, 0.75)]
        ns = [3]
        cns = [0.9]
        moist = [(0.010, 75.0, 305.0, 304.0)]
    else:  # held-out QA grid
        umaxes = [40.0, 55.0]
        rcs = [45.0, 60.0]
        rhos = [1.05]
        rads = [250.0, 500.0]
        omegas = [0.4, 0.7]
        zetas = [0.6, 1.2]
        ms = [1, 2]
        g0s = [0.18, 0.26]
        nus = [0.02, 0.04]
        kks = [0.3, 0.5]
        rc0s = [30.0, 45.0]
        nut = [1.2, 2.0]
        ts = [15.0, 45.0]
        gs = [25000.0, 36000.0]
        Hs = [(1000.0, 42.0, 20.0, 11.0), (1300.0, 48.0, 26.0, 9.5)]
        ws = [(6.0, 10.0, 0.6), (10.0, 14.0, 0.4)]
        ns = [4, 5]
        cns = [0.95, 1.1]
        moist = [(0.014, 90.0, 298.0, 301.0), (0.009, 70.0, 307.0, 306.0)]

    P = []

    def safe(label, fn):
        try:
            P.append(fn())
        except Exception as e:
            print(f"  [skip pair {label}] {e}")

    TWO_PI = 2.0 * math.pi
    for u in umaxes:
        for rc in rcs:
            safe("vort", lambda u=u, rc=rc: (
                f"design_core_vorticity(u_max={u}, rc={rc}) => zeta0 = "
                f"{_f(M.design_core_vorticity(u, rc))}"))
            for rho in rhos:
                safe("dp", lambda u=u, rc=rc, rho=rho: (
                    f"design_pressure_deficit_peak(rho={rho}, u_max={u}, rc={rc}) => "
                    f"dp0 = {_f(M.design_pressure_deficit(0.0, rho, u, rc))}"))
            for R in rads:
                safe("circ", lambda R=R, u=u, rc=rc: (
                    f"design_circulation(radius={R}, u_max={u}, rc={rc}) => Gamma = "
                    f"{_f(M.design_circulation(R, u, rc))}"))
            safe("lo_peak", lambda u=u, rc=rc: (
                f"lamb_oseen_peak(gamma={u*TWO_PI*rc:.0f}, rc={rc}) => "
                f"(u_peak, r_peak) = ({_f(M.lamb_oseen_peak(u*TWO_PI*rc, rc)[0])}, "
                f"{_f(M.lamb_oseen_peak(u*TWO_PI*rc, rc)[1])})"))
    for om in omegas:
        for ze in zetas:
            safe("rayleigh", lambda om=om, ze=ze: (
                f"rayleigh_discriminant(omega={om}, zeta={ze}) => Phi_R = "
                f"{_f(M.rayleigh_discriminant(om, ze))}"))
    for mm in ms:
        for g0 in g0s:
            for nu in nus:
                for kk in kks:
                    safe("modal", lambda mm=mm, g0=g0, nu=nu, kk=kk: (
                        f"modal_growth_rate(m={mm}, g0={g0}, nu={nu}, kk={kk}, "
                        f"d_m=0.1, cross_m=0.05) => sigma_m = "
                        f"{_f(M.modal_growth_rate(mm, g0, nu, kk, 0.1, 0.05))}"))
    for w1, w2, dt in ws:
        safe("bkm", lambda w1=w1, w2=w2, dt=dt: (
            f"bkm_step(w_max_prev={w1}, w_max_now={w2}, dt={dt}) => dBKM = "
            f"{_f(M.bkm_step(w1, w2, dt))}"))
    for rc0 in rc0s:
        for nu in nut:
            for t in ts:
                safe("core_r", lambda rc0=rc0, nu=nu, t=t: (
                    f"core_radius(rc0={rc0}, nu={nu}, t={t}) => R_c = "
                    f"{_f(M.core_radius(rc0, nu, t))}"))
    for k in [1, 2, 3]:
        safe("kelvin", lambda k=k: (
            f"kelvin_lia_omega(k={k}) => omega_k = {_f(M.kelvin_lia_omega(k))}"))
    for gam in [0.05, 0.1, 0.2]:
        safe("kelvin_q", lambda gam=gam: (
            f"kelvin_quality_factor(gamma={gam}) => Q1 = "
            f"{_f(M.kelvin_quality_factor(gam))}"))
    for n in ns:
        for cn in cns:
            safe("needle_g", lambda n=n, cn=cn: (
                f"pi_needle_gamma_certified(n_theta={n}, c_n={cn}) => gamma = "
                f"{_f(M.pi_needle_gamma_certified(n, cn))}"))
    for H, R1, R2, al in Hs:
        for G1 in gs:
            safe("cork", lambda H=H, R1=R1, R2=R2, al=al, G1=G1: (
                f"corkscrew_omega_family(H={H}, R1={R1}, R2={R2}, alpha_deg={al}, "
                f"Gamma1={G1}) => (Omega_p, omega_t, omega_w, k_h) = "
                f"({_f(M.precession_omega(make_params(H, R1, R2, al, G1)))}, "
                f"{_f(M.tremble_frequency(make_params(H, R1, R2, al, G1)))}, "
                f"{_f(M.flexural_wave_frequency(make_params(H, R1, R2, al, G1)))}, "
                f"{_f(M.helix_wavenumber(make_params(H, R1, R2, al, G1)))})"))
    for mr, rh, th, tv in moist:
        safe("moist", lambda mr=mr, rh=rh, th=th, tv=tv: (
            f"moisture_identities(mixing_ratio={mr}, rh_percent={rh}, theta={th}, "
            f"theta_v={tv}) => (r_vs, T_v_ratio) = "
            f"({_f(M.moisture_identities(mr, rh, th, tv)['saturation_mixing_ratio'])}, "
            f"{_f(M.moisture_identities(mr, rh, th, tv)['virtual_temperature_ratio'])})"))
    return P


# ---------------------------------------------------------------------------
# 4. formula-dense prose lines from the lab documents
# ---------------------------------------------------------------------------
MATH_CHARS = set("=→←≈≃≅≤≥±·×√ΣΠ∫∑∏∈∉∞∩∪⊥∥∂∇∝∴∵≡≠λσρθΨβγφαΔΛΩπμτκφχψηζξν")
SKIP_PROSE = re.compile(r'^(\d+\.|Fig|Figure|Табл|Table|--|\|)', re.I)
ASCII_MATH = re.compile(
    r'(R_c\^|u_theta|u_max|Omega_|omega_|zeta|Gamma|rc\b|Re\b|nu\b|'
    r'exp\(|sqrt\(|log\(|\\frac|\^\{-?1\}|_[a-z]\b|dBKM|sigma_m|k_h|tan\(|'
    r'\bEF\d\b|Pi_)')


def is_formula_line(s):
    s = s.strip()
    if len(s) > 300 or len(s) < 14:
        return False
    if SKIP_PROSE.search(s):
        return False
    if not ('=' in s or '→' in s or '≈' in s or '~' in s):
        return False
    if ASCII_MATH.search(s):
        return True
    dens = sum(1 for c in s if c in MATH_CHARS) / max(len(s), 1)
    return dens >= 0.10


def prose_blocks():
    blocks = []
    n_total = 0
    srcs = [("FEATURES", TOR / 'FEATURES.md'),
            ("LAB README", TOR / 'README.md'),
            ("MASTER DOC", TOR / 'docs/master_equation.md')]
    for tag, path in srcs:
        if not path.exists():
            continue
        text = path.read_text(encoding='utf-8', errors='ignore')
        blocks.append(f"=== LAB DOCUMENT {tag} ===")
        n = 0
        for line in text.splitlines():
            if is_formula_line(line):
                blocks.append(f"FORMULA PROSE {line.strip()}")
                n += 1
        n_total += n
        print(f"  prose {tag}: {n} formula lines")
    return blocks, n_total


# ---------------------------------------------------------------------------
# 5. the lab's own recognition net
# ---------------------------------------------------------------------------
def net_blocks():
    d = json.loads((TOR / 'universal_tornado_net.json').read_text(encoding='utf-8'))
    feats = ", ".join(d["feature_names"][:12]) + ", ..."
    regs = ", ".join(d["target_names"])
    b1 = [f"NET universal_tornado_net v{d['version']}",
          f"recognition net of the tornado laboratory: {d['n_in']} features -> "
          f"{d['n_hidden']} hidden -> {d['n_reg']} regression targets + "
          f"{d['n_cls']} EF classes; features: {feats}",
          f"targets: {regs}; EF labels: {', '.join(d['ef_labels'])}",
          "weights W1, b1, Wr, br, Wc, bc shipped quantised in "
          "universal_tornado_net.json; normalization x_mean/x_std, y_mean/y_std"]
    return ["\n".join(b1)], 1


# ---------------------------------------------------------------------------
# assembly
# ---------------------------------------------------------------------------
HELDOUT_NAMES = ('moisture_identities', 'kelvin_lia_omega',
                 'kelvin_quality_factor', 'pi_needle_gamma_certified',
                 'pi_needle_gamma')


def main():
    stats = {}
    train_parts, val_parts = [], []

    blocks, n_doc = doc_blocks()
    doc_train, doc_val = [], []
    for b in blocks:
        if any(nm in b for nm in HELDOUT_NAMES):
            doc_val.append(b)
        else:
            doc_train.append(b)
    train_parts += doc_train
    val_parts += doc_val
    stats['module_doc_blocks'] = n_doc
    print(f"doc blocks: {n_doc} (train {len(doc_train)} / val {len(doc_val)})")

    rules = build_rules()
    for name, rule in rules:
        train_parts.append(f"RULE {name}: {rule}\n")
    stats['rules'] = len(rules)

    train_pairs = eval_pairs("train")
    val_pairs = eval_pairs("val")
    qa_pairs = eval_pairs("heldout")
    train_parts += train_pairs
    val_parts += val_pairs
    stats['eval_pairs_train'] = len(train_pairs)
    stats['eval_pairs_val'] = len(val_pairs)
    stats['eval_pairs_heldout_qa'] = len(qa_pairs)

    prose, n_prose = prose_blocks()
    train_parts += prose
    stats['prose_formula_lines'] = n_prose

    nb, n_net = net_blocks()
    val_parts += nb
    stats['net_blocks'] = n_net

    train_text = "\n\n".join(p.rstrip() + "\n" for p in train_parts)
    val_text = "\n\n".join(p.rstrip() + "\n" for p in val_parts)
    (OUT / 'tornado_corpus_train.txt').write_text(train_text, encoding='utf-8')
    (OUT / 'tornado_corpus_val.txt').write_text(val_text, encoding='utf-8')

    with open(OUT / 'tornado_qa_heldout.jsonl', 'w', encoding='utf-8') as f:
        for pair in qa_pairs:
            f.write(json.dumps({"text": pair}, ensure_ascii=False) + "\n")

    rows = 0
    chunks, cur, cur_len = [], [], 0
    for block in train_parts:
        b = block.strip()
        if not b:
            continue
        if cur_len + len(b) > 900 and cur:
            chunks.append("\n\n".join(cur))
            cur, cur_len = [], 0
        cur.append(b)
        cur_len += len(b) + 2
    if cur:
        chunks.append("\n\n".join(cur))
    with open(OUT / 'tornado_corpus.jsonl', 'w', encoding='utf-8') as f:
        for chunk in chunks:
            if len(chunk) > 40:
                f.write(json.dumps({"text": chunk}, ensure_ascii=False) + "\n")
                rows += 1

    with open(OUT / 'dataset_info.json', 'w', encoding='utf-8') as f:
        json.dump({"tornado": {"file_name": "tornado_corpus.jsonl",
                               "columns": {"prompt": "text"}}}, f, indent=1)

    stats.update({
        'train_bytes': len(train_text.encode('utf-8')),
        'val_bytes': len(val_text.encode('utf-8')),
        'llamafactory_rows': rows,
        'sources': {
            'master_phys': str(MASTER),
            'lab_docs': str(TOR),
            'universal_net': str(TOR / 'universal_tornado_net.json'),
        },
    })
    (OUT / 'corpus_stats.json').write_text(
        json.dumps(stats, indent=1, ensure_ascii=False))

    manifest = {
        'name': 'TORNADO-9 formula corpus',
        'built_by': 'build_tornado_corpus.py',
        'method': 'faithful adaptation of RCDA-9 build_formula_corpus.py '
                  '(rmt-llm-research, neural_lab/Gemma3-1B-IT)',
        'splits': {
            'train': 'Master-Phys doc blocks (train sections) + RULES + '
                     'train-grid pairs + lab prose formula lines',
            'val': 'held-out families (moisture + Kelvin + pi-needle) + net '
                   'description + val-grid pairs',
            'qa_heldout': 'pairs on a third parameter grid for post-training QA',
        },
        'note': 'every numeric value in computed pairs comes from executing '
                'Tornado Master-Phys.py itself; no number is hand-typed',
    }
    for name in ('tornado_corpus_train.txt', 'tornado_corpus_val.txt'):
        h = hashlib.sha256((OUT / name).read_bytes()).hexdigest()
        manifest.setdefault('sha256', {})[name] = h
    (OUT / 'corpus_manifest.json').write_text(
        json.dumps(manifest, indent=1, ensure_ascii=False))

    print(json.dumps(stats, indent=1, ensure_ascii=False))
    print('QA sample:', qa_pairs[:2])


if __name__ == '__main__':
    main()
