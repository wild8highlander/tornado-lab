/**
 * The certificate stage: the engine's own proof of correctness, next to the
 * committed Python protocol it is checked against.
 */
import { engine, useEngineThrottled } from "../engine/client";
import { Badge, Note, Panel } from "../ui/kit";
import protocol from "../../../lab/data/two_cylinder_corkscrew.json";

export function CertificateStage({ lang }: { lang: "ru" | "en" }) {
  const state = useEngineThrottled(200);
  const rows = state.certificate ?? [];
  const ok = rows.filter((r) => r.ok).length;
  const failed = rows.length - ok;

  const design = protocol.design;

  return (
    <div className="cert-stage">
      <div className="cert-hero">
        <div className="cert-hero-left">
          <h2>
            {lang === "ru" ? "Сертификат движка" : "Engine certificate"}
            <span>cross-language twin of lab/master_equation.py</span>
          </h2>
          <p>
            {lang === "ru"
              ? "Браузерный движок -- не пересказ, а близнец питоновского ядра. Каждая буква проверяется до машинной точности против протоколов, зафиксированных в репозитории."
              : "The browser engine is a twin of the Python core, not a retelling. Every letter is checked to machine precision against the protocols committed in the repository."}
          </p>
          <div className="row">
            <button className="btn-wide btn-accent" onClick={() => engine.requestCertificate()}>
              {lang === "ru" ? "Запустить проверку" : "Run the check"}
            </button>
            {rows.length ? (
              <Badge tone={failed ? "warn" : "ok"}>
                {ok}/{rows.length} {lang === "ru" ? "проверок" : "checks"}
              </Badge>
            ) : null}
          </div>
        </div>
        <div className="cert-hero-right">
          <Panel title="lab/data/two_cylinder_corkscrew.json" dense>
            <div className="kv-grid">
              <span>Gamma1</span>
              <b>{design.field.Gamma1_m2_s} m2/s</b>
              <span>Gamma2 / Gamma1</span>
              <b>{design.field.Gamma2_over_Gamma1}</b>
              <span>r_peak / R_c</span>
              <b>{design.field.r_peak_over_Rc}</b>
              <span>V_peak1</span>
              <b>{design.field.V_peak1_ms} m/s</b>
              <span>Omega_p</span>
              <b>{design.phase.Omega_p_rad_s} rad/s</b>
              <span>T_wobble</span>
              <b>{design.phase.wobble_period_s} s</b>
              <span>chi_mean</span>
              <b>{design.corkscrew.chi_mean_ln5_over_4}</b>
              <span>L_helix</span>
              <b>{design.corkscrew.helix_length_m} m</b>
              <span>n_res</span>
              <b>{design.corkscrew.bragg_n_res}</b>
              <span>Q1</span>
              <b>{design.kelvin_tie_in.Q1_quality}</b>
            </div>
          </Panel>
        </div>
      </div>

      <div className="cert-list-wrap">
        {rows.length ? (
          <ul className="cert-list cert-list-wide">
            {rows.map((r, i) => (
              <li key={i} className={r.ok ? "ok" : "bad"}>
                <span className="cert-mark">{r.ok ? "OK" : "FAIL"}</span>
                <span>
                  <b>{r.name}</b>
                  <em>{r.detail}</em>
                </span>
              </li>
            ))}
          </ul>
        ) : (
          <Note>
            {lang === "ru"
              ? "Нажмите «Запустить проверку» -- сертификат выполняется прямо в браузере, в воркере."
              : "Press Run the check -- the certificate runs in the browser, inside the worker."}
          </Note>
        )}
      </div>
    </div>
  );
}
