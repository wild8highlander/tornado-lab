# docs/ — cross-cutting reports

Repository-level documents that connect the numerical laboratory, the visual
console and the empirical corpus. Per-block methodology lives in
[`../lab/docs/`](../lab/docs/README.md); package-specific reports live inside
each package under [`../research/`](../research/README.md) and
[`../empirical/`](../empirical/README.md).

| Document | Contents | Language |
|---|---|---|
| [`ROADMAP.md`](ROADMAP.md) | Roadmap: tornado track T1–T5, coupling milestones R1–R4 (done) and R5–R6 (open), principles | RU |
| [`VERIFICATION.md`](VERIFICATION.md) | Verification report: spectral core, validation campaigns, observation coupling (7 chapters) with assumptions, checks, results and limits | mixed EN/RU |
| [`MODEL_SCOPE.md`](MODEL_SCOPE.md) | What is implemented, where the model boundaries are, which checks support them | RU |
| [`MACHINE_LEARNING.md`](MACHINE_LEARNING.md) | Maps every curated dataset to feature/target formulations with loading snippets | EN |
| `baku-hero.png` | Repository hero image used in the root README | — |

Notes:

- Long-form reports are preserved as archival research records; some are in
  Russian. The root [`../README.md`](../README.md) and folder READMEs summarize
  every artifact in English.
- Paths inside the reports refer to the current layout (`lab/`, `empirical/`,
  `research/analytical_study/`, `research/tornado_assembly/`).
- Verification claims are reproducible with the commands in
  [`../lab/README.md`](../lab/README.md) and the package READMEs.
