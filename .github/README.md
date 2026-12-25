# .github/ — CI and templates

| Path | Role |
|---|---|
| `workflows/ci.yml` | GitHub Actions CI: lab tests on Python 3.10/3.12, research package tests, empirical tests, and the app selftests + production build |
| `ISSUE_TEMPLATE/bug_report.md` | Bug report template |
| `ISSUE_TEMPLATE/feature_request.md` | Feature request template |
| `PULL_REQUEST_TEMPLATE.md` | Pull request checklist |

CI runs on pushes and pull requests to `main`. Every job installs only the
dependencies of its own suite and runs the commands listed in the root
[`../README.md`](../README.md) ("Tests and checks").
