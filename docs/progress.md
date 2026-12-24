# scguard — stage progress

Mission Control reads the first `progress` block below. Keep it current: update it when a step starts, moves to
review, finishes or is blocked. Format: `<the dashboard's conventions doc>`, section 1.

```progress
stage: 2b
step_id: stage2b-representation
step: scale and representation checks -- raw_counts, log_normalized, scaled (stage 3 split hygiene runs alongside)
state: in_progress
updated: 2026-12-24
```

## Stages

See [plan.md](plan.md) for the full v1 plan.

| Stage | What | State |
|---|---|---|
| 0 | Repo setup: git, `.gitignore`, dashboard files, plan | done |
| 0b | `.venv` on Python 3.13.17, anndata 0.14.0 | done |
| 0c | Methodology audit: plan revised, CI + ruff + licence + README added, recorder fixed | done |
| 1 | Core: result model, strict contract loader, severity, report, `check` CLI, one real check | done |
| 2a-matrix | `matrix.py` chunked adapter | done |
| 2a-integrity | `checks/integrity.py`: shape, NaN/Inf, declared columns | done |
| 2a-orientation | the genes x cells check | in progress |
| 2b | `checks/representation.py` | planned |
| 3 | `checks/split.py` | planned |
| 4 | `checks/diff.py` + `diff` CLI | planned |
| 5 | README examples, sample contract, offline packaging check | planned |
