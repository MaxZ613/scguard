# scguard — stage progress

Mission Control reads the first `progress` block below. Keep it current: update it when a step starts, moves to
review, finishes or is blocked. `state` must be one of `planned`, `building`, `reviewing`, `done`, `blocked` --
anything else is not a state the reader knows.

The reader is a local dashboard of the maintainer's, not part of this repo; the block is plain text
and costs nothing to keep current whether or not anything is reading it.

```progress
stage: 5
step_id: stage5-decisions
step: the six questions held back for the user are settled and recorded
state: done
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
| 2a-orientation | the genes x cells check | done |
| 2b | `checks/representation.py` | done |
| 3 | `checks/split.py` | done |
| 4 | `checks/diff.py` + `diff` CLI | reviewing |
| 5 | README examples, sample contract, offline packaging check | planned |
