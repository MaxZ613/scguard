# scguard — stage progress

Mission Control reads the first `progress` block below. Keep it current: update it when a step starts, moves to
review, finishes or is blocked. Format: `<the dashboard's conventions doc>`, section 1.

```progress
stage: 0
step: setup done, env ready; awaiting go-ahead for stage 1
state: done
updated: 2026-12-23
```

## Stages

See [plan.md](plan.md) for the full v1 plan.

| Stage | What | State |
|---|---|---|
| 0 | Repo setup: git, dashboard files, CLAUDE.md, v1 plan | done |
| 0b | .venv on Python 3.13.17 with anndata 0.14.0 installed | done |
| 1 | Core: result model, contract loader, `check` CLI skeleton | planned |
| 2 | Integrity and scale/representation checks | planned |
| 3 | Split-hygiene checks | planned |
| 4 | `diff` (pre/post comparison) | planned |
| 5 | README, sample contract, packaging polish | planned |
