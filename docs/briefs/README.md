# Build records

The 24 files beside this one are the working record of how scguard was built: one *brief* per step
(what to build, which files it owned, what "done" meant), one *report* per step (what
was found, what was decided, what was deviated from and why), and `COMMON.md`, the
standing rules every step worked under.

**They are dated records, not documentation.** Each was accurate when it was written
and none has been revised since. The code, the tests and
[docs/plan.md](../plan.md) are the current truth; where a file here disagrees with
them, it is the file here that is out of date.

Two specifics worth knowing before you read:

- **Test counts are as-of-then.** Figures like "977 passed" were true at that step and
  have been overtaken many times since. The suite's current size is whatever CI reports.
- **`stage2a-matrix-report.md` describes a Python 3.11 blocker that no longer exists.**
  It concluded that CI's 3.11 leg could not slice a backed sparse matrix and would turn
  red. That was real at the time and was then resolved by lowering the dependency floor
  to `anndata>=0.10`, so each Python version resolves to a generation that works — see
  the comment above `dependencies` in `pyproject.toml`. All three legs pass.

The reports are the more interesting half. Each opens with a plain-language section
explaining why a check behaves the way it does, which is often more detail than the
README has room for.
