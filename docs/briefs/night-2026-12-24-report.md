# Night of 23–24 December 2026 — what got built

## For the user

Two big pieces landed and are pushed. The checker can now judge **what kind of numbers a file
holds** — raw counts, already-log-normalised, or centred/scaled — and it can check that a
**train/test split doesn't leak**, which was the whole reason for the project.

It works end to end on real files, not just in tests. A clean file passes all eleven applicable
checks and exits 0. A file where every donor appears on both sides of the split gets caught, and the
message tells you what to do about it ("split on `donor_id` before splitting on cells"). A file whose
matrix was already log-normalised gets caught too, and it correctly notices the untouched copy of the
counts is still fine — so it tells you *which* part of the file went wrong.

867 tests pass, on the current libraries and on the older set CI uses. Formatting and linting clean.

**Three false alarms were found and fixed before any of it merged.** Each would have made the tool
confidently say "fine" about a broken file: a split that passes because the word "False" is not an
empty word; a blank cell quietly becoming a split named `""`; and a statistic that looked like it
separated good data from bad but, when measured properly, separated nothing at all.

The next piece — comparing a file before and after a pipeline step — is being built now.

**Two things need your yes, neither urgent:** clearing five finished worktree folders (it deletes
files, so I won't without asking), and any new dependency, if one ever comes up.

## What merged

| Step | Branch | Merge | Tests |
|---|---|---|---|
| Stage 3 — split hygiene | `stage3-split` | `75ca42f` | part of the 867 |
| Stage 2b — scale & representation | `stage2b-representation` | `790dedd` | part of the 867 |
| Registration of all six new ids | (on `main`) | `58f49a5` | smoke-tested separately |
| Brittle test + progress state fixes | (on `main`) | `cd893b2` | 867 pass |

`origin/main` moved `fd1460b` → `cd893b2`, under the standing overnight push permission.

Thirteen check ids are now registered: seven integrity, three representation, three split.

## The four gates, on `cd893b2`

| Gate | Result |
|---|---|
| Full suite, current libraries, through the dashboard queue at `--cores 2` | **867 passed, 0 failed, 0 errors, 0 skipped, exit 0**, `full_suite: true`, `dirty: false` |
| Full suite on CI's pinned set (pandas 2.3.3, anndata 0.12.19, scipy 1.17.1) | **867 passed, exit 0** |
| `ruff check .` | clean, 44 files |
| `ruff format --check .` | clean, 44 files |

The test-queue guard never asked on any of the three queued lines. The queue's
"running here, not on the spare PC" message is informational, not a fault.

## The end-to-end run

The unit suites call the check functions directly, so the house rule "one test on the real thing"
needed an actual file through the actual CLI. Three synthetic files, one contract, the installed
`scguard` entry point:

- **clean** — 300 cells × 400 genes of Poisson counts, donors held wholly within one split:
  **11 passed, 0 failed, 2 skipped, exit 0.** The two skips are the two representation kinds the
  contract doesn't declare, and they say so rather than reading as green.
- **leak** — the same file split by cell index, so all ten donors appear on both sides:
  `split.no_overlap` **fails**, naming five donors plus a count of the rest, and naming the remedy.
- **dirty** — `X` replaced with `log1p(CP10K)`, `layers["counts"]` left alone:
  `representation.raw_counts` **fails** on `X` with "45.0% are fractional … row sums are
  near-constant (CV 0.000000) — this looks already log-normalised", and passes on the layer.

Two things this run taught that the unit tests could not:

1. **My first contract was rejected with a good error.** I wrote `kind: category` and `kind: string`;
   the real vocabulary is `boolean, categorical, float, integer, numeric, text`, and the message
   listed all six. That is the error message doing its job on a real mistake.
2. **My first "leaking" fixture did not leak.** Donor `i % 10` and split `i % 2` share parity, so
   every donor landed wholly in one split and `split.no_overlap` passed — correctly. The check was
   right and my fixture was wrong. Worth recording because it is the same shape as the bug class this
   project exists to catch: a plausible-looking construction that quietly doesn't do what it looks
   like it does.

## Found and fixed tonight, on main

**A test pinned a check id to the end of an append-only tuple.** `tests/test_integrity.py` asserted
`CHECK_IDS[-1] == ORIENTATION` and `len(CHECK_IDS) == 7`. The registry's own docstring says it is
append-only and ids are a compatibility surface, so that test was guaranteed to fail on the next
stage while nothing was wrong — and it did, as the only failure in the first merged run. Replaced
with `CHECK_IDS.count(ORIENTATION) == 1` plus the reasoning in a docstring, after auditing every
other registry tally in the suite: all of them derive from `len(CHECK_IDS)` or pin the *first*
entries, which append-only keeps stable. Bumping 7 to 13 would have re-armed the same trap.

**`docs/progress.md` carried `state: in_progress`, which is not a state.** The dashboard knows
exactly `planned`, `building`, `reviewing`, `done`, `blocked`. My own file, found by re-reading the
conventions before editing rather than from memory. Fixed, and the five valid values are now written
next to the block so the next editor sees them.

## Three false alarms, each caught before merge

Each of these would have returned a confident `pass` on a broken file.

1. **`bool("False") is True`** — a non-empty string is truthy, so a split column holding the *text*
   `"False"` would have counted those cells as belonging to the split. A text form is now never
   accepted as a boolean.
2. **A blank cell became a split named `""`** — `is_label_value("")` is true, because a string is a
   label. Placeholders (`""`, whitespace, `nan`, `none`, `na`, `n/a`, `null`) are now recognised as
   stand-ins for a missing label, not as split names.
3. **A floor statistic that separated nothing** — the share of entries sitting at a matrix's minimum
   looked like it would distinguish a legitimate `log(x + pc)` matrix from a mistakenly-centred one.
   Measured across a density sweep, a legitimate dense matrix and a z-scored one both read 0.000002.
   Replaced with the *concentration* of entries at the minimum relative to the negatives, which
   separates the two by more than 1300×, with both margins pinned by a test.

I verified lane A's fix with my own fixtures across a density sweep rather than its two endpoints:
every legitimate `log(CP10K + 0.01)` matrix from Poisson(0.4) to Poisson(200) now passes or warns and
**none hard-fails**, including Poisson(5.0), which the first round hard-failed. Two of my own
expectations were wrong — 50×50 and 100×100 z-scored matrices *fail* rather than warn, because they
hold 1699 and 6728 negatives, far past the 100-negative guard. I checked before calling either a
defect; the check is better than I predicted.

## Now building

**Stage 4 — `scguard diff <pre.h5ad> <post.h5ad>`**, in `.worktrees/stage4` on branch `stage4-diff`,
based on `cd893b2`, with its own venv so the editable install resolves to its own source. Four ids:
cell retention, gene retention, protected layers, density. The brief's measured finding is that the
user's own pseudobulk pipeline retains **zero** cell ids (300 cells become 10 donors), which is why
the contract has an `obs_aggregated_by` key rather than a retention floor that would fire on every
correct run.

## Still open

- **Needs your yes:** removing the five stale worktree folders (`stage1`, `stage2a`,
  `stage2a-integrity`, `stage2a-orientation`, and the two just merged) — it deletes files. And any
  new dependency, should one come up.
- **The test recorder skips runs inside a worktree** ("not recording this run: linked git worktree"),
  so no builder's test runs reach the dashboard's health view — only the planner's. Lane B reported
  it; it is a gap in reporting, not in testing.
- **`KINDS` lives in `checks/representation.py` but the contract schema needs it**, so the schema
  imports from `checks`. Moving it into `contract.py` is planner work, with the existing
  `unknown_kind` error kept as a backstop.
- **The guard for too-few negatives is an absolute count (100), not a share.** On small files the
  statistic degrades toward a warn, which is the safe direction, but a share-based guard needs its own
  measurement.
- Stage 5 decides the package's public API, whether `--json` should emit an envelope on exit 2, and
  the clean-venv install-and-run check.
