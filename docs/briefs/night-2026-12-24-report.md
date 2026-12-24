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

- **Needs your yes:** removing the eight stale worktree folders under `.worktrees/` (`stage1`,
  `stage2a`, `stage2a-integrity`, `stage2a-orientation`, `stage2b`, `stage3`, `stage4`,
  `stage4-cons`) — every stage of the project is merged, so all eight are spent, and removing them
  deletes files. They cost disk and nothing else, so there is no hurry. And any new dependency,
  should one come up.
- ~~**The test recorder skips runs inside a worktree**~~ — **closed in round 5, by design.** The skip
  is deliberate (a worktree's suite is red mid-build), and the `MC_TEST_RECORD=1` hatch was verified
  to work on a real worktree, writing to the *main* checkout's record under the worktree's own commit.
- ~~**`KINDS` lives in `checks/representation.py` but the contract schema needs it**~~ — **closed in
  round 3, in the other direction.** `contract.py` imports `REPRESENTATION_KINDS` from `checks`,
  keeping the dependency one-way, and now rejects an unknown kind at the loader.
- ~~**The guard for too-few negatives is an absolute count (100), not a share**~~ — **closed in round
  4 as documented-and-kept.** Two arithmetic facts added to the plan and the code (the fail is
  *unreachable*, not merely unlikely, below 1000 negatives; at exactly 100 the clause returns no
  verdict at all). The constant is deliberately unchanged: re-tuning it means redoing the calibration
  sweep on small files, which is stage 5's call with you.
- ~~**The pooled conservation bug**~~ — **closed in round 6**, merged and verified against the probe
  that caught it.
- Stage 5 decides the package's public API, whether `--json` should emit an envelope on exit 2, and
  the clean-venv install-and-run check.

---

## Round 2: stage 4 reviewed, and the conservation check found to be weaker than claimed

### For the user

The `diff` command is built and merged: five checks, 953 tests green on both library sets. Then the
review found that its most important check was quietly weaker than this plan claimed, and I
reproduced that myself before accepting it.

The check is the one that watches a pseudobulk: it adds up each gene across all your cells and
across all the summed rows, and the two totals must match exactly. It catches a mean where a sum was
meant, a double count, a dropped group. What it did **not** catch is a pseudobulk whose rows carry
the right totals under the wrong labels -- donor A's row holding donor F's numbers. The totals still
add up across the whole file, so the check saw nothing wrong. I built a file with that exact bug
(six donors, deliberately unequal sizes so the mistake really moves numbers) and the tool's report
was character-for-character identical to the correct file's, and still said everything passed.

This matters for your pipeline specifically, because that is a real and easy mistake: a grouped sum
comes back in sorted order while the row labels come from somewhere else, and the rows silently
shift. It is being fixed now -- each group's totals compared against its own row rather than all of
them pooled -- which catches everything the old version caught and this as well.

Two smaller things from the same review: a duplicated row in the second file slips past every diff
check, and the diff command never establishes that your files are the right way round (it trusts
that you ran `check` first, which nothing enforces). The first is being fixed; the second I have
deliberately left for stage 5, because the honest fix changes a published check id and that is not a
2am decision. Running `scguard check` on each file first covers it meanwhile.

Nothing needs your approval. The two standing requests are unchanged: the stale worktree folders,
and any new dependency.

### What landed

- `2a51034` + merge `592efe0` — the builder's `diff` command, 83 of its own tests.
- `9bcab01` — the registry split. `CHECK_IDS` was both the severity surface and the set
  `run_checks` demands have run, so a `diff.*` severity override made every `scguard check` raise
  `CheckRegistryError`. Now `CHECK_COMMAND_IDS` (13) is what `check` produces and holds itself to,
  and `CHECK_IDS` (18) is every id in the tool and stays the severity surface. Verified both ways:
  one contract pinning all five diff ids softens a diff failure to exit 0, and the same contract
  drives `scguard check` without error.
- `9bcab01` also — `render_human` gained a `verb`. It was hardcoded to `check`, so every `diff` run
  announced itself as `scguard check`. A header that misdescribes what was measured is this tool's
  own bug in miniature.
- `fa74640` — the JSON envelope now carries `command`, required rather than defaulted, and
  `SCHEMA_VERSION` goes to 2. Confirmed end to end: a real `diff --json` run stamps `"diff"`.

### Gates run

| Gate | Result |
|---|---|
| `tests/test_diff.py` in the worktree | 83 passed |
| Full suite on the merged tree (`592efe0`) | **953 passed**, 0 failed, exit 0, 78.2 s |
| Full suite, pinned library leg (pandas 2.3.3 / anndata 0.12.19 / scipy 1.17.1) | **953 passed**, 0 failed, exit 0, clean tree |
| Four touched files after the envelope change | 257 passed, 0 failed, exit 0 |
| ruff check / format | clean |
| `diff` end to end: correct sum / mean-for-sum / overwritten `counts` | exit 0 / exit 1 / exit 1, each with the right diagnosis |

### The finding, and how it was established

A fresh reviewer found it by reading `check_counts_conserved`: the group labels only filter which
cells enter one flat region, and never pair a pre cell with its post row. I did not take that on
trust. I wrote a fixture from scratch -- 90 cells, 40 genes, 6 donors, group sizes 25/13/13/13/13/13
so that a permutation moves real mass rather than swapping equals -- built a correct per-donor sum
and one with its six rows rolled by one, and ran both through the shipped CLI. Identical reports,
exit 0 both times. Per-donor totals genuinely differ; pooled gene totals are identical, which is
precisely the gap.

Recorded in `docs/plan.md` under "What stage 4 settled", including the correction to the
design-time claim that conservation catches a wrong `groupby` key: it catches a key that changes
*which cells are counted* and is blind to one that changes *which group a cell lands in*.

---

## Round 3 -- a silent pass in the contract loader (`d671dfd`)

### For the user

While the conservation fix was building, I went after a smaller item and found it was the same
disease in a different organ.

If you write `X: raw_count` in a contract -- singular, one letter short of `raw_counts` -- scguard
used to accept the contract, decide that no matrix had been declared as anything, skip all three
representation checks, print `0 failed, 0 warned, 0 passed, 13 skipped`, and exit 0. Your
normalisation check never ran, and the only hint was a footer line saying a skip is not a pass.
That is the exact failure the tool exists to catch, in the tool's own loader.

It now stops at the contract: `unknown kind 'raw_count' (did you mean 'raw_counts'?)`, exit 2,
before any data is read. I measured the old and new behaviour on the same file and the same
contract rather than reasoning about it.

One deliberate exception: a *column's* `kind:` (`donor_id: { kind: categorry }`) still fails at
check time rather than at load time. That one already fails loudly and cannot be mistaken for a
pass, and making it exit 2 instead of exit 1 changes what the exit codes mean -- your call, not
mine, and it is on the stage-5 list.

Nothing here needs you tonight.

### How it was found

Not by inspection. The previous builder had already written the defect into a docstring in
`representation.py` and asked the planner for the fix:

> A misspelled kind (`raw_count`) declares no kind at all, so all three checks skip and the file
> goes unjudged while the run reads green-ish. The loader is the right place to reject it -- the
> report asks the planner for that -- but until then it is at least said out loud here.

And a test had been written to expire:

> `X: raw_count` declares no kind at all, so all three checks skip and the matrix goes unjudged.
> The loader should reject it; until it does, the skip at least says so.

I had the request in the backlog as "move `KINDS` into `contract.py`", which is a layering note,
not a defect. Reading it as written turned a tidy-up into a silent-pass fix.

### The deferred `KINDS` item, closed in the other direction

The backlog item itself was built on a false premise, which I checked before acting on it:
`contract.py` imports neither `KINDS`. There are two unrelated tuples with that name --
`integrity.KINDS` (column kinds) and `representation.KINDS` (representation kinds) -- and the
schema validated neither. Moving either into `contract.py` would have forced `representation.py`
to import the contract module at runtime, which it deliberately avoids (`Contract` is a
`TYPE_CHECKING`-only import there). The loader imports the tuple from `checks.representation`
instead, beside the `CHECK_IDS` it already imports from `checks`. The dependency stays one-way.

### Gates run

| Gate | Result |
| --- | --- |
| The four affected test files | **449 passed**, 0 failed, exit 0 |
| The remaining contract-dependent files (`split`, `diff`, `report`, `results`) | **269 passed**, 0 failed, exit 0 |
| ruff check / format | clean (after one import-order and one line-length fix) |
| `plan.md`'s own example contract, parsed through the stricter loader | parses; all five sections |
| `scguard check` with a misspelled kind, end to end | exit 2, names the typo, suggests `raw_counts` |
| `scguard check` with the correct spelling, same file | exit 0, `representation.raw_counts PASS` |
| CI on `4736715` (the envelope change), 3.11 / 3.12 / 3.13 | **success** |

---

## Round 4 -- sharpening a limit the plan already knew about (documented, not changed)

### For the user

Short version: I went looking at a threshold I had noted as suspicious, found the plan had already
written it down as a known and accepted limit, and that my version of it was a rediscovery. Two
details were genuinely missing, so I added those and changed no behaviour.

The check that spots scaled data mislabelled as log-normalised measures what share of the negative
values sit on the matrix's lowest value. A real log transform piles all of them on one value;
centred data spreads them out. The plan already says this test weakens on small matrices, and
accepts that.

What the plan does not say is that the failing verdict is not merely weaker on a small matrix -- it
is impossible. Below 1000 negative values the check cannot fail, no matter how obviously centred
the data is, because the share can never get low enough. Measured on the same generator:

- 200 x 100 (10657 negatives): FAIL, "this is not a log scale at all", exit 1. Correct.
- 20 x 10 (107 negatives): WARN, "too concentrated to call this centred data" -- of data that is
  centred -- exit 0.

I checked how much this matters before writing it up, and it is bounded: a separate test in the
same check (row sums should be constant) catches every one of these cases independently, so none
of them passes or reads green. What you lose is the strength of the verdict and a message that
names the wrong cause. Real single-cell data has far more than 1000 negatives when it is centred at
all, so this bites small files.

I did not change it. The thresholds came from a measurement sweep that only ran on large matrices,
so re-tuning one means redoing that sweep on small files -- a real piece of work with a
false-positive trade-off in it, which is yours to weigh. It is on the stage-5 list.

### What was already known, and what was not

The plan's representation section ends with "**Known limit, measured and accepted**": the
100-negative guard is an absolute count rather than a share, so on a small matrix the concentration
of spread negatives is roughly `1/n` and the clause degrades to a warn rather than a fail. That is
this finding, and it was written down before I looked. I am recording the two parts it omits:

1. **The fail is unreachable, not just unlikely, below 1000 negatives.** The smallest ratio
   reachable is `1 / n_negative` (one entry on the minimum), and `_SPREAD_CONCENTRATION_MAX` is
   1e-3, so `negatives_spread` cannot fire for `100 <= n_negative <= 999` whatever the data is. By
   the guard's own logic -- "below this the ratio is noise" -- it should be at least
   `1 / _SPREAD_CONCENTRATION_MAX`, since under 1000 the cut beneath it is not noisy, it is dead.
2. **A fall-through at exactly 100.** The ratio is `1/100 = 0.01`, neither `<= 1e-3` nor `< 1e-2`,
   so the clause returns no verdict at all and reaches the branch commented "A coherent pseudocount
   floor: all the negatives on one value" -- where one of a hundred is. Reproduced with a 10x20
   z-scored matrix (seed 8); it warns on row-sum CV (0.665) instead, so it is harmless today, but
   the comment is false on that path.

Also worth saying for the record: the 1300x separation the plan reports between the worst
legitimate case and the worst centred one is real, but it was measured at one matrix size. The
statistic's value under the "spread" hypothesis scales as `1 / n_negative` while its value under
the "coherent floor" hypothesis stays near 1, so the gap shrinks with the matrix and the published
figure is an upper bound rather than a property of the discriminator.

Recorded at the constant itself in `checks/representation.py`, where whoever changes it will be
standing. No behaviour changed; `tests/test_representation.py` 194 passed.

---

## Round 5 -- lane B's recorder risk, closed as by design (verified, no change)

Lane B left a risk open: the test recorder skips every run made inside a worktree, so no builder's
test runs reach the dashboard's test health. That is true, and it is deliberate rather than broken.

`tools/test_record_pytest.py` documents the rule in its module docstring -- with `MC_TEST_RECORD`
unset it records in the main checkout and not in a linked worktree -- and `_should_record` is three
lines implementing exactly that. The default is right: a builder's worktree holds unmerged,
mid-build code whose suite is red for stretches by design, and feeding that to a dashboard panel
labelled "test health" would make the panel report the state of abandoned branches instead of the
project.

That makes the `MC_TEST_RECORD=1` escape hatch load-bearing, so I checked it on a real worktree
rather than reading it, and it is correct in the way that matters most: `base` is
`facts.main_checkout or rootpath`, so a forced run writes to the **main checkout's**
`.mc/test-runs.jsonl` and not to a dead copy inside the worktree that nothing would ever read.

Measured in `.worktrees/stage1`, nine tests, main record at 66 lines beforehand:

| run | result |
|---|---|
| default, no switch | `[test-record] not recording this run: linked git worktree`, nothing written |
| `MC_TEST_RECORD=1` | two lines appended to the **main** record (66 to 68); no `.mc/` created in the worktree |

The forced run's end line carries `commit: fc740c12...`, the worktree's own HEAD rather than
`main`'s, so the dashboard can tell where a run came from instead of attributing it to the branch
it is showing. Nothing to fix. The two probe lines are real passing runs and stay: the record is
append-only, and being a targeted run rather than a full suite they do not touch suite health.

## Round 6 -- the conservation check now compares per group (`534b22d`, merged `f32aa62`)

The headline fix of the night, and the first of the fresh reviewer's three findings to be closed in
code rather than in prose. A builder held it for about 100 minutes of its own work; the planner
reviewed the diff, re-ran the probe that caught the bug, and merged.

**What was wrong.** `diff.counts_conserved` gathered every cell of every matched group into one
region and compared one pooled per-gene total. The group labels chose *which cells were included*;
they never paired a pre cell with its post row. So a PASS asserted that the pooled total per gene
survived -- not that any group's total was right. A pseudobulk that summed the right cells under the
wrong labels conserves every pooled total exactly, and the check passed it.

**What it is now.** `_region_blocks` yields `(rows, piece)` and takes `row_groups=`, splitting each
row chunk in memory into one piece per group; `_group_column_sums` scatters those into a
`(n_groups, n_genes)` float64 accumulator. The matrix is still walked **once** whatever the number
of groups -- a thousand-sample cohort reads a backed file once, not a thousand times. float64
because a group straddling a chunk boundary contributes from each chunk; nothing requires a group's
rows to be contiguous or sorted. The pooled reading is kept as a reported number and now earns its
keep: pooled-agrees-while-groups-disagree is the diagnosis that *names* mis-assignment.

**Verified against the probe that caught it, not only against the builder's own tests.** 90 cells,
40 genes, 6 donors of deliberately uneven size (25, 13, 13, 13, 13, 13, so a permutation moves real
mass), post rows rolled by one:

| File | Before | After |
| --- | --- | --- |
| honest pseudobulk | exit 0 | exit 0 |
| same totals, labels rotated by one | exit 0, report **byte-identical** to the honest one | exit 1 |

The failing verdict now names the groups, that all 40 genes are affected, the largest relative
difference (7.84e-01), and the cause: "every gene's total over all 6 group(s) together is unchanged
while 6 group(s) hold the wrong total, so the counts reached post under the wrong group label".

**Reviewed, not taken on trust.** The accumulator takes each piece's group from `rows[0]` alone, so
everything rests on `_region_blocks` never yielding a piece that mixes groups. Read and confirmed:
pieces are built as `local[groups == group]` over `np.unique(groups)` after dropping group `-1`, so
each piece is exactly one group's rows, and the whole-chunk shortcut (`rows = None`) only fires when
the piece really covers the chunk.

**Four smaller fixes rode along:** the mean-for-sum diagnosis was keyed to the *average* group size
and went quiet on an uneven cohort, so it is now per group with one-cell groups excluded from both
sides; a duplicated id in post warns rather than passing, on both retention and conservation;
reason codes no longer leak into prose; the aggregation key is named on the axis it is read from.

**One planner decision, recorded.** The duplicate WARN now fires on `diff.gene_retention` too, so
CellRanger output that never had `var_names_make_unique()` called on it warns instead of passing.
Kept on both axes. A duplicated gene symbol genuinely aliases a column in the comparison -- it is
read for both copies -- so a PASS there would be the assumed-convention bug this tool exists to
catch. It is a WARN at exit 0 with a pinnable id, so the cost to such a user is one honest line
rather than a broken build.

**Two plan statements corrected** rather than left to rot: the "rearrangement balanced on both axes
is invisible" limit is now narrower (a balanced rearrangement must balance *inside one group's rows*,
not merely across the cohort), and the pooled description now records what shipped.

Tests: 104 in `tests/test_diff.py` (83 pre-existing, unchanged); **977 in the full suite, 0 failed**,
on the merged commit; ruff clean. One pre-existing warning in `tests/test_cli.py:256` is anndata's
own, from a fixture that writes duplicate obs names on purpose -- not from this change.

## Round 7 -- the front door, and the first wheel this project ever installed (`4f15f47`, merged `55f09bd`)

Stage 5 opened in two lanes with no file overlap: the front door (README, sample contract,
packaging) and `diff`'s own orientation precondition. Both briefs were committed and pushed
*before* their worktrees were cut, so each builder's base contains its own brief -- the thing round
6 found missing.

**The wheel check is what this round bought.** Every test run in this project's life had used an
editable install of the source tree. That hides a whole class of defect: a subpackage left out of
`packages.find`, a dropped `py.typed`, an entry point that does not resolve. A wheel was built,
installed into a venv **outside** the checkout, and exercised with the checkout's `src/`
unimportable -- the only arrangement in which the test means anything, since an editable install
elsewhere makes a wheel that ships nothing at all look like it works. The proving line:

```
...\scratchpad\wheelcheck\Lib\site-packages\scguard\checks\diff.py
```

inside the venv, not the worktree. All 13 package files shipped, `py.typed` present, entry point
resolving, both commands running end to end from there. **No packaging defects. `pyproject.toml`
needed no change and no dependency change.** The one real risk of stage 5 turned out not to exist,
which is worth knowing with certainty rather than assuming.

**The README now carries output nobody retyped.** Three worked examples pasted from real runs of
that installed wheel, including the pseudobulk whose group totals are all correct and all on the
wrong rows -- the case round 6 taught the tool to name. `examples/contract.yaml` is the first
contract in the repo anyone can copy; it parses against the real loader both as shipped and with
the aggregation line uncommented (checked here, not taken on report).

**Two findings of my own, fixed before the merge:**

1. The status banner claimed **"977 passing tests"**. True that hour and false the next -- the
   orientation lane adds tests as it lands. A README number nobody updates becomes precisely the
   confident-wrong-claim this project exists to catch, so it went. The check count stays, because
   it is a real surface and keeping it accurate is part of merging each lane.
2. `src/scguard/__init__.py` said **"Public API arrives with stage 1."** Stage 1 shipped four stages
   ago and brought no public API; the module still exports a version number and nothing else. It
   now says what is true and points at the `--json` envelope as the versioned surface. Whether v1
   ships an importable API at all stays the user's call and is **not** settled by that wording.

Claims I checked rather than trusted: `LICENSE` exists; `requires-python` really is `>=3.11`; the
check count really is 18; the sample contract parses; and the README's assertion that an unknown
pinned check id is an error holds -- `_validate_severity` raises on any key outside `CHECK_IDS`
(contract.py:279). My first probe of that last one called `parse_contract` with a path instead of
parsed YAML and proved nothing; the code branch settles it.

Targeted tests on the merge: **44 passed, 0 failed**. `ruff check` clean, 52 files formatted. CI
green on `55f09bd`. The full suite is deliberately held for one run after the orientation lane
merges, per the once-per-batch rule.

**Known consequence, already scheduled.** The orientation lane adds a sixth `diff.*` id, which
changes the tally line and adds a row in two of the three README examples. The builder anticipated
it and left the fixture script (`<scratchpad>/make_readme_fixtures.py`) with a four-command
re-paste recipe. **Re-pasting those two blocks is a required step of that merge, not a tidy-up** --
a README example that disagrees with the tool is the same defect class as a check that passes
without looking.

## Round 8 -- `diff` establishes its own orientation, and the dichotomy that was blocking it dissolves (merged `f2afc6e`, `c3b6d7c`)

Stage 4 left this deferred with the honest options written down: a new check id, or silently
changing what the existing four checks mean. Round 8 found the choice was never between them.

**The hole, measured here rather than taken on report.** The planner built a fresh transposed pair
(both files genes-by-cells, which anndata writes without complaint) and ran the pre-change and
post-change CLIs over the same files:

```
OLD, transposed:  PASS diff.cell_retention  cell retention 1.0000 (2000 of 2000)   exit 0
NEW, transposed:  FAIL diff.orientation_plausible  neither file reads as stored cells x genes ...  exit 1
```

Exit 0 on a step that had dropped two thirds of the cells. On the upright pair all five original
verdicts are byte-identical between the two versions, so the change adds a verdict and alters none
-- checked directly, because "it only adds a check" is the kind of claim that is easy to assert and
cheap to verify.

**Then the planner's own probe output showed the rest of the problem.** On that transposed pair,
`PASS diff.cell_retention 1.0000` prints one line above the FAIL explaining that the number
describes the gene axis. A CI job filtering on `diff.cell_retention` -- which the severity surface
exists to permit -- still reads the pair as green. The tool was making exactly the confident wrong
claim it exists to catch, immediately above its own warning about it.

**plan.md already held the answer, in a rule written for a different cause** (plan.md:425-431, the
duplicate-id case): *an axis whose ids are not unique gets a `warn` ... because a check that cannot
measure what it claims does not pass.* That shipped as a `warn` on the **existing** check with no
new id. So the dichotomy was false and both halves are right: the new id reports the fault, and the
unentitled passes become warns that keep their ids and their numbers. Converting an unentitled
`pass` into a `warn` that keeps its number does not change what a `fail` means.

**Only three ids are affected, and that was measured, not assumed.** From the same A/B output:
`diff.density` reads `0.3315 -> 0.3315` either way and `diff.protected_layers` is unchanged, so
those two are genuinely transpose-invariant and their greens on a transposed pair are *true*.
Warning them would be its own false claim. `cell_retention`, `gene_retention` and
`counts_conserved` are the axis-dependent three. Briefed as stage 5c and building.

**The lift, reviewed line by line.** The reading moved into one `read_orientation` shared by both
commands, so they cannot drift into two answers to one question. The moved code is identical; the
one behavioural difference is that the table lookup now sits inside the error guard, turning a
would-be crash into a recorded `internal_error` -- the safer direction. `tests/test_integrity.py`
is purely additive (42 insertions, 0 deletions), which is the evidence that
`integrity.orientation_plausible`'s own verdicts did not move.

**A finding of the builder's, verified before being written down.** A test had booby-trapped
`adata._X` to prove the check reads no matrix. anndata 0.14 has no `_X` attribute: `hasattr` is
`False` and assigning junk to it leaves `adata.X` returning the real array, so the test passed
without ever arming. Confirmed at the interpreter and added to CLAUDE.md's wrinkle list.

**The README cost of a sixth id, paid honestly.** Both diff blocks print one line per registered
check and end with a tally, so three tallies and every row's column width changed. Re-pasted from
fresh runs -- including the new check's ~400-character pass line, which is real output and reads
badly on the front page. It was left exactly as printed; shortening it is in 5c's brief, because a
hand-trimmed example would be the same kind of confident false claim the tool exists to catch. A
pass has nothing to act on, so that evidence belongs in `details`, which `--json` already carries.

**Numbers.** Full suite on the merged result **999 passed, 0 failed, exit 0**; the pinned-library
leg (3.11's resolved set) **999 passed, exit 0**; `ruff check` and `ruff format --check` clean on
53 files; CI green on `c3b6d7c`.

## Round 9 — the three axis-named verdicts stand down, and the README says so

Lane C merged (`3235d22`), plus a documentation commit of mine (`675bf84`). Pushed.

**What shipped.** `diff.cell_retention`, `diff.gene_retention` and `diff.counts_conserved` no longer
return `pass` when `diff.orientation_plausible` has not come back `pass`. They keep their id and
their measured number and warn instead, adding `details["reason"] ==
"orientation_unestablished"`. `diff.density` and `diff.protected_layers` still pass, because they
are measured invariant — the README's own example pair reports `0.2782 -> 0.2782` upright and
transposed, which is now the evidence in the docs rather than a claim about them.

**What I checked myself rather than taking from the report.** `integrity.py` and
`tests/test_integrity.py` are byte-identical — `git diff --stat` over both is empty, which is a
stronger form of "integrity's verdicts cannot have moved" than any test. The warn sits at exactly
one point per check, immediately before the `pass`, so the `fail` and `skipped` paths are
untouched. `details["reason"]` is added, never clobbered: the base details dict has no such key.
My own A/B reproduced the ruling exactly — upright unchanged, transposed giving two warns that
keep their numbers, two true passes, one fail.

**The escalated claim is true, and it is the one thing left for the user.** A pair whose labels say
nothing either way ends `0 failed, 3 warned, exit 0`, with every axis-named number in it resting on
nothing. I reproduced it only after noticing my first probe was inconclusive — that pair dropped
100 of 300 rows, so retention failed on its own merits and the exit code said nothing about
orientation. Rebuilt at 200 of 300, the claim holds, and `--strict` turns it into exit 1.

**Why I think the default should stay.** A realistic pair — 10x barcodes like
`TGGCCAAAATGTGGTG-1`, HGNC symbols like `ACTB`, Ensembl ids — reads correctly and passes with no
warns at all. So the warn path fires on genuinely uninformative labels, not on ordinary data, and
promoting it to a failure would punish correct-but-unlabelled files rather than catch a bug. That
was my main worry about first real use and it is settled by measurement, not by argument. It is
still the user's call, and it is in the morning batch.

**Documentation.** The warns were invisible in the README: every example block there is an upright
pass, so nothing was false, but a reader meeting `orientation_unestablished` had nowhere to look it
up. Added a subsection pasted from a real transposed run of the README's own pair, and a pointer
from the exit-codes table to the exit-0 case. Before trusting the two example lines I had edited by
hand last round, I regenerated the fixtures and re-ran both blocks: the lines match byte for byte
and the tallies are unchanged, so the hand-edit was equivalent — but I would rather have measured
that than reasoned it.

**Numbers.** Full suite on the merged result: **1013 passed, 0 failed**. The pinned-library leg
(pandas 2.3.3, scipy 1.17.1, anndata 0.12.19 — CI's 3.11 set): **1013 passed, 0 failed**. Ruff clean.
Lane C reported 1011 from `--collect-only` in its worktree, where the recorder stands down; the
recorder's count on the merged result is the real one.

**Stage 5's building work is done.** What the plan still has open under stage 5 is decisions it
explicitly marked as the user's, now batched.
