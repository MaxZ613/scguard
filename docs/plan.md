# scguard v1 plan

Revised 2026-12-23 after a methodology audit (two fresh reviewers plus measurements; see
"What the audit changed" at the end).

## The problem

Between two steps of a single-cell / ML pipeline, data breaks in ways that do not raise:

- counts that were already log-normalised get normalised again;
- `X` fills with `NaN` after a divide-by-zero on a constant gene;
- `layers["counts"]` is overwritten in place by a transform meant to write elsewhere;
- a donor appears in both the train and the test split.

Every one of these trains a model that looks fine and is wrong. `scguard` is a gate you can put
between steps: it reads an `.h5ad`, judges it against a written contract, and reports.

It is not a curation checker (`cellxgene-schema` does that), makes no biological-correctness
claims, and never modifies data.

## Modules

```
src/scguard/
  results.py        CheckResult, Status, severity resolution, the JSON envelope
  contract.py       load + validate the YAML contract (strict: unknown keys are an error)
  matrix.py         one chunked read interface over every matrix anndata hands back
  checks/
    integrity.py    shape, indices, dtypes, NaN/Inf
    representation.py  raw_counts / log_normalized / scaled
    split.py        split columns, group overlap, strata
    diff.py         pre/post comparison
  report.py         human summary and --json
  cli.py            argparse: `check` and `diff`
```

## Decisions

**Checks are pure.** Every check is `(adata, contract) -> list[CheckResult]`. No printing, no
`sys.exit`, no mutation of the input. One named, independently testable unit each.

**`CheckResult`** carries `id`, `status`, `message`, `details`. Ids are a compatibility surface:
**append-only, never renamed**, because users pin severities and CI filters to them.

**Four statuses: `pass`, `warn`, `fail`, `skipped`.** The fourth matters more than it looks. A
check whose contract section is absent reports `skipped` — never `pass`. Reporting `pass` for a
check that never ran is the exact failure this tool exists to prevent, and a three-status model
cannot avoid it. The summary prints skipped counts, so "all green" always means "all green and
nothing silently sat out".

**The contract is strict.** An unknown key is an error (exit 2), not a warning. A contract is
hand-written YAML; `log_normalised_max` next to `log_normalized_max` would otherwise read as
all-green, and the user would never know a check was off.

**And so is an unknown *value*, where the value selects a check** (2026-12-24). `representation.X`
and each `representation.layers.<name>` name a kind, and that name is not a parameter the check is
tuned by -- it decides which of the three representation checks looks at the matrix at all. So
`X: raw_count` did not mis-tune anything: it declared no kind, all three checks skipped, and the
matrix went unjudged behind `0 failed, 0 warned, 0 passed, 13 skipped` and exit 0. The only trace
was the footer saying a skip is not a pass. Measured before and after, same file and contract:
exit 0 with the matrix unexamined, now exit 2 naming the typo and suggesting `raw_counts`. The
loader is the right place for it, for exactly the reason the paragraph above gives for keys.

A column's `kind:` under `integrity.obs_columns` is deliberately left alone. That one is a true
leaf: the check still examines the column and fails loudly with `unknown_kind` (exit 1), so it
cannot be mistaken for a pass, and promoting it to exit 2 would change what the exit codes mean
rather than close a silent failure. **Decided at stage 5 (2026-12-24): left as it is.** Both
halves were measured before deciding -- a misspelled column kind gives
`FAIL integrity.obs_columns_declared ... unknown kind 'catagorical' (known: boolean, categorical,
float, integer, numeric, text)` at exit 1, and a misspelled representation kind gives
`error: unknown kind 'raw_count' at representation.X (did you mean 'raw_counts'?)` at exit 2.
The distinction holds: the first cannot be read as a pass, the second would have disabled a check.

This also settles, in the other direction, the stage-2b suggestion to move `KINDS` into
`contract.py`: the loader imports the tuple from `checks.representation` instead, next to the
`CHECK_IDS` it already imports from `checks`. Moving the tuple the other way would have made
`representation.py` import the contract module at runtime, which it currently avoids on purpose
(`Contract` is a `TYPE_CHECKING`-only import there). The dependency stays one-way.

**Severity is per check id.** Thresholds alone cannot express "a constant gene is fatal here, and
noise there". Any check's default status can be overridden:

```yaml
severity:
  integrity.var_index_unique: warn   # we know about the duplicates, don't block the pipeline
```
Only `fail`/`warn`/`skip` are accepted, and only for ids that exist (a typo is an error, per above).

**An id that does not exist yet is also an error** -- decided in stage 1, after the loader was
built strictly and this very snippet (which pinned `representation.x_kind`, a stage 2b id) stopped
loading. The alternative was pre-registering every planned id as "known, not yet implemented", so
that a contract written today keeps loading as stages land. Rejected: ids are append-only, which
is a promise about names we have *earned*, and stages 2-4 may still change what those checks
measure. Carving an exception into the one key whose job is to **silence** checks is backwards --
`severity: {representatoin.x_kind: skip}` must never be the reason a check went quiet. So an
example in this document names only ids that exist at the stage it describes, and a user extends
`severity:` as stages land. (Contract *sections*, unlike ids, are all known from day one: the
loader accepts all four, so the body of a contract is written once. Only `severity:` tracks what
is implemented.)

**Exit codes.** `0` all checks pass or warn; `1` at least one `fail`; `2` scguard could not run
(unreadable file, invalid contract). `--strict` promotes every `warn` to `fail`.

**Deterministic.** Results are sorted by check id before output, never by iteration order. No
randomness, no wall-clock in output, no network at runtime. Same file + same contract = same
verdict and same exit code, always.

**Never densify.** `matrix.py` is the single read interface over everything anndata returns:
in-memory `ndarray`, `csr_matrix`/`csc_matrix`, backed-mode `_CSRDataset`, raw `h5py.Dataset`. It
yields row chunks and offers `min`, `max`, `nonfinite_count`, `count_nonzero`, `row_sums`,
`column_moments`. Backed matrices expose almost none of the in-memory API (verified: on a backed
`_CSRDataset`, `.data`, `.nnz`, `.min()`, `.sum()` and `.getnnz()` are all absent; only `.shape`
and `.dtype` survive), so every check must go through this adapter or it will work in memory and
break on the first large file. It lands in stage 2a, before any check needs it.

**What `backed="r"` does and does not buy** (found in stage 1, decided for stage 2a). Opening
backed keeps `X` on disk, but anndata still materialises `layers`, `obsm`, `obsp` and `varm` at
open time. A real multi-GB file with a neighbour graph is therefore largely read into memory even
for a stage that only wants `obs_names` and `var_names` -- the `X`-shaped part of the saving is
real, the rest is not. The obvious fix is to read `obs`/`var` straight out of HDF5 with `h5py`,
which anndata already pulls in transitively but which scguard does not declare, and a new declared
dependency is a maintainer's call. **Stage 2a measures the open cost first** (a
fixture with a `obsp` neighbour graph, timed and peak-RSS'd against the same file without one) and
only then asks, with a number attached. Nothing before then may assume backed mode bounds memory.

**Measured** (stage 2a, two 20000 x 2000 sparse files, each in a fresh child process): the plain
file opens in 0.016 s for 8.2 MiB resident against 16.4 MiB of matrix on disk; the same file
carrying an `obsp` neighbour graph (300k nnz) and an `obsm` PCA costs 15.5 MiB. So backed mode
does bound `X`, and the annotations beside it cost what they cost. At this size `h5py` would buy
about 7 MiB, which is not worth a declared dependency -- the question stays open for a file whose
`obsp` is genuinely large, and reopens with a number when one turns up.
Backed open also cannot read every legal `.h5ad`: one written with `X=None`, carrying its data in
`layers`, raises on the missing `X` dataset, so the CLI falls back to a plain read rather than
calling a valid file unreadable.

## The contract

```yaml
version: 1

integrity:
  require_unique_obs_index: true
  require_unique_var_index: true
  check_orientation: true     # catches a genes x cells matrix; see the convention section
  allow_nan: false            # in X and in every declared layer
  allow_inf: false
  obs_columns:
    donor_id:   { kind: categorical, min_levels: 2 }
    batch:      { kind: categorical }
    split:      { kind: categorical, values: [train, val, test] }
    n_genes:    { kind: integer, min: 0 }
  var_columns:
    gene_symbol: { kind: text }

representation:
  X: raw_counts               # raw_counts | log_normalized | scaled
  layers:
    logcounts: log_normalized
  raw_counts:
    max_fractional_entries: 0.0   # fraction of entries with |x - round(x)| > 0
  log_normalized:
    base: auto                # auto | e | 2 | 10   -- log2(CPM+1) is real, see below
    # no `target:` key on purpose. The recovered depth is reported, never asserted: an
    # unknown pseudocount shifts it by a constant (measured: 0.5 -> 9700 against a true
    # 1e4) without disturbing the CV the check actually judges on.
    row_sum_cv_max: 0.01      # primary test; see below
    value_max: 50             # sanity bound only
  scaled:
    mean_tolerance_sigmas: 3  # |mean| < k / sqrt(n_cells)
    std_tolerance: 0.2        # |std - 1|
    max_zero_fraction: 0.01   # fraction of all-zero features

split:
  columns: [split]            # one categorical column ...
  # boolean_columns: [is_train, is_test]   # ... or indicator columns
  require_partition: true     # every cell in exactly one fold
  no_overlap_on: [donor_id, batch]
  min_groups_per_stratum: 2   # counted in rows, never in declared levels; see below

diff:
  obs_aggregated_by: null     # e.g. donor_id -- post is pseudobulk, not a cell subset
  min_cell_retention: 0.5
  min_gene_retention: 0.1
  protected_layers: [counts]
  max_density_drop: 0.2

severity: {}
```

`obs_columns` replaces the old `obs_dtypes`. Declaring a pandas dtype turned out to be useless:
writing an `.h5ad` and reading it back coerces every string-ish column to `category`
(verified — `object`, `str`, `string` and `category` all come back `category`), so
`donor_id: str` can never pass and `donor_id: category` is near-tautological. The semantic
vocabulary (`categorical`, `integer`, `numeric`, `boolean`, `text`) says what the column means and
survives the round trip.

### How `log_normalized` is actually detected

The plan originally compared the maximum value against a bound. Measured, that bound does not
separate the cases it exists for. On the same synthetic matrix:

| matrix | max |
|---|---|
| raw counts | 7.00 |
| `log1p(CP10K)` | 4.31 |
| **`log1p` applied twice** | **1.67** |

With `value_max: 50`, all three pass. The headline bug in the problem statement above — counts
log-normalised twice — is invisible to it.

What does separate them: log-normalised data has (almost exactly) constant row sums by
construction, so `expm1(X)` summed per row has a coefficient of variation near zero.

| matrix | CV of `expm1` row sums |
|---|---|
| raw counts | 0.0742 |
| `log1p(CP10K)` | **0.000000** |
| `log1p` twice | 0.0185 |

This self-calibrates: it reads the normalisation target (10 000, 1e6, whatever) out of the file
instead of comparing against a guess. `value_max` stays as a cheap sanity bound, not the test.

**Known limit, to be documented not hidden:** HVG selection destroys the constancy. Subsetting the
same log-normalised matrix from 2000 genes to 200 moves the CV from `0.000000` to `0.0943` — above
the threshold, so a legitimately subset matrix reports as not-log-normalised. Cell subsetting is
harmless (CV stays `0.000000`). So the check reports `warn`, with the measured CV and the inferred
target in `details`, rather than `fail`, and the message names gene subsetting as the likely
innocent cause. A user who knows their matrix is whole can pin it to `fail` via `severity`.

### What stage 2b settled (2026-12-24)

**A row-sum CV alone passes a matrix holding impossible values.** The CV above is a statement about
row *sums*; five negative entries in 600 000 do not move it. The first implementation returned a
confident `pass` on a matrix with negatives, which no log scale can hold. A check that reads only
one statistic is blind to everything that statistic averages over.

**The obvious repair is this package's own worst bug.** "`log_normalized` implies non-negative"
holds only for `log1p`. Under `log(x + pc)` with `pc < 1` every structural zero maps to `log(pc)`,
a legitimate negative -- so failing on any negative value assumes `pc == 1`, which is exactly the
assumed-convention error in the section above, committed by the checker itself.

**Floor mass does not separate the two.** The first discriminator asked what share of the matrix
sits on its lowest value: high for a coherent `log(x + pc)`, near zero for centred data. Measured
across a density sweep rather than at two endpoints, it collapses -- 300 x 2000, `log(CP10K + 0.01)`:

| matrix | min | share at min | share negative | at_min / negatives |
|---|---:|---:|---:|---:|
| legitimate, Poisson(0.4) | -4.6052 | 0.669773 | 0.669773 | 1.000 |
| legitimate, Poisson(2) | -4.6052 | 0.135310 | 0.135310 | 1.000 |
| legitimate, Poisson(5) | -4.6052 | 0.006683 | 0.011242 | 0.577 |
| legitimate, Poisson(20) | -0.6714 | **0.000002** | 0.000010 | under the guard |
| z-scored | -2.7682 | **0.000002** | 0.669732 | 0.0000030 |
| centred only | -1.1205 | 0.000292 | 0.669732 | 0.00044 |

A legitimate dense matrix and a z-scored one measure **the same value**, 0.000002 -- equal, not
merely close. The reason is structural: with few zero counts nothing maps to `log(pc)`, so there is
no floor to find. No threshold separates those two rows, so this was not a constant to retune, and
the failure band -- moderate-to-dense counts -- is where pseudobulk-shaped data lands.

**What works is concentration, not mass.** Every coherent `log(x + pc)` puts *all* its negatives on
exactly `log(pc)`, at any density; centred data spreads them. The last column separates the measured
populations by over 1300x where floor mass left no gap at all. Cuts: under 100 negatives, too little
evidence to judge; ratio >= 1e-2, a coherent floor; <= 1e-3, centred or scaled; between, ambiguous.
A test pins both margins so a later change cannot quietly close one.

**Verdicts, not just thresholds.** Negatives that cannot be read either way report `warn` naming both
possibilities -- never `fail`. The cost is accepted and named: a handful of genuinely impossible
values in an otherwise clean matrix now reads as uncertain rather than broken, because six honest
negatives in a dense matrix and five corrupt ones in a clean matrix are the same measurement. This
tool exists not to cry wolf on good files, so it under-calls the corruption.

**`log_normalized` never passes raw counts (requirement 6, amended 2026-12-24).** A maximum past
`value_max` cannot be a log value under any base or pseudocount, so it is a confident `fail` naming
the measured maximum; a maximum inside the plausible log range is genuinely ambiguous and warns,
naming gene subsetting as a possible innocent cause. The plan's 7.00-max fixture is the ambiguous
case; a realistic counts matrix (max 82 when probed) fails.

**The three new constants stay un-tunable in v1.** They are not user preferences: a user who loosens
the concentration cut has not changed a tolerance, they have switched off the only thing that tells
a log scale from a centred one. They are documented in the report with their measured margins, and
`contract.py` does not whitelist them.

**Known limit, measured and accepted.** The 100-negative guard is an absolute count, not a share, so
on a small matrix the concentration of spread negatives is roughly `1/n` and the clause degrades to a
warn rather than a fail. Less evidence, less confident verdict -- the right direction, but a
share-based guard would behave better and needs a measurement on small files that has not been made.

Two details added after measuring it (2026-12-24), both arithmetic from the constants rather than
new judgement: the fail is *unreachable* rather than merely unlikely below 1000 negatives, because
the smallest ratio reachable is `1 / n_negative` and the cut is 1e-3; and at exactly 100 negatives
the ratio is 0.01, which trips neither cut, so the clause returns no verdict and falls through to
the coherent-floor branch. The row-sum CV test catches those cases independently, so nothing reads
green -- the cost is a softer verdict and a message naming the wrong cause. The 1300x separation
above is therefore measured at one matrix size, not a size-free property. Still accepted, still
unchanged. **Decided at stage 5 (2026-12-24): not re-tuned.** No run has produced a wrong
verdict from it -- the failure mode is a softer verdict with a misattributed cause, caught
independently by the row-sum CV test -- so there is nothing to tune towards, and moving a
constant without a sweep would trade a known-soft message for an unmeasured one. Re-tuning stays
available and now has its cost written down: redo the sweep across matrix sizes, not one size. Derivation and measurements sit at `_NEGATIVES_TO_JUDGE` in `checks/representation.py`.

## Stages

| # | What | Done when |
|---|---|---|
| 1 | `results.py`, `contract.py`, `report.py`, `cli.py`, severity resolution, **one real check** | `scguard check` runs end to end on a synthetic file, both output modes, all four statuses reachable, exit codes right |
| 2a-matrix | `matrix.py`, the chunked read interface | every operation agrees across dense/sparse x memory/backed; row sums exact in float64; implicit zeros counted |
| 2a-integrity (done) | `checks/integrity.py`: shape, NaN/Inf, declared obs/var columns | every check passes and fails on targeted fixtures, in memory and backed; a column's verdict never depends on its stored dtype |
| 2a-orientation | `integrity.orientation_plausible` and its `check_orientation` key | a genes x cells file is caught; an indeterminate one warns and never passes |
| 2b | `checks/representation.py` | raw / log / scaled / double-logged / HVG-subset fixtures each land on the documented verdict |
| 3 | `checks/split.py` | categorical and boolean split forms, partition, donor overlap, single-group strata |
| 4 | `checks/diff.py` + the `diff` CLI | retention, protected layers, density; `--contract` honoured |
| 5 | README examples, sample contract, packaging | `pip install` from a built wheel into a clean offline venv, `scguard --help` works |

Stage 1 builds one real check (not a stub) so the result model, severity resolution and the JSON
envelope are designed against a real payload instead of a placeholder.

**2a is split in two** (decided after stage 1 merged). `matrix.py` is shared code that every check
from here to stage 4 reads through, so it gets its own merged full suite before any check is built
on it -- the standing rule that a change to something many tests share is merged and green before
the next step starts. The adapter ships with no checks; the integrity checks follow on top of it.

**And 2a's checks are split again** (decided when 2a-matrix landed, 2026-12-23). The orientation
check is the one this project's own convention findings single out as most valuable, it is the only
one needing a contract key that does not exist yet, and its hard part is deciding what counts as
evidence rather than writing the code. Bundled with four mechanical checks it would have got
whatever attention was left over, so it gets its own brief. The mechanical four need no change to
`contract.py` at all: `allow_nan`, `allow_inf`, `obs_columns` and `var_columns` were all written
into the schema in stage 1 and have been waiting for a reader.

The JSON envelope is versioned from the start:

```json
{"schema_version": 2, "tool_version": "0.1.0.dev0", "command": "check", "target": "...", "counts": {"pass": 9, "warn": 1, "fail": 0, "skipped": 2}, "exit_code": 0, "checks": [...]}
```

## `diff`: density, not `nnz`

Comparing absolute non-zero counts flags every legitimate subset. HVG selection on a measured
fixture took non-zeros from 258 848 to 25 756 — a 90% drop — while **density over the retained
cell x gene intersection stayed at 0.2576**. So `diff` compares density over the intersection of
retained ids, not raw `nnz`, and uses `count_nonzero()` rather than `.nnz`: `.nnz` counts *stored*
values, which includes explicit zeros, so a step that writes zeros in place looks like it changed
nothing (verified: stored 2, actually non-zero 1).

`diff` takes `--contract` too, reading the `diff:` section, so its bounds are written down with
everything else rather than passed as flags.

**But "over the intersection of retained ids" is only right for a subset** (measured 2026-12-24,
while briefing stage 4). Against a pseudobulk post -- which is what the pipeline this tool is built
against actually produces -- the intersection is empty, `0 x 2000`, and the division raises
`ZeroDivisionError`. The same pair measures cell retention `0.0000` against a `0.5` floor, so a
correct, deliberate aggregation reads as the loss of every cell. The denominator was wrong, not the
threshold: matched against the levels of `obs_aggregated_by`, the same pair measures `1.0000`. And
density *rises* under aggregation, `0.2600` to `0.9998`, because summing 30 cells per donor fills
zeros in -- so `max_density_drop`, a one-sided bound, is blind to a near-total change in the
matrix's character. Under aggregation `diff` compares each file over its own shape, and treats a
rise past the same magnitude as a `warn`: expected of a sum, suspicious of anything else.

**A protected layer overwritten in place is invisible to every cheap property.** `layers["counts"]`
overwritten with `log1p` -- the realistic accident, and one of the four bugs in this tool's
statement of purpose -- leaves shape `(300, 2000)`, dtype `float32` and non-zero count `156000` all
equal to pre's. A check comparing those three reports the layer intact after it has been destroyed.
Only a comparison of values sees it, and it must be one the chunked adapter can do on a backed file:
`row_sums()` differed by up to `5106.34` and agreed to `0.000000` on an untouched copy.

Retention is one-directional by construction, so a post of nine real donors plus one row from
nowhere measures `0.9000` and passes; the count of post ids absent from the universe is a separate
fact the record carries. The honest passing case is measured too, so the checks are not merely
strict: a 200-of-300 QC filter gives retention `0.6667`, gene retention `1.0000` and a density drop
of `0.0005`, and passes the defaults.

### What stage 4 settled (2026-12-24)

**Column-sum conservation is the check the brief lost, and the only one that sees a pseudobulk
bug.** docs/plan.md already assigned it to this stage and called it the strongest check in the
tool; the brief I wrote listed four checks and dropped it. Measured on my own fixtures (300 cells,
2000 genes, 10 donors) against three posts -- a correct `sum`, a `mean` where a sum was meant, and
a double count -- the other four checks produce **identical** output in all three cases:
`cell_retention` PASS 1.0000, `gene_retention` PASS 1.0000, `protected_layers` SKIPPED, `density`
WARN 0.3933 -> 1.0000, and no failure anywhere. `diff.counts_conserved` is the only check that
separates them. The gap is structural, not a threshold: under a declared aggregation no cell is
shared, so `protected_layers` correctly stands down, and the aggregation is then judged by nothing.

**But it separates them only by scale, not by assignment.** The sentence above, and this plan's
older claim that conservation is "the strongest check in the tool", are both true of a pseudobulk
that got the arithmetic wrong and false of one that got the bookkeeping wrong. As first written the
check gathered every cell of every matched group into **one** region and compared **one** pooled
per-gene total. The group labels chose which cells were included; they never paired a pre cell with
its post row. So a PASS asserted that the pooled total per gene survived -- not that any group's
total was right. Measured through the shipped CLI on 90 cells, 40 genes and 6 donors with
deliberately uneven group sizes (25, 13, 13, 13, 13, 13, so a permutation moves real mass): a post
holding exactly the right six total vectors **on the wrong six rows** produced output byte-identical
to the correct one, exit 0 included. A fresh reviewer found it by reading and the planner then
reproduced it from a fixture built independently.

The docstring's premise was sound and pointed the other way: summing a group's cells cannot change
a gene's pooled total, so a *changed* total proves damage. A PASS claims the converse, which does
not follow. The fix is per-group comparison -- one column-sum vector per group, each against that
group's post row -- in one pass over the matrix, which is strictly stronger, still exact and still
threshold-free. **This is the assumed-convention bug in the tool's own code:** the check assumed
that conservation pooled over groups implies conservation within them, met data written under
another convention, and returned a confident wrong verdict rather than an error. Catching that is
the entire premise of scguard, which is why it is written up here at length rather than fixed
quietly.

**Shipped and verified against the probe that caught it** (2026-12-24). `_region_blocks` now yields
`(rows, piece)` and takes `row_groups=`, splitting each row chunk in memory into one piece per
group, and `_group_column_sums` scatters those into a `(n_groups, n_genes)` float64 accumulator. The
matrix is still walked **once** whatever the number of groups, so a thousand-sample cohort reads a
backed file once rather than a thousand times; float64 because a group straddling a chunk boundary
contributes from each chunk, and nothing requires a group's rows to be contiguous or sorted. The
pooled reading is kept as a reported number and earns its keep: a pooled total that agrees while the
groups disagree is now the diagnosis that *names* mis-assignment, and that case has a ratio of
exactly 1.0, where "post holds 1.000000 of pre's total" is true and says nothing. On the fixture
above the honest file exits 0 and the rotated one exits 1, naming the groups, the genes and the
cause -- where before the two reports were byte-identical.

**Three limits, written down because a check that is silent about its blind spot is the thing this
tool exists to catch.**

1. *A rearrangement balanced on both axes is invisible.* Row sums miss anything that moves values
   rather than scales them: a within-row permutation, counts moved between genes, two swapped gene
   columns all passed three row-wise reductions. Per-column sums close all four. What survives both
   is a rearrangement that leaves every row sum *and* every column sum intact -- a transposition of
   a 2x2 block, say. It is pinned as a test that asserts the blind spot rather than hiding it.
   **Narrower since the per-group fix** (2026-12-24): the column sums are now per group, so a
   balanced rearrangement has to balance *inside a single group's rows* to stay invisible, not
   merely across the cohort. Moving mass between two donors no longer survives it.
2. *Conservation is only as good as `protected_layers`.* It compares the layers the contract
   declares, not `X`. A pseudobulk that writes its sums to `X` and declares no protected layer is
   conserved by nothing, and the check reports `skipped`, not `pass` -- correctly, but a user who
   never declares a layer gets no conservation check at all. The contract's `diff:` section is
   where that is fixed, by a user who knows which layer carries the counts.
3. *A duplicated group row in post is invisible to every diff check.* Position lookup dedupes a
   label to its first occurrence and both retention checks compare sets, so a post holding
   `donor_A` twice passes retention at 6 of 6 levels and is conserved against only the first of the
   two rows, while the file's real totals are inflated by a group's worth. The records already
   carry `n_post` beside `n_post_distinct`; nothing compared them. An axis whose ids are not unique
   gets a `warn` naming the repeated labels, because a check that cannot measure what it claims
   does not pass.

**`diff` inherits its orientation assumption and does not establish it.** On a *consistently
transposed pair* -- both files genes-by-cells, which anndata writes without complaint -- every diff
check measures the wrong axis against the wrong bound: a 0.333 cell retention is compared to a gene
floor and passes, and four confident greens come back. The only thing standing between a user and
that is running `scguard check` on each file first, where `integrity.orientation_plausible` lives,
and nothing enforces it. Deliberately not fixed in stage 4: the honest options looked like a new check
id (an append-only compatibility surface, not something to add in a night's fix round) or silently
changing what the existing four checks mean.

**Decided and built in stage 5 (2026-12-24): a new id, `diff.orientation_plausible`**, which runs
first because it reads only labels, and which shares one `read_orientation` with
`integrity.orientation_plausible` so the two commands cannot drift into two answers to one
question. Measured before and after on the same transposed pair: exit 0 with `cell retention
1.0000` before, exit 1 naming both files and the fix after.

**The dichotomy above was false, and the plan already contained the answer.** Reporting the fault
does not stop the other checks printing confident numbers beside it -- a CI job filtering on
`diff.cell_retention` still reads a transposed pair as green. The rule two sections up, written
for the duplicate-id case, settles it: *a check that cannot measure what it claims does not pass*,
as a `warn` on the existing check with no new id. So an unentitled `pass` becomes a `warn` that
keeps its id and its number. **Only three ids are affected** -- `cell_retention`, `gene_retention`
and `counts_conserved`. `density` and `protected_layers` were measured transpose-invariant
(`0.3315 -> 0.3315` either way), so their greens on a transposed pair are true and warning them
would be its own false claim.

**The registry had to split in two.** `CHECK_IDS` was both the severity surface and the set
`run_checks` demands have run, which made the diff ids unregisterable: adding them so a user could
write `severity: {diff.density: warn}` made every `scguard check` raise `CheckRegistryError:
registered check did not run`. `CHECK_COMMAND_IDS` is now what `scguard check` produces and what
the completeness guard holds itself to; `CHECK_IDS` is every id in the tool and stays the severity
surface. One contract is written for both commands, so the surface must cover both.

## Out of scope for v1

Portal/ontology curation schemas; biological correctness; plots and HTML reports; a plugin
framework; auto-fixing anything; writing to the input file.

## The pipeline this is built against

v1 was designed against one concrete pipeline rather than against single-cell practice in general,
because a checker aimed at everything checks nothing well. That pipeline is an ordinary
bulk-style differential-expression design:

> Raw counts -> pseudobulk sums -> TMM + voom. No single-cell normalisation anywhere, and a
> normalised input raises an error. Plain `log2(CPM + 1)` does appear, but only in
> expression-level features (gene-abundance percentiles), never in the DE path.

Nothing about it is unusual, which is the point: it is the shape a great many count-based
analyses have, and it narrows v1 usefully.

Three consequences.

**`raw_counts` is the main path, and `scaled` is nearly dead weight.** Nothing is ever stored
normalised, so `X: raw_counts` is what almost every contract will say. Per-cell size factors never
appear, so the `scaled` kind stays in the design but moves to the back of stage 2b.

**The log detector cannot assume natural log or CP10K.** The feature tables hold `log2(CPM + 1)`,
whose inverse is `2**x - 1` against a target of 1e6, not `expm1` against 1e4. A detector hardwired
to `expm1` would compute a meaningless row sum and report a confident wrong answer on the one
log-normalised matrix that actually exists here. Hence `base` and `target` in the contract, with
`auto` trying each base and taking the one that minimises the row-sum CV — which keeps the test
self-calibrating rather than adding two more numbers to guess.

**The real step boundary is pseudobulk aggregation, and `diff` as drafted would false-fail on it.**
Across `cells -> pseudobulk sums` every `obs_name` changes, so cell retention is not just wrong but
meaningless: a correct aggregation would report as near-total cell loss. With `obs_aggregated_by:
donor_id`, `diff` instead checks what aggregation must preserve:

- **column sums are conserved exactly** — the sum of each gene over all cells equals the sum over
  all pseudobulk rows. This is the strongest check in the whole tool: exact, needs no threshold,
  and it catches a wrong `groupby` key, a dropped group, a double-counted cell, and the classic
  mean-where-sum-was-meant (which conserves nothing and is invisible downstream because TMM
  rescales it back to something plausible). **Written before it was built, and half wrong about the
  `groupby` key:** a pooled per-gene total catches a key that changes *which cells are counted*, and
  is blind to one that only changes *which group a cell lands in* -- the totals then move between
  rows and the pool is untouched. Stage 4 shipped the pooled version, measured the blind spot, and
  compares per group instead; see "What stage 4 settled";
- one output row per group present in the input, none extra, none missing;
- gene ids retained;
- no `NaN` introduced.

Count conservation is a check their pipeline can use on its real step, which no threshold-based
check here can claim, so it goes in stage 4 first rather than last.

A fourth, smaller point: because the pipeline raises on normalised input, scguard's value at that
boundary is not preventing a crash but naming it — "X looks log-normalised (base 2, target 1e6,
row-sum CV 0.000000); the DE path expects raw counts" instead of a traceback from inside edgeR.

## Assumed conventions, and the checks that must not assume them

The `log2(CPM + 1)` find was not a one-off. The general shape is: **a check that assumes a
convention, meets a file written under a different one, and returns a confident wrong verdict
instead of an error.** It is the worst failure mode this tool has, because a wrong `pass` is
indistinguishable from a right one and a wrong `fail` costs a user an afternoon.

Six candidates were probed against anndata 0.14 on synthetic files. Four are real; two were my
guesses and did not survive, which is worth as much.

| # | Convention met | What a blind check reports | Real? |
|---|---|---|---|
| A | pseudocount is 0.5 or eps, not 1 | — | **no** |
| B | `log2(CPM + 1)` instead of `log1p(CP10K)` | not normalised, on normalised data | yes |
| C | matrix stored genes x cells | every per-cell statistic is really per-gene | yes |
| D | a declared split level with zero rows | a stratum that does not exist reads as present | yes |
| E | `is_train` stored as `"True"`/`"False"` | every row counts as train; a broken split passes | yes |
| F | `.raw` kept at the full gene set | the checked matrix is not the trained matrix | not silent |

**A, the one I was most confident about, is a non-issue, and the reason is worth keeping.** An
unknown pseudocount does not disturb the row-sum CV at all: inverting `log(x + 0.5)` with `expm1`
is wrong by `n_genes * (pc - 1)`, and since `n_genes` is the same for every row that error is the
*same constant* for every row. Measured: pseudocounts 1.0, 0.5 and 1e-6 give row sums of exactly
10000.000, 9700.000 and 9400.001, each with a spread of 7e-12 across 400 cells. It shifts the mean
and leaves the standard deviation at zero. So the CV test is pseudocount-agnostic for free — but
an *absolute* depth target is not, which is why `target:` is not a contract key. Judge the spread,
report the number.

**B is real and fixable by inference.** Taking the base that minimises the CV recovers the right
one in every case (`log1p(CP10K)` -> e at CV 0.000000 against 0.059 and 0.252; `log2(CPM+1)` -> 2 at
0.000000 against 0.086 and 0.551; `log10(CPM+1)` -> 10 at 0.000000 against 0.124 and 0.154), and on
genuine raw counts the best base still scores 10.79, three orders of magnitude above any plausible
threshold, so inference costs no false positives.

**C is the quietest of the lot.** anndata wrote a 600x400 genes-by-cells file without a murmur, and
a row-sum CV on it returns a perfectly well-formed 1.896785 that is a statement about genes. The
contract-driven failure ("obs has no column `donor_id`") is true but names the wrong cause and
sends the user looking in the wrong place. The fix is cheap and decisive: when a required `obs`
column is missing, test whether swapping `obs` and `var` would satisfy the contract. It did here.
`integrity.orientation_plausible` reports that as a `fail` saying the file looks transposed.

**D cuts both ways, which is why it needs a rule rather than a patch.** An explicitly declared
level with no rows survives a write/read round trip — `value_counts()` returns `test: 0` — so a
check that asks "which levels are present" sees three strata where two exist. And subsetting does
the opposite: dropping `val` left the declared categories as `['train']`, so a level the contract
requires can vanish with the data unchanged. One rule covers both: **count rows, never declared
levels.** `min_groups_per_stratum` and every `values:` check observe the column, not its dtype.

**E survives the file format.** A text boolean comes back as `category`, and `.astype(bool)` on it
returns 400 of 400 — every row is train, because a non-empty string is truthy, including
`"False"`. A `require_partition` check built on that coercion passes on a split that does not
partition anything. Floats `1.0`/`0.0` coerce correctly, so only the text case is dangerous.
`split.partition` fails on it by name before any partition arithmetic runs. (Written here as a
check id of its own, `split.column_dtype_usable`, until stage 3 built it: the work lives inside
`split.partition`, which reads every declared column before it counts anything, so a separate id
would have been a published id that never fires. Ids are append-only once released; this one
never was.)

**F is loud enough to leave.** The shapes differ visibly (400x200 against 400x600), so it is a
`warn` noting that `.raw` holds a different gene set, not a check with teeth.

### The rule this gives the design

> **A check establishes its own precondition before it reports a verdict.** Where it cannot
> establish the convention it ran under, it reports `skipped` or `warn` with the numbers it
> measured — never `pass` and never `fail`.

This is the same rule as "an absent section is `skipped`, not `pass`", one level down: there, the
check did not run; here, it ran against an assumption it never checked. Both produce a green tick
that means nothing. Every check added from here states, in its docstring, the convention it
assumes and how it establishes it.

One new check id, stage 2a:

- `integrity.orientation_plausible`

The convention-E refusal this section argued for does not get an id of its own; `split.partition`
carries it, and stage 3 confirmed that reading the columns and counting the partition cannot be
separated without one of them assuming the other already ran.

### A measurement taken in the wrong environment is the same bug (stage 2a, 2026-12-23)

Stage 2a's builder reported a blocker: CI's Python 3.11 leg could not read a backed sparse matrix
at all, so the project had to drop 3.11 or pin scipy. It had measured it in a clean venv, and the
`AttributeError` was real. It was also irrelevant. That venv resolved anndata 0.12.2 with scipy
1.18.1; CI's 3.11 leg installs anndata 0.12.19 with scipy 1.17.1 and pandas 2.3.3, because scipy
1.18 publishes no 3.11 wheel at all. The broken pair is unreachable on 3.11. The module's 135
tests pass against the triple CI actually installs. A second reported breakage -- that pandas 3
cannot write an `.h5ad` on 3.11 -- was unreachable for the same reason: 3.11 resolves pandas 2.3.3.

Nothing was wrong with the measurement. The environment it was taken in was not the environment in
question, so a correct number answered a question nobody had asked. That is this package's own bug
class turned on its own tooling, and it is why `scguard` reports the convention it assumed
alongside every verdict. The standing rule it earns: **a claim about CI is checked against what CI
resolved**, read from the run log, before anything is pinned or dropped on the strength of it.

### What 2a-integrity settled (2026-12-23)

Four checks landed on keys stage 1 had already written into the schema, and the step raised five
questions that are worth keeping as answers rather than re-deciding later.

**`no_nonfinite` judges the declared layers only, and says so.** A layer present in the file but
absent from the contract is named in the record as not examined, and the verdict is still a pass.
Warning on every undeclared layer would make every ordinary file yellow, which teaches people to
ignore the colour. The green is honest because it is explicitly a statement about a named list:
`matrices_examined`, `layers_unexamined`, `layers_missing` and `matrices_unreadable` all travel in
the detail, and with nothing readable the check warns instead of passing. The worry this leaves --
that `layers["counts"]` could be overwritten in place and never looked at -- is not this check's
to carry: overwriting counts with log values produces no NaN, so it is caught by the scale checks
in 2b and by `diff` in stage 4, not here.

**A non-finite class the contract is silent about is a warn, never "allowed".** The first build
passed a file holding `+Inf` when only `allow_nan` was declared, and said the infinity was
"allowed by `allow_nan`". The reviewer caught it. Nobody authorised that infinity; the check now
warns and names the key that is missing. A check that mis-describes the contract it applied is
this project's own bug class.

**`kind: categorical` rejects a fractional number, and that is correct.** `1.5` is not a usable
discrete label: float equality is itself one of the ways group labels silently split, so a factor
built on fractional values is the bug, not the verdict. Someone who disagrees pins
`severity: {integrity.obs_columns_declared: warn}` -- which is what the severity surface is for.

**A typo in `kind:` is a contract error, not a data finding.** `intiger` fails as data today, which
reads as "your file is broken" when the contract is what is broken. It belongs in `contract.py` at
exit 2. Moving it means moving the `KINDS` tuple there too, since the schema must not import from
`checks` -- that is 2b's, with the `unknown_kind` fail kept as a backstop.

**Registering checks breaks every test that hard-codes a tally.** Four new ids changed 13 counts in
`tests/test_cli.py`. The arithmetic was right and the edits were necessary, but each remaining
stage will hit the same wall, and a hand-updated tally is a silent trap: a future builder can make
a failing count pass without noticing it changed for the wrong reason. 2b fixes the mechanism.

### What 2a-orientation settled (2026-12-24)

The headline case of the whole audit now has a check: `integrity.orientation_plausible`, on the
contract key `check_orientation`. Five rulings came out of building it.

**A shape is not evidence.** Nothing in the check compares `n_obs` with `n_vars`, and every message
ends by saying the shape "was not used as evidence". A 500-cell x 2000-gene file is ordinary; a
check that counted axes would raise a false alarm on half the real files in existence and would be
right only by accident on the rest.

**A morphology that two things share decides nothing.** The brief made gene-symbol morphology
decisive. A fresh reviewer found that this returns a confident `PASS` on a mouse plate stored
genes x wells, because `A1 ... P24` satisfies the symbol shape -- this project's own bug class,
committed by the check written to catch it. No regex separates the gene `H19` from the well `H12`,
or `TP53` from the condition `CTRL1`. A majority of symbols now reads `genes_provisional`, which
becomes `genes` only when the same axis carries a gene-only column or the other axis reads as
cells, and `unknown` otherwise. The promotion is status-neutral across all nine decision-table
entries -- it changes which reason is reported, never a verdict -- which is what keeps the ordinary
barcodes x symbols file passing.

**What identifies a barcode is the run of bases, not the decoration around it.** The first shape
allowed one prefix and one suffix, so `10X_P7_4_...-1`, `...-1-0` and `...-1-TSP2` came back
indeterminate or, worse, read as symbols. Any number of segments is now allowed around a run of
12 or more `ACGTN`, which no gene identifier has.

**An axis-name list may only hold names that cannot belong to both axes.** `n_cells` was in the
gene list -- it is `var`'s after `filter_genes`. It is also the standard `obs` column of a
pseudobulk object (how many cells went into this row), so it says nothing and now contributes
zero. The same rule already kept `total_counts` and `batch` out.

**An axis the check cannot read is never a pass.** Unknown against unknown is a `warn` whose
message says plainly that every per-cell verdict on the file may be a statement about genes. This
will look noisy on in-house naming schemes, and that is the intended trade: the alternative is the
silence this package exists to break.

**Known residue, recorded rather than papered over:** a guide-capture matrix stored features x
cells can still pass confidently -- 20-nt protospacers read as barcodes and wells as symbols, so
both axes carry positive, mutually corroborating evidence. Only a biological claim separates a bare
20-mer from a cell barcode, and plan.md puts biological claims out of scope. Stage 4 documents it.

**Organism-specific accessions** (`FBgn`, `WBGene`, `AT1G`, `Zm00001d`) would each be decisive and
would turn a warning into a pass on fly, worm, Arabidopsis and maize files. Append-only addition,
one test per organism, no new check id and no contract change -- taken when someone needs it.

**The derived-tally mechanism was tested by this merge, which is what it was for.** The branch left
`tests/test_cli.py` alone with 11 tallies failing, each off by exactly one `skipped`; main had
replaced those tallies with a helper that reads `len(CHECK_IDS)`. The two met at the merge and all
30 tests passed with nothing edited to make them pass. Registering a check is now a one-line change
to the registry, and the tests only speak up when a *verdict* moves.

### What the early packaging check settled (2026-12-24)

Run while the stage 2b and 3 lanes were building, because a src-layout packaging bug found at
stage 5 costs a rebuild of whatever assumed it worked. A wheel was built with `pip wheel . --no-deps`
and unpacked outside the checkout, then imported with the source tree off `sys.path`:

* The wheel ships every module, `values.py` and `py.typed` included, with no `MANIFEST.in` -- the
  `src` layout and the setuptools config are doing their job.
* The shipped package imports and registers all 7 check ids from a directory that is not the
  checkout, so nothing depends on being run from the source tree.
* The console script resolves: `scguard = scguard.cli:main`.

**What this did not test, and stage 5 still must:** installing into a genuinely clean venv, which
needs the runtime dependencies resolved, and running the CLI end to end from that install. The
import above used the development venv's already-installed `anndata`, `numpy` and `scipy`.

**Confirmed, and now decided:** `import scguard` exposes only the submodule names
(`checks`, `cli`, `contract`, `matrix`, `report`, `results`, `values`). There is no curated public
API, so `scguard.check(...)` does not exist and every programmatic user would reach through
`scguard.cli` or the check modules directly. **Decided at stage 5 (2026-12-24): v1 ships no
public Python API**, and `__init__.py` now says so instead of calling it open. An importable API
would pin the check signatures and the result-record shape while both are still moving, and the
`--json` envelope already carries everything the checks know. Adding one later breaks nobody;
withdrawing one would. The same reasoning covers `matrix.py`'s value helpers: an `__all__` marks
what a module's siblings may use, not what a user may import.

## Stage 5 decisions (2026-12-24)

Six questions were deliberately held open until the end rather than settled while the code was
still moving, because each one fixes what a user's CI contract means and none of them had a
measurement behind it at the time. All six are recorded where they belong above; collected here so
none is reopened by accident.

1. **A pair whose orientation cannot be read keeps exit 0.** Three checks warn, nothing fails.
   Kept, because no evidence is not evidence of fault: a realistic pair -- 10x barcodes, HGNC
   symbols, Ensembl ids -- reads correctly and passes with no warns, so promoting this to a
   failure would punish correct-but-unlabelled files rather than catch a bug. `--strict` is the
   lever for anyone who wants it the other way, and the README now says so where `--strict` is
   introduced instead of leaving a CI author to discover it.
2. **v1 ships no public Python API.** Reasoning above, at the wheel-install note.
3. **`--json` emits no envelope on exit 2.** Kept, and already documented. Measured: stdout is
   empty (0 bytes) and the message goes to stderr, so a consumer piping into a parser gets nothing
   to parse rather than an envelope with zero checks in it, which would read as "nothing failed".
4. **`matrix.py`'s value helpers stay private.** Same reasoning as 2.
5. **A misspelled column `kind:` stays a check-time failure.** Reasoning above, at the vocabulary
   note.
6. **The scale guard's constants are not re-tuned.** Reasoning above, at the calibration note.

What is common to all six is that the recommendation was in each case to keep what ships. That is
worth naming rather than hiding: the questions were asked because the planner should not decide
what a user's CI contract means, not because the behaviour looked wrong. The measurements are the
part that was missing, and they are now in the record.

## Threshold calibration status

Every numeric default above is **uncalibrated** and documented as such in the README. That is
acceptable because the checks are structural, not biological: the CV test self-calibrates, the
scaled tolerance is derived (the SD of a mean of n z-scores is 1/sqrt(n)), and the integrality check
reports a fraction rather than enforcing a guessed tolerance. Known gap: pipelines that
legitimately emit fractional counts (alevin/kallisto EM, SoupX, decontX, CellBender) would fail a
`raw_counts` declaration, which is why `max_fractional_entries` is a fraction the user can raise.

The open question -- whether the three representation kinds cover what is actually produced -- was
answered in words instead of with data (see above): raw counts throughout, plus `log2(CPM + 1)` in
the feature tables. Pearson residuals and SCTransform output do not arise as *declared* kinds, so
neither is a representation kind in v1 -- but the negative-valued case did not stay out, because
`log_normalized` has to tell a legitimate `log(x + pc)` negative from a centred matrix handed to it
by mistake. Stage 2b measured that boundary (see above) rather than assuming it. What is still worth one real file, late in stage 4: an end-to-end run over a
genuine pseudobulk step, to confirm count conservation holds on real data as it does on fixtures.

## Risks

- **anndata iterates `X` as the layer key `None`.** `list(adata.layers.keys())` returns
  `['counts', None]` in memory and `[None, 'counts']` backed — the order differs too, so anything
  that depends on it is non-deterministic across modes. Filter `None` and sort.
- **Backed matrices have almost no API** (above). Mitigated by `matrix.py` landing first.
- **float32 counts are exact**, contrary to an earlier note here: residuals above 2^24 measured
  as `0.0`. Integrality is not a float-precision hazard. Large *sums* still are — row sums
  accumulate in float64.
- **The CV test misfires on gene-subset data** (above). Reported as `warn` with the numbers shown.
- **Fixture hazard:** building an `obs` column as an index-less `pd.Series` inside a `DataFrame`
  with string row labels silently aligns against a `RangeIndex` and fills the column with `NaN`;
  writing it then raises an unrelated-looking error about converting objects to strings. Always
  build fixture columns with an explicit `index=`.
