# stage 4 fix: conservation per group, not pooled

**Model:** Opus. **Base commit:** `9bcab01` (confirm with `git merge-base --is-ancestor 9bcab01 HEAD`).
**Owned files:** `src/scguard/checks/diff.py` and `tests/test_diff.py`. Nothing else -- the planner is
editing `src/scguard/cli.py` and `src/scguard/results.py` at the same time, so leave both alone.
**Budget:** 75 minutes of wall clock, queue time included. Past it, report what is done.

Read `docs/briefs/COMMON.md` first; it holds the standing rules.

## The defect

`diff.counts_conserved` is the check stage 4 exists for: it is the only one of the five that
separates a correct pseudobulk from a broken one, and the brief called it "the strongest check in
the whole tool". It is weaker than that claim.

**Seen** (measured twice, by a fresh reviewer and then independently by the planner through the
shipped CLI): `check_counts_conserved` gathers *every* pre cell belonging to *any* matched group
into one flat `pre_rows` array (`diff.py:1262-1266`), reduces that whole region to **one** per-gene
column-sum vector, and compares it against post's per-gene column sums over all matched rows. The
group labels decide *which cells are included*. They never decide *which cells belong with which
post row*. So a PASS asserts that the pooled total per gene carried across -- not that any one
group's total is right.

The planner's probe: 90 cells, 40 genes, 6 donors, group sizes deliberately uneven (25, 13, 13, 13,
13, 13) so a permutation genuinely moves mass. `good` is the honest per-donor sum; `permuted` holds
exactly the same six total vectors rolled by one, so `donor_A`'s row carries `donor_F`'s totals --
the `groupby().sum()`-returns-sorted-order-but-`obs_names`-came-from-`unique()` bug, which is a real
and common mistake. Result: **the two reports are byte-identical**, exit 0 both times, including

```
PASS  diff.counts_conserved  counts conserved in 1 protected layer(s) across the declared
                             aggregation (90 of 90 pre cell(s) summed into 6 group(s) by
                             'donor_id' over 40 shared gene(s)): every gene total carried
                             across to within 1e-09 relative
```

The docstring's premise is sound but points the other way: summing a group's cells cannot change a
gene's pooled total, so a *changed* total means damage. The converse -- an unchanged total means no
damage -- is what a PASS claims, and it does not follow. `diff.protected_layers` stands down on the
same run (no shared cells, as the aggregation implies), so nothing else is looking.

## What to build

**Compare each group against its own post row.** For every matched level, pre's cells carrying that
label must sum, per gene, to that level's row in post. Still exact, still threshold-free, same
contract keys, no new check id. This is strictly stronger: it catches everything the pooled version
caught, plus every mis-assignment.

**The performance constraint is the whole design problem.** Do not loop `_region_blocks` once per
group: that reads the matrix once per group, and a backed file with 1,000 samples would be read
1,000 times. Make **one** pass over pre's selected rows and scatter each row chunk's contribution
into a `(n_groups, n_genes)` float64 accumulator, keyed by the row's group label. `_region_blocks`
already walks row chunks in ascending row order and `_row_group_labels` already has the labels, but
`_region_blocks` does not tell its caller which original rows a block holds -- you will need it to,
or you will need a sibling that does. Changing `_region_blocks`' signature is in scope; it is your
file. Accumulate in float64 (`CLAUDE.md`: row sums are the precision hazard, and these are sums).

Keep using the adapter. Never touch `.X`, `.nnz`, `.toarray()` or `_CSRDataset` directly -- a block
goes back through `matrix.view` exactly as it does today, or it passes in memory and breaks backed.

**Guess, for you to confirm or reject before you build on it:** that per-group column sums can be had
from `column_moments()` on each block the way `_column_sums` does today (`mean * n`, exact to 2.2e-16
relative over the sweep already in the code). If a per-block scatter makes that awkward -- for
instance because a block holds rows of several groups at once -- say so and use whatever the adapter
gives you that is exact; do not densify to make the arithmetic convenient.

**Also fix, in the same file:**

1. **A duplicated group row in post is invisible** (reviewer finding 2, confirmed on reading).
   `_positions` dedupes to a label's first occurrence, so a post holding `donor_A` twice passes
   retention (6 of 6 levels) and passes conservation, because only the first `donor_A` row is
   summed, while the file's real gene totals are inflated by a group's worth. `details` already
   carries `n_post` beside `n_post_distinct` and no check compares them. Where an axis has
   `n_post_distinct < n_post`, report `warn` and say which labels repeat -- a duplicate id is not
   something to render a verdict through. The plan's own rule: a check that cannot measure what it
   claims does not pass.

2. **The reason codes leak into prose.** Two messages build `f"{entry['layer']} {entry['reason']}"`
   (`diff.py:758` and `:1322`), so a reader gets `counts counts_not_conserved` and
   `counts values_changed` -- the machine's vocabulary inside a sentence meant for a person. Map each
   code to a phrase and keep the codes **verbatim** in `details`: they are a consumer surface, so
   translate at the edge, never rename at the source. A prepared version of this edit is at
   `<scratchpad>/reasonfix.py` -- read it, take
   it or leave it, it is a suggestion and not a specification. Pin the mapping to the set of codes a
   layer entry can actually carry, so a new code is a failing test rather than a variable name in a
   sentence.

3. **The aggregation key named on the wrong axis.** When `diff.obs_aggregated_by` names a column that
   is absent from `pre.obs` but present in `pre.var`, say so in the message. Today the failure
   recommends the key the user already set, which is no help. One clause, not a new check.

4. `tests/test_diff.py:963` is named `test_the_cli_json_envelope_carries_the_four_records` and asserts
   five. The assertion is right; rename it.

## Out of scope

- **Orientation in the diff path** (reviewer finding 3: a consistently transposed *pair* gets four
  greens with each retention bound applied to the wrong axis). Real, and the planner has ruled it a
  stage 5 decision, because the honest fixes are either a new check id -- an append-only compatibility
  surface, not a thing to add at 2am -- or a silent change to what the existing checks mean. It is
  mitigated by `integrity.orientation_plausible` on each file. Your part is item 3 above and nothing
  more. Do not add an orientation heuristic.
- `src/scguard/cli.py`, `src/scguard/results.py`, `docs/plan.md`, `docs/progress.md`: the planner's.
- Anything needing a new dependency. Forbidden tonight; report and stop.

## Tests

Behaviour, not restatement. At minimum:

- The permutation case above: same six total vectors, wrong rows, **uneven group sizes** -- must
  FAIL, and the message must name the groups whose totals moved, not just the genes. A version with
  equal group sizes is a weaker test, because some permutations of equal groups are honest
  rearrangements; use uneven ones and say in the test why.
- A correct per-donor sum still PASSES, and the mean-for-sum and double-count cases still FAIL with
  their diagnosis intact (`_conservation_diagnosis` must keep working).
- A single group: nothing to permute, must still pass.
- Backed and in-memory agree on all of the above, and a sparse and a dense source agree. This is the
  rule that has bitten every stage.
- A chunk boundary falling inside a group, so a group's rows span two blocks -- the accumulator's
  real failure mode.
- A duplicated post row warns, and says which label repeats.
- Every reason code a layer entry can carry has a phrase.

Run `tests/test_diff.py` directly with your own worktree's venv -- the main checkout's `.venv`
resolves `import scguard` to the **main** `src/`, so build your own:
`<python3.13> -m venv .venv` then
`.venv/Scripts/python.exe -m pip install -e ".[dev]"`. Do not run the full suite; the planner does
that on the merged result.

Lint before reporting: `.venv/Scripts/python.exe -m ruff check . && .venv/Scripts/python.exe -m ruff format --check .`

## Done when

- A permuted-label pseudobulk with uneven groups FAILS through the real CLI at exit 1, and the
  correct one still passes at exit 0.
- One pass over the matrix per layer, not one per group -- say in the report how you established that.
- `tests/test_diff.py` green, ruff clean, nothing outside your two files touched.
- One fresh reviewer of your own has read the diff and you have recorded each finding fixed or
  rejected.

## Report

`docs/briefs/stage4-conservation-per-group-report.md`, opening with the "For the user" box (at most
about 12 plain lines, no code names): what changed, whether it works with real test numbers, what
needs the user's judgment, what to try by hand. Then the usual sections. Never commit, never push,
never switch branches.
