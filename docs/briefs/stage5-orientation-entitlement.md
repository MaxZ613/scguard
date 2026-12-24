# Stage 5c -- the axis-dependent checks consult the reading

**Model:** Opus. Shared code in `diff.py`, three compatibility-surface ids, and a message
function both commands share.
**Base:** the tip of `main` at the time this brief is cut (it contains the merge
`Merge stage5-orientation`). Check it with `git merge-base --is-ancestor` before you start.
**Budget:** four hours, queue time included.
**Standing rules:** `docs/briefs/COMMON.md`.

## Why (Seen)

Stage 5b added `diff.orientation_plausible`, which reports that a pair is stored the wrong way
round. It does not stop the other checks from printing confident numbers about an axis they have
just been told they are reading backwards. Run by the planner on a fresh transposed pair, after
5b merged:

```
  PASS  diff.cell_retention         cell retention 1.0000 (2000 of 2000 pre.obs_names) is at or above ...
  FAIL  diff.orientation_plausible  neither file reads as stored cells x genes, so any verdict in this
                                    run about the cell axis is about the gene axis and the other way round ...
```

A CI job that filters on `diff.cell_retention` -- which the severity surface exists to let people
do -- reads that pair as green. The tool is making exactly the confident wrong claim it exists to
catch, one line above its own warning about it.

**plan.md:425-431 already settles the shape of the answer**, for the duplicate-id case:

> An axis whose ids are not unique gets a `warn` naming the repeated labels, because a check that
> cannot measure what it claims does not pass.

That is this situation with a different cause, and it shipped as a `warn` on the *existing* check
with no new id. So this is consistency with a written, shipped decision, not a new policy. The
planner has ruled accordingly: **the axis-dependent checks warn when orientation is not
established.** Argue it in your report if you disagree, but do not reverse it alone.

## Which checks, exactly (Seen -- measured, do not re-derive)

The planner ran the pre-5b and post-5b CLIs over the same upright pair and the same transposed
pair. Of the five, **only three are axis-dependent**:

| id | transposed vs upright | axis-dependent? |
|---|---|---|
| `diff.cell_retention` | `1.0000` vs `0.3333` | **yes** |
| `diff.gene_retention` | `0.3333` vs `1.0000` | **yes** |
| `diff.counts_conserved` | aggregates `obs` by a group column and sums over genes | **yes** |
| `diff.density` | `0.3315 -> 0.3315` in both | no -- genuinely invariant |
| `diff.protected_layers` | `unchanged in value: counts` in both | no -- genuinely invariant |

**Warn only the three.** Warning the two invariant ones would be its own false claim: their greens
on a transposed pair are true, and 5b's reviewer already made the module docstring say so.

## What to build

1. **A `warn` path in `_check_retention` and `check_counts_conserved`**, taken when the
   orientation reading is anything other than established-upright. The record **keeps its id and
   keeps its number** -- the number is what it always was; what changes is the claim that the
   number means what its name says. The message says which axis it actually measured and points at
   `diff.orientation_plausible`. Add a reason code to `details` (`"orientation_unestablished"`),
   because `--json` consumers branch on reason codes, not prose.
2. **One reading per run, not three.** `read_orientation` is cheap but not free, and three calls
   could in principle disagree. Read once where the checks are dispatched and pass the reading
   down. Say in the report where you put it and why.
3. **A `warn`, never a `fail`.** The fail belongs to `diff.orientation_plausible`, which already
   fires. Two fails for one cause would double-count it, and `warn` keeps the exit code the
   orientation check already sets.
4. **Shorten the `pass` message of the orientation check.** It is currently ~400 characters of
   per-axis evidence on a verdict with nothing to act on, and it now sits in the README's examples
   where it reads badly. A `pass` should say that both files read as cells-by-genes and stop; the
   full evidence stays in `details`, which `--json` already carries. `_orientation_message` is
   shared with `integrity.orientation_plausible`, so that message shortens too -- acceptable, a
   message is not a verdict. **`integrity.orientation_plausible`'s status for every input must not
   change**; prove it the way 5b did, by keeping its tests additive.

## Out of scope

- Any new check id. This step adds none.
- `integrity.check_orientation: false` silencing the diff check. 5b documented the asymmetry and
  recommended keeping it; the planner agrees. It is an `integrity:` key about one file's verdict,
  not about whether five other verdicts are entitled to their names.
- Re-tuning the orientation heuristic itself.
- `SCHEMA_VERSION`. A new status on an existing id is what the four statuses are for.

## Tests

- A transposed pair: the three axis-dependent ids `warn`, the two invariant ids still `pass`,
  `diff.orientation_plausible` still fails, exit still 1.
- An upright pair: **all five verdicts byte-identical to today's**, including messages. This is the
  regression that matters most; assert it directly.
- A pair whose orientation cannot be read at all (the `unestablished` reason, not the transposed
  one): the same three warn. A check that cannot establish its axis is in the same position as one
  that establishes the wrong axis.
- A pseudobulk pair, where post's `obs` holds donor ids and the reading comes from `var` alone:
  must still `pass` and must **not** warn. This is the case most likely to regress, because its obs
  labels are unrecognised by design -- the planner saw it resolve correctly on `var` alone, and it
  must stay that way.
- The `severity:` surface still overrides the new warns by id.

## Done when

- `.venv/Scripts/python.exe -m pytest tests -q` green, with real numbers in the report.
- `ruff check .` and `ruff format --check .` clean.
- The README's two diff blocks re-pasted **only if** the upright examples actually changed; they
  should not, and if they do, that is a regression to explain rather than a re-paste to make.
- One fresh reviewer, asked: *does a `warn` here let a careless consumer treat the run as usable,
  and is the invariance claim for density and protected_layers actually true?*

## For the planner

Open questions go in the report with a recommendation. Do not stop to ask.
