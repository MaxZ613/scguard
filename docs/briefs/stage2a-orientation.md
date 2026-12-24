# Step 2a-orientation: is the matrix the way round the contract says?

**Base commit:** `81b2d1c`. Confirm with
`git merge-base --is-ancestor 81b2d1c HEAD` before you write anything. Wrong base: stop.
**Model:** Opus. **Budget:** 3 hours of wall clock, queue time included.
**Read first:** [COMMON.md](COMMON.md), then `docs/plan.md`'s convention-findings section.

## Why this check exists

This project's own audit of its assumptions produced one finding worth more than the rest. A
600x400 genes-by-cells file was written, and `anndata` accepted it without a murmur -- there is no
flag in the format that says which axis is which, only the convention that rows are cells. A
row-sum coefficient of variation then came back as `1.896785`: a well-formed number, six decimal
places, and a statement about *genes* presented as a statement about cells. Nothing anywhere
raised. Every scale and split check in the stages after this one will read that file and return a
confident verdict about the wrong axis.

So this check is not a nicety. It is the one that decides whether any other check's answer is about
what the user thinks it is about.

That also sets the bar. A check that guesses the axis wrongly is *worse than no check*, because it
converts an open question into a false certainty -- exactly the bug class this project exists to
catch, committed by the tool itself. Hence the central rule below.

## The one rule everything else serves

**A file this check cannot read the orientation of must never come back `pass`.** `pass` means
"I found positive evidence of cells x genes". No evidence is `warn`, not `pass`. Contradictory
evidence is `warn`, not a coin toss. You will be tempted, somewhere around the third fixture, to
let an unrecognisable file through as green because it is probably fine. Don't; that is the whole
finding, inverted.

## Scope

| id | contract key | what it does |
|---|---|---|
| `integrity.orientation_plausible` | `check_orientation` (new, boolean) | judges whether the file is stored cells x genes, from evidence it names |

One check, one new contract key. Nothing else.

### Files you own

- `src/scguard/checks/integrity.py` -- append the check; do not touch the five already there
- `src/scguard/contract.py` -- **the `integrity:` section only**: add `"check_orientation": _BOOL`
- `src/scguard/checks/__init__.py` -- append to `CHECK_IDS` and `DEFAULT_CHECKS`
- `tests/test_integrity.py` -- append; do not rewrite what is there
- `tests/test_contract.py` -- the new key only
- `src/scguard/cli.py` -- the warning fix below, and nothing else
- `docs/briefs/stage2a-orientation-report.md` -- your report

Not yours: `matrix.py`, `results.py`, `report.py`, every other contract section, `tools/`, the root
`conftest.py`, `pyproject.toml`, `CLAUDE.md`, `docs/plan.md`, `docs/progress.md`, `COMMON.md`.
A change you need elsewhere goes in the report as a request, not in the diff.

**`tests/test_cli.py` is not yours this time.** Registering a sixth check will break its hard-coded
tallies, as it broke them last step. Leave them failing and say so in the report: the planner is
fixing the mechanism rather than the numbers, and a hand-patched tally would hide it.

## The evidence

Three signals, with sharply different weights. The weights are the design; getting them wrong is
how this check becomes the bug it is meant to catch.

**A. Identifier morphology (decisive).** What do the labels on each axis look like? Gene-ish:
Ensembl accessions (`ENSG...`, `ENSMUSG...`, with or without a `.3` version suffix), symbol-shaped
strings (`CD3E`, `MT-CO1`, `HLA-DRB1`), and `gene_*` / `feature_*` prefixes. Cell-ish: 10x-style
barcodes (`ACGTACGTACGTACGT`, with or without a `-1` suffix or a `sample_` prefix), and `cell_*` /
`barcode_*` prefixes.

These are *shapes*, not a gene list. This check never ships a dictionary of gene names: that would
be a biological claim, and the plan puts those out of scope. A label matching nothing is `unknown`,
which is ordinary and must not be penalised.

**B. Axis metadata names (corroborating, strong).** A column called `highly_variable`,
`gene_ids`, `feature_name`, `gene_symbol`, `means` or `dispersions` describes genes; finding one on
the `obs` axis is evidence the axes are swapped. Use only names that cannot belong to both axes --
`total_counts` and `batch` sit on either, so they say nothing. Both lists are conventions: document
them as append-only, and let an unlisted name contribute zero.

**C. Shape (reported, never decisive).** `n_obs` against `n_vars` decides nothing, in either
direction. A 500-cell x 2000-HVG file is an ordinary thing to have, and a check that failed it on
the ratio would be a false alarm on half the real files in existence. Put the shape in the detail as
context and give it no vote. If you find yourself writing `if n_vars > n_obs`, you have taken the
wrong turn.

### Sampling, and why not the first N

Classify a sample, not every label: up to 500 per axis, at **evenly spaced indices**
(`np.linspace`, rounded, deduplicated), never the first 500. Real files arrive sorted -- by
chromosome, by name, by expression -- and the first 500 labels of a sorted axis are not a sample of
it, they are its corner. The spacing also has to be a pure function of the length so the verdict
never moves between runs.

A signal fires only on a clear majority of the sample (two thirds; name the constant). Report the
counts, so a user can see it was 480 of 500 and not 340.

### The decision table

Each axis gets a reading from A and B: `cells`, `genes` or `unknown`. Then:

| obs axis | var axis | status | reason |
|---|---|---|---|
| cells | genes | `pass` | both axes identified, and correctly |
| genes | cells | **`fail`** | the axes are swapped |
| cells | unknown | `pass` | one axis identified and right; say in the detail that the other was not |
| unknown | genes | `pass` | same |
| genes | unknown | **`fail`** | obs carries gene identifiers, whatever var holds |
| unknown | cells | **`fail`** | same |
| unknown | unknown | `warn` | `indeterminate` -- nothing to go on |
| anything contradictory | | `warn` | `conflicting_evidence` -- e.g. both axes gene-ish, as a gene x gene matrix is |

Key absent, section absent, or the key present and `false`: `skipped`, matching
`_check_index_unique` exactly -- `reason` of `section_absent`, `key_absent` or `not_required`. Do
not invent a second spelling of a convention this file already has.

## Rules

1. **Report the evidence, not just the verdict.** The detail carries, per axis: how many labels were
   sampled, how many matched each morphology class, which metadata names were recognised, and the
   reading. Someone disputing a `fail` must be able to see exactly what convinced it without
   re-running anything.
2. **A `fail` message names the fix.** "obs carries gene identifiers (471 of 500 Ensembl-shaped);
   the file looks stored genes x cells -- `adata.T` before writing" beats any amount of correctness.
3. **The matrix is never read.** Labels and column names only. This check does not touch `X`, so it
   needs neither `matrix.view` nor backed-mode handling; it costs nothing on a 2-million-cell file,
   and it must stay that way.
4. **Never mutate, never transpose.** The plan forbids auto-fixing. Say what is wrong; do not fix it.
5. **Deterministic.** Same file, same verdict, same numbers, always. No `set` iteration order
   leaking into output, no hashing of labels.
6. **One record per id, always** -- including on an internal error. A check that returns nothing
   reads as a check that passed.
7. **No printing, no `sys.exit`.** The reporter decides how this looks.

## Tests

Append to `tests/test_integrity.py`. Required behaviours:

1. A clean cells x genes file with **realistic** labels -- `ENSG00000141510`-shaped var names,
   `ACGTACGTACGTACGT-1`-shaped obs names -- passes.
2. **The headline:** build that same file and write it transposed, so it is genuinely 600 genes x
   400 cells on disk, and assert `fail`. This is the probe's own case; it is the test this step
   exists for.
3. Symbol-shaped var names (`CD3E`, `MT-CO1`, `HLA-DRB1`) pass.
4. The project's synthetic `cell_0` / `gene_0` fixtures pass, **and** they are not the only passing
   fixture -- see the warning below.
5. Unrecognisable labels on both axes (`s1`, `s2`, ... / `f1`, `f2`, ...) warn with `indeterminate`,
   and specifically do **not** pass.
6. Gene-ish labels on both axes warn with `conflicting_evidence`.
7. One axis recognised, the other not, in both arrangements: pass.
8. `highly_variable` sitting in `obs` is enough for a `fail` on its own, with cryptic labels.
9. Shape alone moves nothing: a 500 x 2000 file with good labels passes, and a 2000 x 500 one with
   the same labels reversed fails -- the shape is identical in spirit, the labels decide.
10. Key absent, section absent, and `check_orientation: false` each skip, with the right `reason`.
11. Sampling is deterministic: a 5000-label axis gives the same detail counts on two runs.
12. Sampling is not the first N: a file whose first 500 genes are all Ensembl and whose remainder is
    cryptic gets a different count from a first-N implementation. Write it so it would fail against
    the lazy version.
13. A file with one cell or one gene does not crash.
14. The contract rejects `check_orientation: "yes"` and accepts `true` / `false`.

**The trap to avoid.** `cell_0` / `gene_0` are this repo's house style, and a check that only ever
meets them will be tuned to them and will meet its first Ensembl file in production. Every
behaviour above that can be tested with realistic identifiers must be. This is the same lesson as
the previous step's "judge values, not dtype names", and the same lesson as the audit's own: a
measurement taken in the wrong environment is not a measurement.

## Batched small fix

`tests/test_cli.py` leaks `UserWarning: Observation names are not unique` to stderr, from
`anndata.read_h5ad` on a deliberately-duplicated fixture. It is cosmetic -- stdout and the JSON are
clean -- but a CLI that prints library noise at its users is not finished.

In `cli.py`'s file-opening path only: suppress **that one message** (match on the message text, not
the category) around the read. Not a blanket `simplefilter("ignore")`: anything else anndata wants
to say must still get through. One test that the check still reports the duplicate index as a
`fail` while stderr stays clean. If it cannot be done narrowly in under ~20 lines, leave it and say
so -- it is a batched extra, not the step.

## Seen and Guess

**Seen** (checked, with how):
- The transposed-file case is real: written and probed in the audit; `anndata` accepted it and a
  row-sum CV returned `1.896785`.
- `_check_index_unique` returns `skipped` with `not_required` for a `false` flag (read at
  `integrity.py:84`).
- `contract.py`'s integrity section is a plain `_Section` of `_BOOL`s plus two `_FreeSection`s; a
  new boolean key is a one-line addition (read at `contract.py:97`).
- `tests/test_cli.py`'s tallies break when a check is registered: happened last step, 13 of them.

**Guess** (confirm or reject each, in the report):
- **G1.** `adata.obs_names` returns `str` for every label on a file written from string labels, so
  no `.astype(str)` dance is needed before matching.
- **G2.** A transposed write via `adata.T` carries `obs` and `var` across with it, so the metadata
  signal and the morphology signal agree in test 2 rather than conflicting.
- **G3.** `np.linspace` over an index length gives the same indices on numpy 1.x and 2.x for the
  lengths used here.
- **G4.** anndata's duplicate-name warning is raised at read time with a stable message string, so
  a message-matched filter catches it on all three CI Pythons.

## Done when

1. `.venv/Scripts/python.exe -m pytest tests/test_integrity.py -q` passes
2. `.venv/Scripts/python.exe -m pytest tests/test_contract.py tests/test_results.py -q` passes
3. `len(CHECK_IDS) == 7`, the first six unchanged and in order
4. `ruff check . && ruff format --check .` both clean
5. `grep -nE 'adata\.X *[.[]|\.nnz|toarray\(\)' src/scguard/checks/integrity.py` -- no hit; this
   check reads no matrix at all
6. `grep -nE 'if .*n_vars *[<>] *.*n_obs|if .*n_obs *[<>] *.*n_vars' src/scguard/checks/integrity.py`
   -- no hit (rule C: shape never votes)
7. The report records every G1-G4 as confirmed or rejected, with what you ran
8. `tests/test_cli.py` failures are listed in the report, untouched, with their counts

One fresh Opus reviewer before you report, asked: **"on which real file does this check state the
wrong axis with confidence, and which ordinary file does it call indeterminate?"** Record each
finding as fixed or rejected with a reason.
