# Report: 2a-orientation

Branch `stage2a-orientation`, base `81b2d1c`. Uncommitted in the worktree, as the brief requires.

## For the user

scguard can now tell you when a file is stored the wrong way round — rows that are actually genes
and columns that are actually cells. That single mistake makes every other answer about your data
a statement about the wrong thing, and nothing in the file itself records which way round it is.

It decides from the names of the rows and columns, never from how many there are: a file with more
genes than cells is perfectly ordinary, so counting them would raise a false alarm on half the real
files in existence. When the names do not settle it, it says so and warns, and never reports a pass.

It works. A file written back-to-front is caught, named as swapped, and told to flip itself, and an
ordinary file passes. 169 tests cover it, all passing, including a round trip through a real file
on disk.

Nothing needs your judgement to land this. Two things are worth knowing: a file whose rows and
columns are both unrecognisable gets a warning rather than a pass, which is deliberate but will
look noisy on in-house naming schemes; and one unusual layout — short DNA tags down one side and
plate positions across the other — can still be reported confidently the wrong way. To try it by
hand, run a check on any file you suspect and read the one orientation line it prints.

## Progress

Done and ready for review. One check added, one contract key, the batched CLI fix, and the
self-review fix round applied in full.

## Files changed

All six are files the brief lists as mine; nothing else is touched.

| File | Change |
|---|---|
| `src/scguard/checks/integrity.py` | +~400 lines: `check_orientation_plausible` and its helpers, appended after the existing six checks |
| `src/scguard/checks/__init__.py` | `integrity.orientation_plausible` appended to `CHECK_IDS` and `DEFAULT_CHECKS` (7 each) |
| `src/scguard/contract.py` | `check_orientation: _BOOL` added to the `integrity` section |
| `src/scguard/cli.py` | the batched fix: `_read_h5ad`, a one-purpose wrapper that silences anndata's duplicate-name notice; `open_adata`'s two reads go through it |
| `tests/test_integrity.py` | +544 lines: section 6, 54 orientation tests |
| `tests/test_contract.py` | +3 tests for the new boolean key |

`git status --short` shows exactly those six and nothing else.

## How it decides

Three weights, as the brief specifies, and the shape is never one of them:

- **Identifier morphology.** Decisive where the shape is *distinctive*: an Ensembl accession, a
  `gene_`/`feature_` prefix, a `cell_`/`barcode_` prefix, a 10x barcode. Only corroborating where
  it is not — see the symbol-shape decision below.
- **Axis metadata column names.** `highly_variable` on `obs`, `cell_type` on `var`. Strong, and a
  gene-only and a cell-only name on the same axis is `conflict`, not a tie-break.
- **Shape.** Reported in the detail with `shape_is_context_only: True`, and voted with never.

Sampling is up to 500 labels an axis at evenly spaced indices, a pure function of the axis length,
and a signal needs a two-thirds majority of the sample. The matrix is never touched, so the check
costs the same on two million cells as on a fixture.

## Deviations from the brief

1. **The `symbol` morphology is no longer decisive on its own** (see Decisions, 1). The brief's
   decision table and its three weights are unchanged; what changed is which morphologies count as
   weight A. This came out of self-review and is the one substantive departure from the brief as
   written.
2. **`n_cells` is not in the gene-axis column list**, though it is a plausible member. Reason in
   Decisions, 3.
3. **The CLI duplicate-name test lives in `tests/test_integrity.py`,** with a docstring saying so.
   It belongs in `tests/test_cli.py`, which is not mine this step.
4. **Runtime, measured, not a finding.** `tests/test_integrity.py` takes 3.2s against 2.1s before
   this step, for 24 more tests. The only test that writes a file is the transposed round trip
   (400 x 600, a few hundred KB in a temp dir); nothing opens backed files repeatedly. Recorded so
   the next person does not re-measure it.
5. **The first full-suite queue run was discarded.** It waited ~25-30 minutes behind another repo's
   run — the queue working as intended, not a fault — and then started a few minutes after I had
   begun the self-review fix edits, so its numbers describe a half-edited tree that never existed.
   A confident green tick measured in the wrong environment is this package's own bug class turned
   inward, so it was thrown away rather than quoted, and a clean run was queued once lint and the
   two greps were final. The clean run got a slot immediately and is the only full-suite number
   quoted anywhere in this report. Its own tally line did not reach the log file — the counts
   below were recovered from the progress output (451 characters, 11 of them `F`) and checked
   against `pytest tests --collect-only -q`, which collects 451.

## Decisions made

1. **A symbol-shaped axis does not name an axis by itself.** `_SYMBOL` matches any short upper-case
   token, so `A1 ... H12` (a plate), `CTRL1 ... KO12` (a pseudobulk design) and `GSM4293024` (an
   accession) are all symbol-shaped and none is a gene. A majority of them now reads
   `genes_provisional`, which becomes `genes` only if the same axis carries a gene-only column or
   the *other* axis reads as cells, and `unknown` otherwise. The promotion is **status-neutral** —
   `genes` against `cells` fails where `unknown` against `cells` also fails, and `cells` against
   `genes` passes where `cells` against `unknown` also passes — so it changes which reason is
   reported, never a verdict. Checked by hand over all nine table entries before implementing.
2. **The barcode shape is generous about decorations.** Real barcodes arrive wearing `-1`, `-1-0`,
   `-1_1`, `.1`, `-L001`, `-1-TSP2`, and one or two prefix segments. What identifies them is the
   12-or-more-base run, and no gene identifier has one. Eleven spellings are pinned one test each.
3. **`n_cells` contributes nothing.** It is `var`'s after `filter_genes`, but it is also the
   standard `obs` column of a pseudobulk or metacell object. The list's own rule is "names that
   cannot belong to both axes", so it fails that rule and is out, with the reason in a comment so
   nobody adds it back.
4. **No organism-specific gene-id patterns.** `FBgn...`, `WBGene...`, `AT1G01010`, `Zm00001d...`
   would each be decisive and each is a small, verifiable regex, but they are outside the brief's
   three morphologies. They read as `unknown` today, which costs those files a warning and never a
   wrong answer. Raised under "For the planner" rather than added.
5. **Readings are combined through a list, not a set.** A set's iteration order would otherwise be
   able to reach a verdict.
6. **One record, always.** Both axis reads sit inside one `try/except Exception` that returns
   `warn` with `reason: internal_error`. A check that returns nothing reads as green.
7. **`tests/test_cli.py` left failing,** per the brief. Not touched.

## Test summary

Measured on the final tree, directly:

| Command | Result |
|---|---|
| `pytest tests/test_integrity.py` | **169 passed** (145 before this step; 54 of them orientation) |
| `pytest tests/test_contract.py tests/test_results.py` | **97 passed** |
| `pytest tests/test_integrity.py tests/test_contract.py tests/test_results.py` | **266 passed** in 3.4s |
| `pytest tests/test_cli.py` | **11 failed, 19 passed** — expected, not mine (below) |
| `ruff check .` | All checks passed |
| `ruff format --check .` | 31 files already formatted |
| full suite through the dashboard queue | **451 collected, 440 passed, 11 failed** — all 11 in `tests/test_cli.py` |

### `tests/test_cli.py`, untouched

11 failed, 19 passed. Every failure is one hard-coded tally that is off by exactly one `skipped`
now that a seventh check registers — for example
`assert '1 failed, 0 warned, 2 passed, 3 skipped' in ...` against an actual
`1 failed, 0 warned, 2 passed, 4 skipped`. No failure is about orientation behaviour. The failing
tests are `test_clean_file_exits_zero_and_passes`,
`test_duplicate_obs_index_fails_and_names_the_duplicate`,
`test_severity_warn_turns_a_failure_into_a_warning_and_exit_zero`,
`test_strict_promotes_that_pinned_warning_back_to_a_failure`,
`test_severity_skip_silences_a_failure`, `test_severity_fail_does_not_promote_a_passing_check`,
`test_no_integrity_section_is_skipped_not_passed`, `test_an_undeclared_key_is_skipped_not_passed`,
`test_a_false_requirement_is_skipped_not_passed`, `test_an_h5ad_without_x_is_still_readable` and
`test_a_non_ascii_label_does_not_crash_a_legacy_console`.

The planner reports having replaced those tallies on `main` with values derived from the registry,
so the two halves should meet on merge and these 11 should simply pass. Left failing deliberately;
not fixed here even after a late run.

## Done when

| # | Gate | Result |
|---|---|---|
| 1 | `pytest tests/test_integrity.py -q` | pass, 169 |
| 2 | `pytest tests/test_contract.py tests/test_results.py -q` | pass, 97 |
| 3 | `len(CHECK_IDS) == 7`, first six unchanged and in order | confirmed; printed `7 7` and `integrity.orientation_plausible` last |
| 4 | `ruff check . && ruff format --check .` | both clean |
| 5 | no matrix read (`grep` for `adata.X[`, `.nnz`, `toarray()`) | no hit (exit 1) |
| 6 | no shape vote (`grep` for `n_vars`/`n_obs` comparisons) | no hit (exit 1) |
| 7 | G1-G4 recorded | below |
| 8 | `tests/test_cli.py` failures listed, untouched | above |

Also run by hand, end to end: a synthetic 50 x 80 file written through `adata.T`, read back as
80 x 50, checked with a real contract. Output:

```
  FAIL  integrity.orientation_plausible  the axes are swapped: obs (80 of 80 Ensembl-shaped)
        carries gene identifiers and var (50 of 50 barcode-shaped) carries cell identifiers;
        the file looks stored genes x cells -- `adata.T` before writing; shape is 80 x 50,
        which was not used as evidence
```

Exit code 1. The file lives in the scratchpad, not the repo.

## G1-G4

- **G1 — `obs_names` are `str`. Confirmed.** Every test reads labels straight out of the index and
  matches them, with no `.astype(str)`, including after a write-and-read round trip. `_label_class`
  still calls `str(label)` defensively, which costs nothing and means a categorical or integer index
  classifies as `unknown` instead of raising.
- **G2 — `adata.T` carries `obs` and `var` across. Confirmed.**
  `test_a_genuinely_transposed_file_on_disk_fails` asserts, on the file read back from disk, that
  the gene-only column list on `obs` is `['highly_variable']` and the cell-only list on `var` is
  `['cell_type']`. The metadata signal and the morphology signal agree, as the brief guessed.
- **G3 — `np.linspace` is stable for these lengths. Confirmed, with one note.** Positions were
  printed for 499, 501, 5000 and 100000 and are integral and evenly spaced, and two runs of the
  whole check give byte-identical details. The note: `np.rint` is half-to-even, so an exact `.5`
  step would be a float edge; it is reached only through `np.unique` over integers, which is why
  this is a note and not a risk.
- **G4 — the duplicate-name warning has a stable message. Confirmed here, untested on the other two
  CI legs.** A subprocess test runs the CLI on a file with a duplicate label and asserts the user's
  stderr is **empty** while the duplicate is still reported on stdout. The filter is matched on
  `.*names are not unique.*` rather than on a category, so a reworded anndata message would leak the
  notice again rather than break the build — the test would catch it on 3.11 and 3.12 too, but only
  3.13 was exercised here.

## Self-review

One fresh Opus reviewer, no prior context, given the plan, the brief and the full diff, asked the
brief's question: *on which real file does this check state the wrong axis with confidence, and
which ordinary file does it call indeterminate?* It ran the code against constructed real-world
label sets rather than reading it. Seven findings, ranked; all triaged, four acted on.

| # | Finding | Disposition |
|---|---|---|
| 1 | **False `pass` on a transposed file.** A mouse plate stored genes x wells: `obs` = Title-case mouse symbols (`unknown`), `var` = `A1 ... P24` (symbol → genes, decisively) → `PASS var_is_genes_obs_unknown`. Same on pseudobulk `CTRL1 ... KO12`, on GEO accessions, on transposed scATAC. | **Fixed** (Decision 1). Now `warn indeterminate`. Pinned by `test_a_plate_against_unrecognised_gene_names_is_not_a_pass`. |
| 2 | **False `pass` with full confidence** on a guide-capture matrix stored features x cells: `obs` = 20-nt protospacers (barcode → cells), `var` = wells (symbol → genes) → `PASS cells_x_genes`. | **Accepted as a known residue, not fixed.** Survives the fix: both axes carry positive, mutually corroborating evidence, and nothing short of a biological claim separates a bare 20-mer protospacer from a cell barcode. Recorded under Risks. |
| 3 | **False `fail` on an upright file** — the mirror of 1: wells x mouse symbols → `FAIL obs_carries_gene_identifiers`, telling a correct file to transpose itself. Also Seurat `...AAACCTG.1` and cellxgene `...-1-0` row labels. | **Fixed.** Now `warn indeterminate` with no `adata.T` in the message; `test_wells_on_obs_do_not_fail_an_upright_file`. The two barcode spellings are fixed by Finding 6's change. |
| 4 | **False `fail` from metadata alone:** `n_cells` is the standard `obs` column of a pseudobulk object, so it violated the list's own "cannot belong to both axes" rule. | **Fixed** (Decision 3). `test_n_cells_on_obs_contributes_nothing`. |
| 5 | **`conflicting_evidence` on the commonest `.h5ad` flavour:** cellxgene's `AAACCCAAGAAACTCA-1-0` fell through the single-suffix barcode shape to the symbol shape at exactly 20 characters, so the verdict turned on a character count. | **Fixed** (Decision 2). `test_the_cellxgene_spelling_passes_with_both_axes_read`. |
| 6 | **`indeterminate` on ordinary files:** `10X_P7_4_AAACCTGAGAAACCAT-1`, `donor1_tissueA_...-1`, `...-1_1`, `...-L001`, `...-1-TSP2` all read as `unknown` under the rigid prefix/suffix shape. | **Fixed** (Decision 2). Eleven spellings, one test each, plus `test_a_gene_identifier_is_never_read_as_a_barcode` so the wider shape cannot swallow `ENSG...`, `MT-CO1`, `AT1G01010` or `TTN`. |
| 7 | `conflicting_evidence` on an upright CRISPR guide-capture matrix where both axes read as cells. | **Rejected as a fix, accepted as correct behaviour.** Both axes genuinely look like cells; `warn` is the honest answer and the brief's rule makes contradictory evidence a warning by design. |

The reviewer also confirmed, independently: no matrix read, no shape vote, deterministic sampling
(it re-derived the positions for several lengths and diffed two runs), the decision table matching
the brief row for row with no reachable `KeyError`, exactly one record per id, and no mutation of
the input.

Two gaps it found in my **tests**, both now closed:

- The shape-voting tests were shape-symmetric, so a check that *did* vote on the shape would have
  survived them. Added `test_the_labels_win_against_the_shape`: 60 cells x 20 genes must pass and
  20 x 60 must fail, which is the reverse of what counting the axes would say.
- The two-thirds threshold was only pinned as "more than half". Added
  `test_two_thirds_of_ten_is_seven`: seven of ten reads as cells, six of ten reads as nothing.

Its remaining note — that no test used a cell-id spelling other than a bare 16-mer or `cell_N`, and
none used a non-human gene symbol — is closed by the eleven barcode spellings and by the Title-case
mouse symbols now in the suite.

## For the planner

1. **Organism-specific gene accessions** (`FBgn`, `WBGene`, `AT1G`, `Zm00001d`) are each a small
   decisive regex and would turn a warning into a pass on fly, worm, Arabidopsis and maize files.
   Out of this brief's three morphologies, so not added. *Recommendation: a later append-only
   addition, with one test per organism; it needs no new check id and no contract change.*
2. **The guide-capture residue (Finding 2)** is the one case where this check can still state the
   wrong axis with confidence. The only fixes I can see are a biological claim (a protospacer
   library) or refusing to pass any file whose `var` is symbol-shaped-only, which would drop the
   common barcodes-x-symbols pass. *Recommendation: leave it, and document it in the check's user
   docs when stage 4 writes them.*
3. **`check_orientation` defaults to absent, hence `skipped`.** Whether the shipped example
   contract turns it on is a stage-4 decision, not mine. *Recommendation: on — it is the cheapest
   check in the suite and the one that validates the others.*

## Risks

- **A guide-capture or lineage-barcode matrix stored features x cells can still pass confidently**
  (Finding 2). Bounded: it needs short DNA tags on one axis and symbol-shaped labels on the other.
- **The symbol shape now warns where it used to decide.** Deliberate, but it means plate-based and
  pseudobulk files get a warning rather than a pass unless they carry one recognised column name.
  That is the brief's rule working, and it will read as noise to someone with an in-house scheme.
- **The duplicate-name filter is matched on a message string** (G4). A reworded anndata message
  leaks the notice to stderr again; it does not break anything and a test catches it.
- **The gene-axis and cell-axis column lists are a convention, not a standard.** They are
  append-only and a name that can sit on either axis has to stay out — Finding 4 is what happens
  when one slips in.

## Blocked

Nothing.
