# scguard

Deterministic contract checks for AnnData (`.h5ad`) objects, for the gaps **between** single-cell / ML
pipeline steps.

`scguard` looks for the bugs that do not raise: counts that were already log-normalised and got
normalised again, an `X` full of `NaN`, a `layers["counts"]` quietly overwritten in place, donors
leaking across a train/test split. It reads, judges and reports. It never modifies your data.

It is **not** a portal or ontology curation checker — that is
[`cellxgene-schema`](https://github.com/chanzuckerberg/single-cell-curation) — and it makes no
biological-correctness claims.

> **Status: in development.** The CLI described below is not built yet; see
> [docs/plan.md](docs/plan.md) for the v1 scope and stages.

## Install

```
pip install -e ".[dev]"
```

## Use

```
scguard check data.h5ad --contract contract.yaml
scguard diff pre.h5ad post.h5ad --contract contract.yaml
```

Both print a short human summary by default, emit structured `pass` / `warn` / `fail` / `skipped`
records with `--json`, and exit non-zero on a hard failure, so they can gate a pipeline.

Exit codes: `0` all good, `1` at least one check failed, `2` scguard could not run (bad contract,
unreadable file).

## Contract

Every threshold lives in the contract, never in the code. A check whose section is absent reports
`skipped`, never `pass`; an unknown key is an error, so a typo cannot read as all-green.

See [docs/plan.md](docs/plan.md) for the current schema.

## Licence

MIT — see [LICENSE](LICENSE).
