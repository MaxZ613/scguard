"""Synthetic AnnData and contract fixtures.

Everything here is built from scratch in `tmp_path` (`cell_0`, `gene_0`, `donor_A`); no real or
personal data is ever opened, and no `.h5ad` is ever committed.

Fixture hazard, learned the hard way: an `obs` column built as an index-less `pd.Series` inside
a `DataFrame` with string row labels aligns against its own `RangeIndex`, fills the column with
`NaN`, and then fails on write with a misleading error. Always pass `index=`.
"""

from __future__ import annotations

import warnings
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import anndata
import numpy as np
import pandas as pd
import pytest
import yaml


def summary_line(*, failed: int = 0, warned: int = 0, passed: int = 0) -> str:
    """The reporter's tally line, with `skipped` derived from the registry rather than written.

    Every check not named in the call has no key in the contract under test, so it skips. Saying
    it that way means registering a new check touches these tests only when it changes a *verdict*,
    which is the thing worth being told about. Thirteen hand-written tallies broke the moment stage
    2a registered four checks; patching the numbers by hand would have made them pass again without
    anyone seeing which had changed for the wrong reason.
    """
    from scguard.checks import CHECK_COMMAND_IDS

    accounted = failed + warned + passed
    assert accounted <= len(CHECK_COMMAND_IDS), (
        f"{accounted} verdicts asked for, but only {len(CHECK_COMMAND_IDS)} checks are registered"
    )
    return f"{failed} failed, {warned} warned, {passed} passed, {len(CHECK_COMMAND_IDS) - accounted} skipped"


def make_adata(
    *,
    obs_names: Sequence[str] | None = None,
    var_names: Sequence[str] | None = None,
    n_obs: int = 4,
    n_vars: int = 3,
    obs: Mapping[str, Sequence[Any]] | None = None,
    layers: Sequence[str] = (),
) -> anndata.AnnData:
    """A small, fully deterministic in-memory AnnData."""
    rows = list(obs_names) if obs_names is not None else [f"cell_{i}" for i in range(n_obs)]
    cols = list(var_names) if var_names is not None else [f"gene_{j}" for j in range(n_vars)]

    values = np.arange(len(rows) * len(cols), dtype=np.float32).reshape(len(rows), len(cols))
    obs_df = pd.DataFrame(index=pd.Index(rows))
    for name, column in (obs or {}).items():
        obs_df[name] = pd.Series(list(column), index=obs_df.index)  # index= -- see the module docstring
    var_df = pd.DataFrame(index=pd.Index(cols))

    with warnings.catch_warnings():
        # Duplicate labels are the point of several fixtures; anndata warns about them.
        warnings.filterwarnings("ignore", message=".*names are not unique.*", category=UserWarning)
        adata = anndata.AnnData(X=values, obs=obs_df, var=var_df)
        for layer in layers:
            adata.layers[layer] = values.copy()
    return adata


@pytest.fixture
def write_h5ad(tmp_path: Path):
    """Write a synthetic `.h5ad` into `tmp_path` and return its path."""

    def _write(name: str = "data.h5ad", **kwargs: Any) -> Path:
        adata = make_adata(**kwargs)
        target = tmp_path / name
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*names are not unique.*", category=UserWarning)
            adata.write_h5ad(target)
        return target

    return _write


@pytest.fixture
def write_contract(tmp_path: Path):
    """Write a contract into `tmp_path`. Takes a mapping or raw YAML text."""

    def _write(body: Mapping[str, Any] | str, name: str = "contract.yaml") -> Path:
        target = tmp_path / name
        text = body if isinstance(body, str) else yaml.safe_dump(dict(body), sort_keys=True)
        target.write_text(text, encoding="utf-8")
        return target

    return _write


@pytest.fixture
def build_adata():
    """`make_adata` as a fixture.

    A fixture, not a `from conftest import make_adata`: that import resolves to the *root*
    conftest under pytest's importlib import mode and takes the whole module's collection down
    with it. It works today only through sys.path ordering.
    """
    return make_adata


@pytest.fixture
def write_h5ad_without_x(tmp_path: Path):
    """A legal `.h5ad` with no `X` at all -- data lives in a layer.

    Backed mode cannot open one of these (it raises on the missing `X` dataset), so this is
    the fixture that holds the CLI's fallback honest.
    """

    def _write(name: str = "no-x.h5ad") -> Path:
        rows = ["cell_0", "cell_1"]
        cols = ["gene_0", "gene_1"]
        adata = anndata.AnnData(
            obs=pd.DataFrame(index=pd.Index(rows)),
            var=pd.DataFrame(index=pd.Index(cols)),
        )
        adata.layers["counts"] = np.zeros((len(rows), len(cols)), dtype=np.float32)
        target = tmp_path / name
        adata.write_h5ad(target)
        return target

    return _write
