"""Rendering: the human summary and the JSON envelope."""

from __future__ import annotations

import json

import numpy as np

from scguard.report import render_human, render_json
from scguard.results import CheckResult, Status, build_envelope

OBS = "integrity.obs_index_unique"
VAR = "integrity.var_index_unique"


def results() -> list[CheckResult]:
    return [
        CheckResult(VAR, Status.SKIPPED, "not declared", {"reason": "key_absent"}),
        CheckResult(OBS, Status.FAIL, "obs index has 1 duplicated label(s)", {"n_obs": 4}),
    ]


def test_the_header_names_the_subcommand_that_produced_the_results():
    """A `diff` run must not head its output `scguard check`.

    The verb was hardcoded while `check` was the only subcommand. A header that misdescribes
    what was measured is this tool's own bug class: confident, well-formed, and about something
    other than what the reader asked.
    """
    assert render_human("f.h5ad", results()).startswith("scguard check f.h5ad")
    assert render_human("pre.h5ad -> post.h5ad", results(), verb="diff").startswith(
        "scguard diff pre.h5ad -> post.h5ad"
    )


def test_human_summary_names_every_check_and_its_message():
    text = render_human("f.h5ad", results())
    assert "f.h5ad" in text
    assert OBS in text and VAR in text
    assert "obs index has 1 duplicated label(s)" in text
    assert text.endswith("\n")


def test_human_summary_always_shows_all_four_counts():
    text = render_human("f.h5ad", results())
    assert "1 failed, 0 warned, 0 passed, 1 skipped" in text


def test_human_summary_spells_out_that_skipped_is_not_a_pass():
    assert "not a pass" in render_human("f.h5ad", results())
    assert "not a pass" not in render_human("f.h5ad", [CheckResult(OBS, Status.PASS, "ok")])


def test_human_summary_orders_by_check_id_whatever_the_input_order():
    text = render_human("f.h5ad", results())
    assert text.index(OBS) < text.index(VAR)


def test_human_summary_is_deterministic():
    assert render_human("f.h5ad", results()) == render_human("f.h5ad", list(reversed(results())))


def test_human_summary_mentions_strict_only_when_strict():
    assert "--strict" in render_human("f.h5ad", results(), strict=True)
    assert "--strict" not in render_human("f.h5ad", results())


def test_human_summary_survives_no_checks():
    text = render_human("f.h5ad", [])
    assert "no checks ran" in text
    assert "0 failed, 0 warned, 0 passed, 0 skipped" in text


def test_json_parses_and_carries_the_whole_envelope():
    payload = json.loads(render_json(build_envelope("f.h5ad", results(), command="check")))
    assert set(payload) == {
        "schema_version",
        "tool_version",
        "command",
        "target",
        "counts",
        "exit_code",
        "checks",
    }
    assert payload["counts"] == {"pass": 0, "warn": 0, "fail": 1, "skipped": 1}
    assert sum(payload["counts"].values()) == len(payload["checks"])
    assert [check["id"] for check in payload["checks"]] == [OBS, VAR]
    assert payload["checks"][0]["details"] == {"n_obs": 4}


def test_json_ends_with_a_newline():
    assert render_json(build_envelope("f.h5ad", results(), command="check")).endswith("\n")


def test_json_encodes_numpy_scalars_in_details():
    record = CheckResult(OBS, Status.PASS, "ok", {"n_obs": np.int64(4), "frac": np.float32(0.5)})
    payload = json.loads(render_json(build_envelope("f.h5ad", [record], command="check")))
    assert payload["checks"][0]["details"]["n_obs"] == 4
    assert payload["checks"][0]["details"]["frac"] == 0.5


def test_json_degrades_an_unencodable_detail_instead_of_crashing():
    record = CheckResult(OBS, Status.PASS, "ok", {"what": object()})
    payload = json.loads(render_json(build_envelope("f.h5ad", [record], command="check")))
    assert "object object" in payload["checks"][0]["details"]["what"]


def test_the_envelope_names_the_subcommand_that_produced_it():
    """A reader must not have to infer the command from the ids or from a `->` in `target`.

    The human header carried exactly that inference as a default and announced `scguard check`
    over a diff's results; the envelope says it outright instead.
    """
    assert json.loads(render_json(build_envelope("f.h5ad", results(), command="check")))["command"] == "check"
    assert (
        json.loads(render_json(build_envelope("pre -> post", results(), command="diff")))["command"] == "diff"
    )
