"""Sensitivity checks using label tables, PC coordinates and invalid inputs."""

import numpy as np
import pytest
from click.testing import CliRunner

from dna.cli import main
from dna.sensitivity import Panel, draws, nearest, panels, read_labels, read_panel
from dna.sensitivity_report import _summary, _table


def test_region_only_labels_do_not_invent_populations(tmp_path):
    path = tmp_path / "labels.tsv"
    path.write_text("Sample\tSuperPop\na\tEAS\nb\tMID\nc\tEUR\n")
    regions, groups = read_labels(path, ["a", "b", "c", "d"])
    assert list(regions) == ["EAS", "MID", "EUR", "Unknown"]
    assert set(groups) == {"Unknown"}
    world, asia, east, five = panels(regions, groups)
    assert list(world.idx) == [0, 1, 2, 3]
    assert list(asia.idx) == [0, 1]
    assert list(east.idx) == [0]
    assert not len(five.idx)


def test_gnomad_labels_join_by_id(tmp_path):
    path = tmp_path / "metadata.tsv"
    path.write_text(
        "s\thgdp_tgp_meta.Genetic.region\thgdp_tgp_meta.Population\n"
        "a\tEAS\tCHB\nb\tEAS\tHan\nc\tEAS\tKHV\n"
    )
    region, group = read_labels(path, ["c", "b", "a"])
    assert list(group) == ["KHV", "Han", "CHB"]
    assert list(panels(region, group)[-1].idx) == [0, 2]
    with path.open("a") as f:
        f.write("a\tEAS\tCHB\n")
    with pytest.raises(ValueError, match="Duplicate"):
        read_labels(path, ["a"])


def test_balancing_matches_control_size_excludes_unknown_and_is_seeded():
    labels = np.array(["Unknown"] + ["A"] * 23 + ["B"] * 17)
    panel = Panel("global", np.arange(len(labels)), labels)
    balanced, control = draws(panel, np.random.default_rng(1))
    assert sum(labels[balanced] == "A") == sum(labels[balanced] == "B") == 17
    for ids, again in zip((balanced, control), draws(panel, np.random.default_rng(1))):
        assert len(set(ids)) == len(ids) == 34
        assert 0 not in ids
        np.testing.assert_array_equal(ids, again)


def test_weighted_pc_rank_and_reference_indices():
    # Rows hold PC coordinates. Last row is the query, never a neighbor.
    x = np.array([[1, 0, 0], [0, 2, 10], [0, 0, 0]])
    values = np.array([10, 2, 1])
    refs = np.array([7, 12])
    assert nearest(refs, x, values, 2).tolist() == [12, 7]
    assert nearest(refs, x, values, 3).tolist() == [7, 12]


def test_tied_leaders_and_safe_report_text():
    rows = [dict(nref=90, top=["A", "B"], used=200, overlap=14)]
    assert _summary(rows)[-1] == "A + B (1)"
    assert "<script>" not in _table(["Label"], [["<script>"]])


def test_input_errors(tmp_path):
    (tmp_path / "merged.fam").write_text("USER a 0 0 0 -9\nUSER b 0 0 0 -9\n")
    with pytest.raises(ValueError, match="one USER"):
        read_panel(tmp_path)
    args = [
        "sensitivity",
        "--results",
        str(tmp_path),
        "--labels",
        str(tmp_path / "merged.fam"),
    ]
    for opt, value in [("--repeats", "0"), ("--seed", "-1"), ("--sizes", "a,3")]:
        res = CliRunner().invoke(main, args + [opt, value])
        assert res.exit_code == 2
        assert opt in res.output
    res = CliRunner().invoke(main, args)
    assert res.exit_code == 1
    assert "merged.fam" in res.output
