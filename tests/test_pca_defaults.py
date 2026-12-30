import gzip
from unittest.mock import patch

import pandas as pd
from click.testing import CliRunner

from dna.cli import main
from dna.init_env import _check_tool
from dna.qc import _check_reference_calls
from scripts.panel import filter_calls, passing_depth


def test_run_defaults_to_pca(tmp_path):
    vcf = tmp_path / "in.vcf"
    vcf.touch()
    with (
        patch("dna.init_env.run_check", return_value=True) as check,
        patch("dna.qc.run_qc"),
        patch("dna.merge.merge_with_hgdp"),
        patch("dna.pca.run_pca") as pca,
        patch("dna.admixture.run_admixture") as cluster,
        patch("dna.plot.make_all_plots") as plots,
    ):
        args = ["run", "--vcf", str(vcf), "--out", str(tmp_path)]
        result = CliRunner().invoke(main, args)
        assert result.exit_code == 0, result.output
        assert not check.call_args.kwargs["require_admixture"]
        pca.assert_called_once()
        cluster.assert_not_called()
        assert not plots.call_args.kwargs["regional_scores"]
        result = CliRunner().invoke(main, args + ["--k", "5,7"])
        assert result.exit_code == 0, result.output
        assert check.call_args.kwargs["require_admixture"]
        assert cluster.call_args.kwargs["ks"] == [5, 7]
        assert not plots.call_args.kwargs["regional_scores"]


def test_replot_neighbors_and_optional_scores(tmp_path):
    pca = tmp_path / "pca"
    pca.mkdir()
    # Weight PC1 strongly. The first reference is closest without weighting only.
    rows = ["USER U 0 0 0 0", "F A 1 0 0 0", "F UNKNOWN 0 2 0 0"]
    rows.extend(f"F R{i} 0 1 0 0" for i in range(29))
    (pca / "pca.eigenvec").write_text("\n".join(rows))
    (pca / "pca.eigenval").write_text("10\n1\n1\n1\n")
    (tmp_path / "hgdp_pop_labels.tsv").write_text(
        "Sample\tSuperPop\nA\tAFR\n" + "".join(f"R{i}\tEUR\n" for i in range(29))
    )
    args = ["plot", "--results", str(tmp_path), "--ref-dir", str(tmp_path)]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.exception
    assert {p.name for p in tmp_path.glob("*.png")} == {"pca_PC1_PC2.png", "pca_PC3_PC4.png"}
    table = pd.read_csv(tmp_path / "pca_neighbors.tsv", sep="\t", index_col=0)
    assert table["neighbor_count"].to_dict() == {"Europe": 29, "Unknown": 1, "Africa": 0}
    assert table["panel_count"].sum() == 31
    assert CliRunner().invoke(main, args + ["--with-admixture"]).exit_code != 0

    admix = tmp_path / "admixture"
    admix.mkdir()
    (admix / "merged.2.Q").write_text("0.9 0.1\n0.2 0.8\n0.1 0.9\n")
    (admix / "merged.fam").write_text("USER U 0 0 0 -9\nF A 0 0 0 -9\nF R0 0 0 0 -9\n")
    (admix / "admixture_K2.log").write_text("CV error (K=2): 0.456")
    result = CliRunner().invoke(main, args + ["--with-admixture", "--regional-scores"])
    assert result.exit_code == 0, result.exception
    for name in ("admixture_K2.png", "ancestry_pie_K2.png", "pca_ancestry_knn.png"):
        assert (tmp_path / name).is_file()


def test_variant_only_warning(tmp_path, capsys):
    for gt, warn in [("0/1", True), ("0|0", False), ("0/0", False)]:
        path = tmp_path / "input.vcf.gz"
        with gzip.open(path, "wt") as out:
            out.write(f"1\t2\t.\tA\tG\t.\tPASS\t.\tGT:DP\t{gt}:23\n")
        _check_reference_calls(path)
        assert ("Warning" in capsys.readouterr().out) == warn


def test_unusable_executable_fails():
    with patch("shutil.which", return_value="/plink"), patch("subprocess.run", side_effect=OSError):
        assert not _check_tool("plink").ok


def test_filter_reference_calls_and_conflicts(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    fields = dict(DP="20", AD="20,0", PL="0,60,200")
    assert passing_depth("0/0", fields) == 20
    assert passing_depth("0/0", dict(fields, DP="2")) is None
    assert passing_depth("0/0", dict(fields, PL="0,1,100")) is None
    with gzip.open("allcalls.vcf.gz", "wt") as f:
        for pos in [1, 2]:
            f.write(f"chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT:DP:AD:PL\t0/0:20:20,0:0,60,200\n")
    (tmp_path / "old.vcf").write_text("chr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\n")
    filter_calls("old.vcf")
    calls = (tmp_path / "panel.vcf").read_text()
    assert "chr1:1:A:G" not in calls and "chr1:2:A:G" in calls
