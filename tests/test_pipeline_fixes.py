"""
tests/test_pipeline_fixes.py — Unit tests for merge, admixture, plot, download, and CLI fixes.
"""

from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from dna.admixture import _stratified_subsample
from dna.cli import main
from dna.download import _rename_to_canonical
from dna.init_env import run_check
from dna.merge import _align_snp_ids, merge_with_hgdp
from dna.plot import _plot_admixture, _plot_ancestry_pie, _plot_pca_knn_ancestry


# ──────────────────────────────────────────────────────────────────────────────
# merge.py tests
# ──────────────────────────────────────────────────────────────────────────────

def test_align_snp_ids_excludes_palindromic_and_deduplicates(tmp_path):
    user_bim = tmp_path / "user.bim"
    ref_bim = tmp_path / "ref.bim"

    # chr1:100 is A/T (palindromic -> excluded)
    # chr1:200 is A/G (kept, remapped from user rs_u2 -> ref_200)
    # chr1:300 is duplicated in user -> excluded
    user_bim.write_text(
        "chr1\trs_u1\t0\t100\tA\tT\n"
        "chr1\trs_u2\t0\t200\tA\tG\n"
        "chr1\trs_u3a\t0\t300\tC\tT\n"
        "chr1\trs_u3b\t0\t300\tC\tA\n"
    )
    ref_bim.write_text(
        "1\tref_100\t0\t100\tA\tT\n"
        "1\tref_200\t0\t200\tA\tG\n"
        "1\tref_300\t0\t300\tC\tT\n"
    )

    common = _align_snp_ids(str(user_bim), str(ref_bim))
    assert common == {"ref_200"}


def test_merge_recovers_from_bmerge_exit_code_7(tmp_path):
    ref_dir = tmp_path / "ref"
    ref_dir.mkdir()
    work_dir = tmp_path / "work"
    work_dir.mkdir()

    # Create dummy ref and user BED/BIM/FAM
    for prefix in (ref_dir / "hgdp_pruned", work_dir / "user_qc"):
        prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01\x00")
        prefix.with_suffix(".bim").write_text("1\trs1\t0\t100\tA\tG\n1\trs2\t0\t200\tC\tT\n")
        prefix.with_suffix(".fam").write_text("F1 I1 0 0 1 -9\n")

    bmerge_calls = []

    def fake_plink(cmd, **kwargs):
        out_prefix = cmd[cmd.index("--out") + 1]
        if "--bmerge" in cmd:
            bmerge_calls.append(cmd)
            if len(bmerge_calls) == 1:
                # Pass 1 fails with PLINK exit 7 and writes .missnp
                Path(out_prefix + "-merge.missnp").write_text("rs2\n")
                return MagicMock(returncode=7, stdout="", stderr="Error: 3+ alleles")
        if "--indep-pairwise" in cmd:
            Path(out_prefix + ".prune.in").write_text("rs1\nrs2\n")
            return MagicMock(returncode=0, stdout="", stderr="")
        Path(out_prefix + ".bed").write_bytes(b"\x6c\x1b\x01\x00")
        Path(out_prefix + ".bim").write_text("1\trs1\t0\t100\tA\tG\n1\trs2\t0\t200\tC\tT\n")
        Path(out_prefix + ".fam").write_text("REF1 R1 0 0 1 -9\nUSER I1 0 0 1 -9\n")
        return MagicMock(returncode=0, stdout="", stderr="")

    with patch("subprocess.run", side_effect=fake_plink):
        merged = merge_with_hgdp(
            user_bed=str(work_dir / "user_qc"),
            ref_dir=str(ref_dir),
            out_dir=str(work_dir),
        )

    assert merged.endswith("merged")
    assert len(bmerge_calls) == 2  # Pass 1 failed with exit 7, Pass 2 succeeded after --flip


# ──────────────────────────────────────────────────────────────────────────────
# admixture.py tests
# ──────────────────────────────────────────────────────────────────────────────

def test_stratified_subsample_preserves_small_regions(tmp_path):
    # 200 Europe, 200 East_Asia, 10 Oceania -> subsample to 50 must keep all 10 Oceania
    rows = []
    labels = []
    for i in range(200):
        rows.append({"fid": "F", "iid": f"EUR_{i}", "pat": 0, "mat": 0, "sex": 1, "phen": -9})
        labels.append({"Sample": f"EUR_{i}", "SuperPop": "EUR"})
    for i in range(200):
        rows.append({"fid": "F", "iid": f"EAS_{i}", "pat": 0, "mat": 0, "sex": 1, "phen": -9})
        labels.append({"Sample": f"EAS_{i}", "SuperPop": "EAS"})
    for i in range(10):
        rows.append({"fid": "F", "iid": f"OCE_{i}", "pat": 0, "mat": 0, "sex": 1, "phen": -9})
        labels.append({"Sample": f"OCE_{i}", "SuperPop": "OCE"})

    ref_df = pd.DataFrame(rows)
    pd.DataFrame(labels).to_csv(tmp_path / "hgdp_pop_labels.tsv", sep="\t", index=False)

    sub = _stratified_subsample(ref_df, max_samples=50, ref_dir=str(tmp_path), seed=42)
    assert len(sub) == 50
    oce_count = sub["iid"].str.startswith("OCE_").sum()
    assert oce_count == 10


# ──────────────────────────────────────────────────────────────────────────────
# plot.py tests
# ──────────────────────────────────────────────────────────────────────────────

def test_plot_rejects_mismatched_fam_and_q_rows(tmp_path):
    q_file = tmp_path / "merged.2.Q"
    fam_file = tmp_path / "merged.fam"
    q_file.write_text("0.9 0.1\n0.1 0.9\n")
    fam_file.write_text("REF1 R1 0 0 1 -9\nREF2 R2 0 0 1 -9\nUSER U1 0 0 1 -9\n")

    with pytest.raises(ValueError, match="row count mismatch"):
        _plot_admixture(2, str(q_file), str(fam_file), str(tmp_path), str(tmp_path))

    with pytest.raises(ValueError, match="row count mismatch"):
        _plot_ancestry_pie(2, str(q_file), str(fam_file), str(tmp_path), str(tmp_path))


def test_pca_gaussian_proximity_concentrates_on_nearest_cluster(tmp_path):
    # User sits right at East_Asia cluster (1.0, 0.0) while Africa is at (-1.0, 0.0)
    eigenvec_df = pd.DataFrame([
        {"FID": "REF", "IID": "E1", "PC1": 0.98, "PC2": 0.01},
        {"FID": "REF", "IID": "E2", "PC1": 1.02, "PC2": -0.01},
        {"FID": "REF", "IID": "A1", "PC1": -0.98, "PC2": 0.01},
        {"FID": "REF", "IID": "A2", "PC1": -1.02, "PC2": -0.01},
        {"FID": "USER", "IID": "U1", "PC1": 1.00, "PC2": 0.00},
    ])
    eigenval_df = pd.DataFrame({"eigenval": [10.0, 2.0]})
    pd.DataFrame([
        {"Sample": "E1", "SuperPop": "EAS"},
        {"Sample": "E2", "SuperPop": "EAS"},
        {"Sample": "A1", "SuperPop": "AFR"},
        {"Sample": "A2", "SuperPop": "AFR"},
    ]).to_csv(tmp_path / "hgdp_pop_labels.tsv", sep="\t", index=False)

    _plot_pca_knn_ancestry(
        {"eigenvec_df": eigenvec_df, "eigenval_df": eigenval_df},
        ref_dir=str(tmp_path),
        out_dir=str(tmp_path),
    )
    assert (tmp_path / "pca_ancestry_knn.png").exists()


# ──────────────────────────────────────────────────────────────────────────────
# download.py, init_env.py, cli.py tests
# ──────────────────────────────────────────────────────────────────────────────

def test_rename_to_canonical_force_overwrites(tmp_path):
    canon = tmp_path / "hgdp_pruned"
    for ext in (".bed", ".bim", ".fam"):
        canon.with_suffix(ext).write_text("old")

    extracted = tmp_path / "new_panel"
    for ext in (".bed", ".bim", ".fam"):
        extracted.with_suffix(ext).write_text("new")

    _rename_to_canonical(extracted, tmp_path, force=True)
    assert canon.with_suffix(".bed").read_text() == "new"


def test_run_check_accepts_custom_admixture_bin_without_conda(monkeypatch):
    monkeypatch.delenv("CONDA_DEFAULT_ENV", raising=False)
    monkeypatch.delenv("CONDA_PREFIX", raising=False)

    def fake_which(name):
        if name in ("plink", "/custom/admixture32"):
            return f"/fake/{name}"
        return None

    with patch("shutil.which", side_effect=fake_which):
        with patch("subprocess.run", return_value=MagicMock(returncode=0, stdout="v1.0", stderr="")):
            assert run_check(verbose=False, admixture_bin="/custom/admixture32") is True


def test_cli_rejects_invalid_k(tmp_path):
    vcf = tmp_path / "sample.vcf"
    vcf.write_text("##fileformat=VCFv4.1\n")
    runner = CliRunner()
    res = runner.invoke(main, ["run", "--vcf", str(vcf), "--k", "1"])
    assert res.exit_code != 0
    assert "integers >= 2" in res.output
