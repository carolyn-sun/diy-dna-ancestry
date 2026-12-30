"""
tests/test_qc.py — QC 模块测试（使用 fixture VCF 文件）
"""

import os
from pathlib import Path
from unittest.mock import patch, MagicMock, call
import pytest

from dna.qc import _count_variants, _count_samples


FIXTURE_DIR = Path(__file__).parent / "fixtures"


def test_count_variants(tmp_path):
    """从 .bim 文件统计 SNPs 数量。"""
    bim = tmp_path / "test.bim"
    bim.write_text("1\trs1\t0\t100\tA\tT\n1\trs2\t0\t200\tC\tG\n")
    assert _count_variants(str(tmp_path / "test")) == 2


def test_count_samples(tmp_path):
    """从 .fam 文件统计样本数量。"""
    fam = tmp_path / "test.fam"
    fam.write_text("FAM1 IND1 0 0 1 -9\nFAM2 IND2 0 0 2 -9\n")
    assert _count_samples(str(tmp_path / "test")) == 2


def test_count_variants_missing_file(tmp_path):
    """BIM 文件不存在时返回 0。"""
    assert _count_variants(str(tmp_path / "nonexistent")) == 0


def test_qc_calls_plink(tmp_path):
    """Verify run_qc runs all four PLINK steps for multi-sample VCFs."""
    vcf = tmp_path / "test.vcf"
    vcf.write_text("##fileformat=VCFv4.1\n")

    recorded_cmds = []

    def fake_plink(cmd, **kwargs):
        recorded_cmds.append(cmd)
        out_prefix = None
        for i, arg in enumerate(cmd):
            if arg == "--out":
                out_prefix = cmd[i + 1]
        if out_prefix:
            Path(out_prefix + ".bed").touch()
            Path(out_prefix + ".bim").write_text("1\trs1\t0\t100\tA\tG\n")
            Path(out_prefix + ".fam").write_text(
                "S1 S1 0 0 1 -9\nS2 S2 0 0 2 -9\n"
            )
            if "_ld" in out_prefix:
                Path(out_prefix + ".prune.in").write_text("rs1\n")
        return MagicMock(returncode=0, stdout="", stderr="")

    with patch("subprocess.run", side_effect=fake_plink):
        from dna.qc import run_qc
        result = run_qc(
            vcf_path=str(vcf),
            out_dir=str(tmp_path / "work"),
            geno=0.05, maf=0.01, hwe=1e-6, threads=1,
        )
    assert result.endswith("_pruned")
    assert len(recorded_cmds) == 4
    assert "--maf" in recorded_cmds[1]
    assert "--hwe" in recorded_cmds[1]


def test_qc_single_sample_skips_maf_hwe_and_ld(tmp_path):
    """Single-sample VCF must skip --maf, --hwe, and LD pruning to preserve homozygous calls."""
    vcf = tmp_path / "single.vcf"
    vcf.write_text("##fileformat=VCFv4.1\n")

    recorded_cmds = []

    def fake_plink(cmd, **kwargs):
        recorded_cmds.append(cmd)
        out_prefix = None
        for i, arg in enumerate(cmd):
            if arg == "--out":
                out_prefix = cmd[i + 1]
        if out_prefix:
            Path(out_prefix + ".bed").touch()
            Path(out_prefix + ".bim").write_text("1\trs1\t0\t100\tA\tG\n")
            Path(out_prefix + ".fam").write_text("S1 S1 0 0 1 -9\n")
        return MagicMock(returncode=0, stdout="", stderr="")

    with patch("subprocess.run", side_effect=fake_plink):
        from dna.qc import run_qc
        result = run_qc(
            vcf_path=str(vcf),
            out_dir=str(tmp_path / "work"),
            geno=0.05, maf=0.01, hwe=1e-6, threads=1,
        )
    assert result.endswith("_qc")
    assert len(recorded_cmds) == 2
    assert "--maf" not in recorded_cmds[1]
    assert "--hwe" not in recorded_cmds[1]
    assert "just-acgt" in recorded_cmds[1]
