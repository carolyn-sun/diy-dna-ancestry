"""
merge.py — Merge user data with the HGDP reference panel

Pipeline:
  1. Find common SNPs between user BIM and HGDP BIM
  2. Extract common SNPs from both datasets
  3. plink --bmerge to combine
  4. Handle strand-flip SNPs if needed

The user sample FID is tagged as "USER" for easy identification in plots.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pandas as pd
from rich.console import Console

console = Console()


def _run_plink(
    args: list[str], step: str, check: bool = True
) -> subprocess.CompletedProcess:
    cmd = ["plink"] + args
    console.print(f"  [dim]$ {' '.join(cmd)}[/dim]")
    result = subprocess.run(cmd, capture_output=True, text=True)
    if check and result.returncode not in (0, 3):  # PLINK exit 3 = warning but success
        console.print(f"[red]PLINK failed at '{step}' (exit {result.returncode}):[/red]")
        console.print(result.stderr or result.stdout)
        raise RuntimeError(f"PLINK step failed: {step}")
    return result


def _load_bim(bim_path: str) -> pd.DataFrame:
    """Load a .bim file into a DataFrame."""
    return pd.read_csv(
        bim_path, sep="\t", header=None,
        names=["chrom", "snp", "cm", "pos", "a1", "a2"],
    )


def _is_palindromic_series(df: pd.DataFrame) -> pd.Series:
    """Return boolean mask of strand-ambiguous (A/T or C/G) SNPs."""
    a1 = df["a1"].astype(str).str.upper()
    a2 = df["a2"].astype(str).str.upper()
    return (
        ((a1 == "A") & (a2 == "T"))
        | ((a1 == "T") & (a2 == "A"))
        | ((a1 == "C") & (a2 == "G"))
        | ((a1 == "G") & (a2 == "C"))
    )


def _align_snp_ids(user_bim: str, ref_bim: str) -> set[str]:
    """Return common non-palindromic SNP IDs, with automatic fallback to chr:pos matching.

    Some VCFs use rsIDs while the reference panel uses 'chr:pos' IDs (or vice
    versa).  When direct name matching yields fewer than 100 hits we fall back
    to matching on (chromosome, base-pair position).  Matched user BIM entries
    are then rewritten to use the reference panel's SNP IDs so that downstream
    --extract calls work correctly.  Strand-ambiguous palindromic SNPs (A/T, C/G)
    are excluded to prevent silent allele inversion during bmerge.
    """
    user_df = _load_bim(user_bim)
    ref_df  = _load_bim(ref_bim)

    # Exclude palindromic (A/T, C/G) SNPs from the candidate reference set
    ref_non_pal = ref_df[~_is_palindromic_series(ref_df)]
    n_pal_ref = len(ref_df) - len(ref_non_pal)
    if n_pal_ref > 0:
        console.print(
            f"    [dim]Excluded {n_pal_ref:,} strand-ambiguous (A/T, C/G) SNPs from candidate merge set[/dim]"
        )

    # ── Try direct SNP-ID match first ────────────────────────────────────────
    common_ids = set(user_df["snp"]) & set(ref_non_pal["snp"])
    if len(common_ids) >= 100:
        return common_ids

    # ── Fallback: match by (chrom, pos) ──────────────────────────────────────
    console.print(
        f"    [yellow]Only {len(common_ids)} SNPs matched by ID; "
        "falling back to chromosome:position matching "
        "(SNP ID format mismatch between VCF and reference panel)[/yellow]"
    )

    # Build a unique (chrom, pos) → ref_snp_id lookup
    ref_work = ref_non_pal.copy()
    ref_work["_chrom_norm"] = ref_work["chrom"].astype(str).str.replace(r"^chr", "", regex=True)
    ref_work["_key"] = ref_work["_chrom_norm"] + ":" + ref_work["pos"].astype(str)
    ref_work = ref_work.drop_duplicates(subset=["_key"], keep=False)
    key_to_ref_snp: dict[str, str] = dict(zip(ref_work["_key"], ref_work["snp"]))

    user_df["_chrom_norm"] = user_df["chrom"].astype(str).str.replace(r"^chr", "", regex=True)
    user_df["_key"] = user_df["_chrom_norm"] + ":" + user_df["pos"].astype(str)
    # Avoid mapping duplicate user positions to the same SNP ID
    dup_user_keys = user_df["_key"].duplicated(keep=False)
    user_df["_new_snp"] = user_df["_key"].map(key_to_ref_snp)
    user_df.loc[dup_user_keys, "_new_snp"] = pd.NA

    matched = user_df[user_df["_new_snp"].notna()].copy()
    if matched.empty:
        return set()

    # Rewrite the user BIM so SNP IDs match the reference panel
    user_df.loc[matched.index, "snp"] = matched["_new_snp"]
    user_df[["chrom", "snp", "cm", "pos", "a1", "a2"]].to_csv(
        user_bim, sep="\t", header=False, index=False
    )
    console.print(
        f"    SNP IDs remapped via chr:pos — {len(matched):,} variants aligned"
    )
    return set(matched["_new_snp"])


def merge_with_hgdp(
    user_bed: str,
    ref_dir: str,
    out_dir: str,
    maf: float = 0.01,
    geno: float = 0.05,
    threads: int = 4,
) -> str:
    """
    Merge the user's dataset with the HGDP reference panel and perform
    post-merge QC & LD pruning.

    Args:
        user_bed: User BED prefix (returned by qc.py)
        ref_dir:  HGDP reference panel directory (contains hgdp_pruned.bed/.bim/.fam)
        out_dir:  Working directory
        maf:      Post-merge minimum allele frequency threshold
        geno:     Post-merge genotype missingness threshold
        threads:  Number of PLINK threads

    Returns:
        Path prefix of the merged (and LD-pruned) BED dataset
    """
    os.makedirs(out_dir, exist_ok=True)

    ref_prefix        = str(Path(ref_dir) / "hgdp_pruned")
    merged_raw_prefix = str(Path(out_dir) / "merged_raw")
    merged_prefix     = str(Path(out_dir) / "merged")

    # Verify reference panel files exist
    for ext in (".bed", ".bim", ".fam"):
        if not Path(ref_prefix + ext).exists():
            raise FileNotFoundError(
                f"HGDP reference panel file not found: {ref_prefix + ext}\n"
                "Run 'dna download' first."
            )

    # ── Step 2a: Find common SNPs ─────────────────────────────────────────────
    console.print("  [bold]2a[/bold] Computing common SNPs")
    common = _align_snp_ids(user_bed + ".bim", ref_prefix + ".bim")
    console.print(f"    User × HGDP common SNPs: {len(common):,}")

    if len(common) == 0:
        raise RuntimeError(
            "No common SNPs found between your VCF and the HGDP reference panel.\n"
            "Possible causes:\n"
            "  • Genome build mismatch — your VCF may be hg19 while HGDP panel is hg38 (or vice versa)\n"
            "  • The VCF was not produced by a standard genotyping array\n"
            "Check your VCF header for 'reference' or 'genome_build' metadata."
        )
    if len(common) < 1000:
        console.print(
            f"  [yellow]Warning: only {len(common):,} common SNPs "
            "(< 1000). Results may be unreliable. "
            "Check that both datasets use the same genome build (hg19 vs hg38).[/yellow]"
        )

    common_list_path = str(Path(out_dir) / "common_snps.txt")
    with open(common_list_path, "w") as f:
        f.write("\n".join(sorted(common)))

    # ── Step 2b: Extract common SNPs ─────────────────────────────────────────
    console.print("  [bold]2b[/bold] Extracting common SNPs from both datasets")

    user_common = str(Path(out_dir) / "user_common")
    _run_plink([
        "--bfile", user_bed,
        "--extract", common_list_path,
        "--make-bed", "--out", user_common,
        "--threads", str(threads),
    ], step="extract user common SNPs")

    ref_common = str(Path(out_dir) / "ref_common")
    _run_plink([
        "--bfile", ref_prefix,
        "--extract", common_list_path,
        "--make-bed", "--out", ref_common,
        "--threads", str(threads),
    ], step="extract HGDP common SNPs")

    # ── Step 2c: Tag user sample ──────────────────────────────────────────────
    console.print("  [bold]2c[/bold] Tagging user sample (FID → USER)")
    fam_path = user_common + ".fam"
    fam_df = pd.read_csv(
        fam_path, sep=r"\s+", header=None,
        names=["fid", "iid", "pat", "mat", "sex", "phen"],
    )
    n_user_samples = len(fam_df)
    fam_df["fid"] = "USER"
    fam_df.to_csv(fam_path, sep="\t", header=False, index=False)

    # ── Step 2d: bmerge (up to 3 passes) ─────────────────────────────────────
    # Pass 1: try merging as-is (PLINK exits with code 7 when generating .missnp)
    # Pass 2: if missnp found, flip those SNPs in the user data and retry
    # Pass 3: if missnp still remain after flipping, exclude them and merge again
    console.print("  [bold]2d[/bold] bmerge: user data + HGDP")
    missnp_path = merged_raw_prefix + "-merge.missnp"
    Path(missnp_path).unlink(missing_ok=True)

    res1 = _run_plink([
        "--bfile", ref_common,
        "--bmerge", user_common + ".bed", user_common + ".bim", user_common + ".fam",
        "--make-bed", "--out", merged_raw_prefix,
        "--allow-no-sex",
        "--threads", str(threads),
    ], step="bmerge pass 1", check=False)

    if res1.returncode not in (0, 3) and not Path(missnp_path).exists():
        console.print(f"[red]PLINK failed at 'bmerge pass 1' (exit {res1.returncode}):[/red]")
        console.print(res1.stderr or res1.stdout)
        raise RuntimeError("PLINK step failed: bmerge pass 1")

    if Path(missnp_path).exists():
        n_missnp = sum(1 for _ in open(missnp_path))
        console.print(
            f"  [yellow]Strand-flip SNPs detected ({n_missnp:,}) — flipping and retrying...[/yellow]"
        )

        user_flip = str(Path(out_dir) / "user_flipped")
        _run_plink([
            "--bfile", user_common,
            "--flip", missnp_path,
            "--make-bed", "--out", user_flip,
            "--allow-no-sex",
            "--threads", str(threads),
        ], step="strand flip")

        # Remove stale missnp file before pass 2
        Path(missnp_path).unlink(missing_ok=True)

        res2 = _run_plink([
            "--bfile", ref_common,
            "--bmerge", user_flip + ".bed", user_flip + ".bim", user_flip + ".fam",
            "--make-bed", "--out", merged_raw_prefix,
            "--allow-no-sex",
            "--threads", str(threads),
        ], step="bmerge pass 2", check=False)

        if res2.returncode not in (0, 3) and not Path(missnp_path).exists():
            console.print(f"[red]PLINK failed at 'bmerge pass 2' (exit {res2.returncode}):[/red]")
            console.print(res2.stderr or res2.stdout)
            raise RuntimeError("PLINK step failed: bmerge pass 2")

        # If missnp still exists after flipping, exclude those unresolved SNPs
        if Path(missnp_path).exists():
            n_remaining = sum(1 for _ in open(missnp_path))
            console.print(
                f"  [yellow]{n_remaining:,} SNPs still unresolved — excluding them[/yellow]"
            )

            user_clean = str(Path(out_dir) / "user_clean")
            _run_plink([
                "--bfile", user_flip,
                "--exclude", missnp_path,
                "--make-bed", "--out", user_clean,
                "--allow-no-sex",
                "--threads", str(threads),
            ], step="exclude unresolved SNPs")

            ref_clean = str(Path(out_dir) / "ref_clean")
            _run_plink([
                "--bfile", ref_common,
                "--exclude", missnp_path,
                "--make-bed", "--out", ref_clean,
                "--allow-no-sex",
                "--threads", str(threads),
            ], step="exclude unresolved SNPs from ref")

            Path(missnp_path).unlink(missing_ok=True)

            _run_plink([
                "--bfile", ref_clean,
                "--bmerge", user_clean + ".bed", user_clean + ".bim", user_clean + ".fam",
                "--make-bed", "--out", merged_raw_prefix,
                "--allow-no-sex",
                "--threads", str(threads),
            ], step="bmerge pass 3")

    from dna.qc import _count_samples, _count_variants
    n_sam_raw = _count_samples(merged_raw_prefix)
    n_snp_raw = _count_variants(merged_raw_prefix)

    if n_sam_raw == 0 or n_snp_raw == 0:
        raise RuntimeError(
            f"Merge produced an empty dataset ({n_sam_raw} samples, {n_snp_raw} SNPs).\n"
            "This usually means all SNPs were excluded during strand-flip resolution.\n"
            "Possible causes:\n"
            "  • Genome build mismatch (hg19 vs hg38) — positions don't truly overlap\n"
            "  • The reference panel HGDP BIM uses a different allele coding\n"
            "Check results/work/merged_raw.log for details."
        )

    # ── Step 2e: Post-merge population QC & LD pruning ────────────────────────
    # Applying --maf and --indep-pairwise on the merged dataset (user + ~3k ref)
    # ensures independent SNPs for PCA & ADMIXTURE without dropping user
    # homozygous genotypes.
    console.print(
        f"  [bold]2e[/bold] Post-merge QC & LD pruning (geno={geno}, maf={maf}, r²<0.2)"
    )
    ld_prefix = str(Path(out_dir) / "merged_ld")
    ld_res = _run_plink([
        "--bfile", merged_raw_prefix,
        "--geno", str(geno),
        "--maf", str(maf),
        "--indep-pairwise", "50", "10", "0.2",
        "--out", ld_prefix,
        "--allow-no-sex",
        "--threads", str(threads),
    ], step="post-merge LD pruning", check=False)

    prune_in = ld_prefix + ".prune.in"
    if ld_res.returncode in (0, 3) and Path(prune_in).exists() and Path(prune_in).stat().st_size > 0:
        _run_plink([
            "--bfile", merged_raw_prefix,
            "--extract", prune_in,
            "--make-bed", "--out", merged_prefix,
            "--allow-no-sex",
            "--threads", str(threads),
        ], step="extract post-merge LD-pruned SNPs")
    else:
        console.print(
            "  [yellow]Post-merge LD pruning produced no output — using unpruned merged dataset[/yellow]"
        )
        _run_plink([
            "--bfile", merged_raw_prefix,
            "--make-bed", "--out", merged_prefix,
            "--allow-no-sex",
            "--threads", str(threads),
        ], step="copy merged dataset")

    n_sam = _count_samples(merged_prefix)
    n_snp = _count_variants(merged_prefix)

    console.print(
        f"  [green]✓[/green] Merged: {n_sam} samples "
        f"({n_sam - n_user_samples} HGDP reference + {n_user_samples} user), "
        f"{n_snp:,} LD-pruned SNPs"
    )
    return merged_prefix
