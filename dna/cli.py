"""
cli.py — diy-dna-ancestry main command entry point

Subcommands:
  dna init      Environment check
  dna download  Download HGDP reference panel
  dna run       Full analysis pipeline
  dna plot      Re-plot from existing results
"""

import sys
import click
from rich.console import Console

console = Console()


# ──────────────────────────────────────────────────────────────────────────────
# Main group
# ──────────────────────────────────────────────────────────────────────────────

@click.group()
@click.version_option(package_name="diy-dna-ancestry")
def main():
    """🧬 diy-dna-ancestry: personal DNA ancestry analysis tool

    Powered by the HGDP reference panel, PLINK, ADMIXTURE, and PCA.

    \b
    Quick start:
      dna init            # check environment
      dna download        # download reference panel
      dna run --vcf your.vcf --k 3,5
    """
    pass


# ──────────────────────────────────────────────────────────────────────────────
# dna init
# ──────────────────────────────────────────────────────────────────────────────

@main.command()
def init():
    """Check runtime environment (Python, PLINK, ADMIXTURE)."""
    from dna.init_env import run_check
    ok = run_check()
    sys.exit(0 if ok else 1)


# ──────────────────────────────────────────────────────────────────────────────
# dna download
# ──────────────────────────────────────────────────────────────────────────────

@main.command()
@click.option(
    "--out-dir", default="data/hgdp", show_default=True,
    help="Directory to download the reference panel into"
)
@click.option(
    "--force", is_flag=True, default=False,
    help="Force re-download even if files already exist"
)
def download(out_dir: str, force: bool):
    """Download the HGDP reference panel (~50k LD-pruned SNPs)."""
    from dna.download import download_hgdp
    download_hgdp(out_dir=out_dir, force=force)


# ──────────────────────────────────────────────────────────────────────────────
# dna run
# ──────────────────────────────────────────────────────────────────────────────

@main.command()
@click.option(
    "--vcf", required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="Input VCF file path"
)
@click.option(
    "--k", "k_values", default="5,7,9", show_default=True,
    help=(
        "ADMIXTURE K values, comma-separated. "
        "K=7 matches the 7 HGDP geographic regions and gives the most accurate "
        "regional ancestry breakdown. K>12 risks overfitting with this reference panel."
    )
)
@click.option("--threads", default=4, show_default=True, help="Number of parallel threads")
@click.option("--out", "out_dir", default="results", show_default=True, help="Output directory")
@click.option("--ref-dir", default="data/hgdp", show_default=True, help="HGDP reference panel directory")
@click.option("--geno", default=0.05, show_default=True, help="Genotype missingness threshold")
@click.option("--maf",  default=0.01, show_default=True, help="Minimum allele frequency")
@click.option("--hwe",  default=1e-6, show_default=True, help="Hardy-Weinberg p-value cutoff")
@click.option("--skip-plot", is_flag=True, default=False, help="Skip the plotting step")
@click.option(
    "--nmf-fallback", "nmf_fallback", is_flag=True, default=False,
    help=(
        "Enable Python NMF as a fallback when the ADMIXTURE binary crashes "
        "(e.g. SIGSEGV on incompatible hardware). "
        "Results are approximate — prefer native ADMIXTURE when possible."
    ),
)
@click.option(
    "--admixture-bin", "admixture_bin", default="admixture", show_default=True,
    help="Path (or name) of the ADMIXTURE executable (override for non-default installs).",
)
def run(vcf: str, k_values: str, threads: int, out_dir: str, ref_dir: str,
        geno: float, maf: float, hwe: float, skip_plot: bool,
        nmf_fallback: bool, admixture_bin: str):
    """Full pipeline: QC → merge → ADMIXTURE → PCA → plots."""
    from dna.init_env import run_check
    from dna.qc import run_qc
    from dna.merge import merge_with_hgdp
    from dna.admixture import run_admixture
    from dna.pca import run_pca
    from dna.plot import make_all_plots
    import os

    try:
        ks = [int(k.strip()) for k in k_values.split(",") if k.strip()]
    except ValueError:
        console.print("[red]--k must be comma-separated integers, e.g. 5,7,9[/red]")
        sys.exit(1)

    if not ks or any(k < 2 for k in ks):
        console.print("[red]--k values must be integers >= 2, e.g. 5,7,9[/red]")
        sys.exit(1)
    if threads < 1:
        console.print("[red]--threads must be >= 1[/red]")
        sys.exit(1)
    if not (0.0 <= geno <= 1.0):
        console.print("[red]--geno must be between 0 and 1[/red]")
        sys.exit(1)
    if not (0.0 <= maf < 0.5):
        console.print("[red]--maf must be in [0, 0.5)[/red]")
        sys.exit(1)

    os.makedirs(out_dir, exist_ok=True)
    work_dir = os.path.join(out_dir, "work")
    os.makedirs(work_dir, exist_ok=True)

    console.rule("[bold cyan]diy-dna-ancestry pipeline[/bold cyan]")

    console.print("\n[bold]0 / 5  Environment check[/bold]")
    if not run_check(verbose=False, admixture_bin=admixture_bin):
        console.print("[red]Environment check failed — run 'dna init' to diagnose[/red]")
        sys.exit(1)

    console.print("\n[bold]1 / 5  VCF QC & LD pruning[/bold]")
    user_bed = run_qc(
        vcf_path=vcf, out_dir=work_dir,
        geno=geno, maf=maf, hwe=hwe, threads=threads,
    )

    console.print("\n[bold]2 / 5  Merge with HGDP reference panel[/bold]")
    merged_bed = merge_with_hgdp(
        user_bed=user_bed, ref_dir=ref_dir, out_dir=work_dir,
        maf=maf, geno=geno, threads=threads,
    )

    console.print(f"\n[bold]3 / 5  ADMIXTURE (K = {ks})[/bold]")
    if nmf_fallback:
        console.print(
            "\n  [bold red]⚠ WARNING: NMF FALLBACK MODE ENABLED[/bold red]\n"
            "  [red]NMF is a rough mathematical approximation of ADMIXTURE.\n"
            "  Ancestry proportions may be SIGNIFICANTLY INACCURATE —\n"
            "  do NOT use these results for any serious interpretation.\n"
            "  Fix the ADMIXTURE crash first (see: ulimit -s unlimited).[/red]"
        )
    if admixture_bin != "admixture":
        console.print(f"  [dim]ADMIXTURE binary: {admixture_bin}[/dim]")
    admix_results = run_admixture(
        bed=merged_bed, ks=ks,
        out_dir=os.path.join(out_dir, "admixture"),
        threads=threads,
        allow_nmf_fallback=nmf_fallback,
        admixture_bin=admixture_bin,
        ref_dir=ref_dir,
    )

    console.print("\n[bold]4 / 5  PCA[/bold]")
    pca_results = run_pca(
        bed=merged_bed,
        out_dir=os.path.join(out_dir, "pca"),
        threads=threads,
    )

    if not skip_plot:
        console.print("\n[bold]5 / 5  Generate plots[/bold]")
        make_all_plots(
            pca_results=pca_results, admix_results=admix_results,
            ref_dir=ref_dir, user_vcf=vcf, out_dir=out_dir,
        )
    else:
        console.print("\n[dim]5 / 5  Plotting skipped (--skip-plot)[/dim]")

    console.rule("[bold green]Done[/bold green]")
    console.print(f"Results saved to: [cyan]{os.path.abspath(out_dir)}[/cyan]")


# ──────────────────────────────────────────────────────────────────────────────
# dna plot
# ──────────────────────────────────────────────────────────────────────────────

@main.command()
@click.option(
    "--results", "results_dir", default="results", show_default=True,
    type=click.Path(exists=True, file_okay=False),
    help="Results directory produced by 'dna run'"
)
@click.option("--ref-dir", default="data/hgdp", show_default=True, help="HGDP reference panel directory")
def plot(results_dir: str, ref_dir: str):
    """Re-plot from existing results (no need to re-run the analysis)."""
    from dna.plot import make_all_plots
    import os, glob, re

    admix_dir = os.path.join(results_dir, "admixture")

    # ── Locate Q files ────────────────────────────────────────────────────────
    q_files = sorted(glob.glob(os.path.join(admix_dir, "*.Q")))
    if not q_files:
        console.print(f"[red]No .Q files found in {admix_dir}[/red]")
        sys.exit(1)

    # Count rows in the first .Q file so we pick the exact matching .fam
    with open(q_files[0]) as qfh:
        expected_rows = sum(1 for line in qfh if line.strip())

    # ── Locate matching FAM file in deterministic priority order ──────────────
    fam_candidates = [
        os.path.join(admix_dir, "merged.fam"),
        os.path.join(results_dir, "work", "admix_sub.fam"),
        os.path.join(results_dir, "work", "admix_input.fam"),
        os.path.join(results_dir, "work", "merged.fam"),
    ]
    merged_fam = None
    for cand in fam_candidates:
        if os.path.exists(cand):
            with open(cand) as ffh:
                n_rows = sum(1 for line in ffh if line.strip())
            if n_rows == expected_rows:
                merged_fam = cand
                break

    if merged_fam is None:
        console.print(
            "[yellow]Warning: no .fam file matching .Q row count "
            f"({expected_rows}) found — bar charts and pie chart will be skipped[/yellow]"
        )

    # ── Parse CV errors from exact K log files ────────────────────────────────
    def _parse_cv(k: int) -> float | None:
        exact_log = os.path.join(admix_dir, f"admixture_K{k}.log")
        logs = [exact_log] if os.path.exists(exact_log) else sorted(
            glob.glob(os.path.join(admix_dir, "*.log"))
        )
        pattern = re.compile(rf"CV error \(K={k}\):\s*([0-9.]+)")
        for log in logs:
            try:
                text = open(log).read()
                m = pattern.search(text)
                if m:
                    return float(m.group(1))
            except Exception:
                pass
        return None

    # ── Build admix_results in the format make_all_plots expects ─────────────
    admix_results: dict[int, dict] = {}
    for qf in q_files:
        stem = os.path.basename(qf)
        try:
            k = int(stem.split(".")[-2])
        except (ValueError, IndexError):
            continue
        admix_results[k] = {
            "q_file":   qf,
            "fam_file": merged_fam,
            "cv_error": _parse_cv(k),
        }

    # ── Locate PCA files ──────────────────────────────────────────────────────
    pca_eigenvec = os.path.join(results_dir, "pca", "pca.eigenvec")
    if not os.path.exists(pca_eigenvec):
        console.print(f"[red]PCA results not found: {pca_eigenvec}[/red]")
        sys.exit(1)

    make_all_plots(
        pca_results={
            "eigenvec": pca_eigenvec,
            "eigenval": pca_eigenvec.replace(".eigenvec", ".eigenval"),
        },
        admix_results=admix_results,
        ref_dir=ref_dir,
        user_vcf=None,
        out_dir=results_dir,
    )
    console.print(f"[green]Plots saved to: {os.path.abspath(results_dir)}[/green]")



if __name__ == "__main__":
    main()
