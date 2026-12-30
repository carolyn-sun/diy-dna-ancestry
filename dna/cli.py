"""
cli.py — diy-dna-ancestry main command entry point

Subcommands:
  dna init      Environment check
  dna download  Download HGDP reference panel
  dna run       Full analysis pipeline
  dna plot      Re-plot from existing results
  dna sensitivity  Check PCA stability
"""

import os
import re
import sys
from pathlib import Path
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
      dna run --vcf your.vcf
    """
    pass


# ──────────────────────────────────────────────────────────────────────────────
# dna init
# ──────────────────────────────────────────────────────────────────────────────

@main.command()
@click.option("--with-admixture", is_flag=True, help="Also require ADMIXTURE.")
def init(with_admixture: bool):
    """Check the tools needed for PCA."""
    from dna.init_env import run_check
    ok = run_check(require_admixture=with_admixture)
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
    """Download the HGDP + 1KG reference panel."""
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
    "--k", "k_values", help="Also run ADMIXTURE at these K values, e.g. 5,7,9."
)
@click.option("--regional-scores", is_flag=True, help="Include experimental regional score charts.")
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
def run(vcf: str, k_values: str | None, threads: int, out_dir: str, ref_dir: str,
        geno: float, maf: float, hwe: float, skip_plot: bool,
        nmf_fallback: bool, admixture_bin: str, regional_scores: bool):
    """Run QC, merge and PCA. Add --k for ADMIXTURE."""
    from dna.init_env import run_check
    from dna.qc import run_qc
    from dna.merge import merge_with_hgdp
    from dna.admixture import run_admixture
    from dna.pca import run_pca
    from dna.plot import make_all_plots

    try:
        ks = [] if k_values is None else [int(k) for k in k_values.split(",")]
    except ValueError:
        console.print("[red]--k must be comma-separated integers, e.g. 5,7,9[/red]")
        sys.exit(1)

    if any(k < 2 for k in ks):
        console.print("[red]--k values must be integers >= 2, e.g. 5,7,9[/red]")
        sys.exit(1)
    if not ks and (nmf_fallback or admixture_bin != "admixture"):
        raise click.UsageError("ADMIXTURE options require --k.")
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
    if not run_check(verbose=False, admixture_bin=admixture_bin, require_admixture=bool(ks)):
        console.print("[red]Environment check failed. Check dna init or dna init --with-admixture.[/red]")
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

    console.print("\n[bold]3 / 5  PCA[/bold]")
    pca_results = run_pca(
        bed=merged_bed,
        out_dir=os.path.join(out_dir, "pca"),
        threads=threads,
    )

    admix_results = {}
    if ks:
        console.print(f"\n[bold]4 / 5  ADMIXTURE (K = {ks})[/bold]")
        admix_results = run_admixture(
            bed=merged_bed, ks=ks, out_dir=os.path.join(out_dir, "admixture"),
            threads=threads, allow_nmf_fallback=nmf_fallback,
            admixture_bin=admixture_bin, ref_dir=ref_dir,
        )
    else:
        console.print("  4 / 5  ADMIXTURE skipped (optional --k)")

    if not skip_plot:
        console.print("\n[bold]5 / 5  Generate plots[/bold]")
        make_all_plots(
            pca_results=pca_results, admix_results=admix_results,
            ref_dir=ref_dir, user_vcf=vcf, out_dir=out_dir,
            regional_scores=regional_scores,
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
@click.option("--with-admixture", is_flag=True, help="Include existing ADMIXTURE diagnostics.")
@click.option("--regional-scores", is_flag=True, help="Include experimental regional score charts.")
def plot(results_dir: str, ref_dir: str, with_admixture: bool, regional_scores: bool):
    """Re-plot from existing results (no need to re-run the analysis)."""
    from dna.plot import make_all_plots
    from dna.admixture import _parse_cv_error

    admix_dir = Path(results_dir) / "admixture"

    admix_results = {}
    if with_admixture:
        for qf in sorted(admix_dir.glob("*.Q")):
            match = re.search(r"\.(\d+)\.Q$", qf.name)
            if not match:
                continue
            k = int(match.group(1))
            log = admix_dir / f"admixture_K{k}.log"
            admix_results[k] = {
                "q_file": str(qf),
                "cv_error": _parse_cv_error(log),
            }
        if not admix_results:
            raise click.ClickException("No ADMIXTURE .Q files found. Run dna run with --k first.")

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
        regional_scores=regional_scores,
    )
    console.print(f"[green]Plots saved to: {os.path.abspath(results_dir)}[/green]")


@main.command()
@click.option(
    "--results",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default="results",
    show_default=True,
    help="Output directory from dna run.",
)
@click.option(
    "--labels",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default="data/hgdp/hgdp_pop_labels.tsv",
    show_default=True,
)
@click.option("--sizes", help="Comma-separated SNP subset sizes, e.g. 2000,5000,8000.")
@click.option("--repeats", default=50, show_default=True, type=click.IntRange(min=1))
@click.option("--seed", default=20261231, show_default=True, type=click.IntRange(min=0))
def sensitivity(results, labels, sizes, repeats, seed):
    """Compare regional PCA, PC counts, SNP subsets and balanced references offline."""
    from dna.sensitivity import run as analyze

    if sizes is not None:
        try:
            sizes = sorted({int(s) for s in sizes.split(",")})
        except ValueError:
            raise click.BadParameter(
                "Use comma-separated integers.", param_hint="--sizes"
            )
    try:
        report = analyze(results, labels, sizes, repeats, seed, progress=click.echo)
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"Report: {report}")


if __name__ == "__main__":
    main()
