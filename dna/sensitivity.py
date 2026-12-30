"""Offline PCA sensitivity analysis for one sample in a merged PLINK panel."""

import csv
import json
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import ArpackNoConvergence, eigsh

from .sensitivity_report import write_report

SIZES = (2000, 5000, 8000, 10000, 14000)
PCS = (2, 4, 10)
FIVE = {"CHB", "CHS", "CDX", "KHV", "JPT"}


def read_panel(work: Path):
    """Read SNP-major BED and move the single USER to the final row."""
    rows = [line.split() for line in (work / "merged.fam").read_text().splitlines()]
    if any(len(row) != 6 for row in rows):
        raise ValueError("Expected six fields per merged.fam row")
    users = [i for i, row in enumerate(rows) if row[0] == "USER"]
    if len(users) != 1:
        raise ValueError("Expected exactly one USER in merged.fam")
    refs = [i for i in range(len(rows)) if i != users[0]]
    ids = [rows[i][1] for i in refs]
    if not refs:
        raise ValueError("No reference samples in merged.fam")
    if len(set(ids)) != len(ids):
        raise ValueError("Reference IIDs must be unique for label matching")
    with (work / "merged.bim").open() as f:
        markers = sum(bool(line.strip()) for line in f)
    width = (len(rows) + 3) // 4
    with (work / "merged.bed").open("rb") as f:
        if f.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Expected a SNP-major PLINK BED file")
        packed = np.fromfile(f, dtype=np.uint8)
    if not markers or packed.size != markers * width:
        raise ValueError("Inconsistent merged.bed, .bim and .fam sizes")
    # Each byte holds four samples, least significant pair first.
    codes = (packed[:, None] >> np.array([0, 2, 4, 6], np.uint8)) & 3
    genotypes = np.array([0, -1, 1, 2], np.int8)[codes.reshape(markers, -1)]
    return genotypes.T[refs + users], ids


def read_labels(path, ids):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        columns = set(reader.fieldnames or [])
        if {"Sample", "SuperPop"} <= columns:
            key, region, group = "Sample", "SuperPop", "Population"
        elif {
            "s",
            "hgdp_tgp_meta.Genetic.region",
            "hgdp_tgp_meta.Population",
        } <= columns:
            key, region, group = (
                "s",
                "hgdp_tgp_meta.Genetic.region",
                "hgdp_tgp_meta.Population",
            )
        else:
            raise ValueError("Expected Sample/SuperPop or gnomAD HGDP + 1KG metadata")
        lookup = {}
        for row in reader:
            if row[key] in lookup:
                raise ValueError("Duplicate sample identifier in label file")
            lookup[row[key]] = tuple(
                value if value not in ("", "NA", ".") else "Unknown"
                for value in ((row.get(c) or "").strip() for c in (region, group))
            )
    return np.array([lookup.get(i, ("Unknown", "Unknown")) for i in ids]).T


@dataclass
class Panel:
    name: str
    idx: np.ndarray
    groups: np.ndarray


def panels(region, group):
    east = region == "EAS"
    return [
        Panel("global", np.arange(len(region)), region),
        Panel("asia", np.flatnonzero(np.isin(region, ["EAS", "CSA", "MID"])), region),
        Panel("east", np.flatnonzero(east), group),
        Panel("five", np.flatnonzero(east & np.isin(group, sorted(FIVE))), group),
    ]


def prepare(genotypes, idx, regional):
    """Re-estimate frequencies for this panel. Missing values contribute no product."""
    g = genotypes[np.append(idx, -1)].astype(np.float32)
    missing = g < 0
    g[missing] = 0
    valid = 1 - missing.mean(axis=0)
    p = g.mean(0, dtype=float) / (2 * np.where(valid > 0, valid, 1))
    keep = (p > 0) & (p < 1)
    if regional:
        keep &= (p >= 0.01 - 1e-10) & (p <= 0.99 + 1e-10) & (valid >= 0.95 - 1e-10)
    g -= 2 * p
    g[:, keep] /= np.sqrt(2 * p[keep] * (1 - p[keep]))
    g[missing] = 0
    return g, missing, keep


def fit(data, columns=None):
    g, missing, keep = data
    cols = np.flatnonzero(keep) if columns is None else columns[keep[columns]]
    if len(cols) < max(PCS) or len(g) <= max(PCS):
        raise ValueError("Too few samples or usable SNPs for ten PCs")
    x = np.ascontiguousarray(g[:, cols])
    matrix = x @ x.T
    # Normalize each sample pair by the number of jointly observed SNPs.
    absent = missing[:, cols]
    counts = absent.sum(1, dtype=np.float32)
    z = np.ascontiguousarray(absent[:, absent.any(0)], dtype=np.float32)
    shared = len(cols) - counts[:, None] - counts[None, :] + z @ z.T
    if shared.min() <= 0:
        raise ValueError("Sample pair with no jointly observed SNPs")
    matrix /= shared
    try:
        values, vectors = eigsh(
            matrix.astype(float),
            k=max(PCS),
            which="LA",
            v0=np.random.default_rng(29).normal(size=len(g)),
            ncv=min(len(g), 36),
            tol=1e-8,
        )
    except ArpackNoConvergence as error:
        raise ValueError(
            "PCA failed to converge. Check panel quality and subset size."
        ) from error
    if values[0] <= 0:
        raise ValueError("Insufficient positive PCA components")
    return vectors[:, ::-1], values[::-1], len(cols)


def nearest(idx, vectors, values, pcs=10):
    diff = vectors[:-1, :pcs] - vectors[-1, :pcs]
    return idx[np.argsort((diff**2) @ values[:pcs], kind="stable")[:30]]


def draws(panel, rng):
    # Use exactly the same pool and total sample count for the random control.
    idx = panel.idx[panel.groups[panel.idx] != "Unknown"]
    groups = panel.groups[idx]
    quota = min(Counter(groups).values())
    balanced = np.sort(
        np.concatenate(
            [
                rng.choice(idx[groups == label], quota, replace=False)
                for label in np.unique(groups)
            ]
        )
    )
    control = np.sort(rng.choice(idx, len(balanced), replace=False))
    return balanced, control


def run(results, labels, sizes, repeats, seed, progress=print):
    """Refit each eligible panel, then summarize SNP and reference perturbations."""
    genotypes, ids = read_panel(results / "work")
    m = genotypes.shape[1]
    if sizes is None:
        sizes = [n for n in SIZES if n <= m]
        if not sizes:
            sizes = sorted({max(10, m // 4), max(10, m // 2), m})
    if not sizes or min(sizes) < 10 or max(sizes) > m:
        raise ValueError(f"Choose SNP counts between 10 and {m}")
    out = results / "sensitivity"
    out.mkdir(exist_ok=True)
    runs, baselines, prepared, skipped = [], {}, {}, []
    region, group = read_labels(labels, ids)
    active = []
    for panel in panels(region, group):
        name, idx = panel.name, panel.idx
        known = set(panel.groups[idx]) - {"Unknown"}
        if len(idx) < 30 or len(known) < 2 or (name == "five" and known != FIVE):
            skipped.append(f"{name}: insufficient labels or fewer than 30 references")
            continue
        progress(f"Baseline: {name} ({len(idx)} references)")
        data = prepare(genotypes, idx, name != "global")
        x, v, used = fit(data)
        neighbors = {pc: nearest(idx, x, v, pc) for pc in PCS}
        baselines[name] = (
            x,
            panel.groups[idx],
            used,
            {pc: Counter(panel.groups[j].tolist()) for pc, j in neighbors.items()},
        )
        prepared[name] = data, set(neighbors[10])
        active.append(panel)
    if "global" not in baselines:
        raise ValueError(
            "Need at least 30 references and two matching regions. Check --labels."
        )

    def record(stage, rep, panel, idx, target, fitted):
        x, v, used = fitted
        selected = nearest(idx, x, v)
        counts = Counter(panel.groups[selected].tolist())
        original = prepared[panel.name][1]
        runs.append(
            dict(
                stage=stage,
                scope=panel.name,
                rep=rep,
                nref=len(idx),
                target=target,
                used=used,
                overlap=len(original.intersection(selected)),
                available=len(original.intersection(idx)),
                counts=counts,
                top=sorted(k for k, n in counts.items() if n == max(counts.values())),
            )
        )

    for rep in range(1, repeats + 1):
        progress(f"SNP subsets: {rep}/{repeats}")
        order = np.random.default_rng(seed + rep).permutation(m)
        for size in sizes:
            for panel in active:
                record(
                    "snp",
                    rep,
                    panel,
                    panel.idx,
                    size,
                    fit(prepared[panel.name][0], order[:size]),
                )
    eligible = []
    for panel in active:
        balanced, _ = draws(panel, np.random.default_rng(seed))
        if len(balanced) < 30:
            skipped.append(
                f"{panel.name}: equal quotas would leave only {len(balanced)} references"
            )
        else:
            eligible.append(panel)
    for rep in range(1, repeats + 1):
        if not eligible:
            break
        progress(f"Reference subsets: {rep}/{repeats}")
        rng = np.random.default_rng(seed + 10000 + rep)
        for panel in eligible:
            for stage, idx in zip(("balanced", "control"), draws(panel, rng)):
                record(
                    stage,
                    rep,
                    panel,
                    idx,
                    m,
                    fit(prepare(genotypes, idx, panel.name != "global")),
                )
    for reason in skipped:
        progress(f"Skipped {reason}")
    config = dict(seed=seed, repeats=repeats, sizes=sizes, markers=m, skipped=skipped)
    with (out / "runs.jsonl").open("w") as f:
        for row in runs:
            print(json.dumps(row), file=f)
    (out / "settings.json").write_text(json.dumps(config, indent=2))

    write_report(out, baselines, runs, config)
    return out / "index.html"
