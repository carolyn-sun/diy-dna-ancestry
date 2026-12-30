"""Render an offline report. Never include individual reference IDs."""

import base64
import csv
from collections import Counter
from html import escape
from io import BytesIO

import numpy as np
from matplotlib import colormaps
from matplotlib.colors import to_hex
from matplotlib.figure import Figure

TITLES = {
    "global": "Global",
    "asia": "Asia including the Middle East",
    "east": "East Asia",
    "five": "Five 1000 Genomes groups",
}


def _table(headers, rows, colors=None):
    head = "".join(f"<th>{escape(str(h))}</th>" for h in headers)
    body = "".join(
        "<tr>"
        + "".join(
            (
                f'<td style="border-left:6px solid {colors[v]}">{escape(str(v))}</td>'
                if colors and i == 0
                else f"<td>{escape(str(v))}</td>"
            )
            for i, v in enumerate(row)
        )
        + "</tr>"
        for row in rows
    )
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def _plot(x, groups, snp_runs, colors):
    fig = Figure(figsize=(11, 3.7), layout="constrained")
    first, second, stability = fig.subplots(1, 3)
    # Reuse the group colors across both PCA views for this panel.
    for ax, pc in [(first, 0), (second, 2)]:
        for label, color in colors.items():
            points = x[:-1][groups == label]
            ax.scatter(
                points[:, pc], points[:, pc + 1], color=color, alpha=0.55, s=8, lw=0
            )
        ax.scatter(
            x[-1, pc], x[-1, pc + 1], marker="*", c="#f43f08", s=220, edgecolors="white"
        )
        ax.set(xlabel=f"PC{pc+1}", ylabel=f"PC{pc+2}")
    levels = sorted({row["target"] for row in snp_runs})
    by_level = [
        [row["overlap"] for row in snp_runs if row["target"] == n] for n in levels
    ]
    lo, mid, hi = np.array([np.percentile(a, [10, 50, 90]) for a in by_level]).T
    pos = np.arange(len(levels))
    stability.fill_between(pos, lo, hi, color="#cbe9e4")
    stability.vlines(pos, lo, hi, color="#70bbaa")
    stability.plot(pos, mid, "o-", color="#007b70")
    stability.set(
        ylim=(-1, 31),
        xticks=pos,
        xticklabels=levels,
        xlabel="SNPs drawn",
        ylabel="Neighbors retained out of 30",
    )
    stability.tick_params(axis="x", labelrotation=30)
    for ax in (first, second, stability):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
    buffer = BytesIO()
    fig.savefig(buffer, format="png", dpi=135)
    data = base64.b64encode(buffer.getvalue()).decode("ascii")
    return f'<img alt="PCA scatter plots and neighbor retention" src="data:image/png;base64,{data}">'


def _summary(rows):
    leaders = Counter(" + ".join(row["top"]) for row in rows)
    wins = ", ".join(f"{k} ({n})" for k, n in leaders.most_common())
    median = np.median([row["used"] for row in rows])
    lo, med, hi = np.percentile([row["overlap"] for row in rows], [10, 50, 90])
    return [rows[0]["nref"], f"{median:g}", f"{med:g} ({lo:g}–{hi:g})", wins]


def write_report(out, baselines, runs, config):
    sections = []
    with (out / "neighbors.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        pc_counts = tuple(baselines["global"][3])
        headers = [
            "Group",
            "Panel size",
            *[f"{n} PCs" for n in pc_counts],
            "Balanced mean",
            "Control mean",
        ]
        writer.writerow(["Scope", *headers])
        for name, (x, groups, used, counts) in baselines.items():
            scope = [r for r in runs if r["scope"] == name]
            subsets = [r for r in scope if r["stage"] == "snp"]
            comparison = [
                [r for r in scope if r["stage"] == stage]
                for stage in ("balanced", "control")
            ]
            palette = [*colormaps["tab20"].colors, *colormaps["Set3"].colors]
            colors = {
                label: to_hex(palette[i % len(palette)])
                for i, label in enumerate(sorted(set(groups)))
            }
            group_rows = []
            for key, n in Counter(groups.tolist()).most_common():
                row = [key, n, *[counts[p][key] for p in pc_counts]]
                for trial in comparison:
                    row.append(
                        f"{np.mean([r['counts'].get(key,0) for r in trial]):.2f}"
                        if trial and key != "Unknown"
                        else "—"
                    )
                group_rows.append(row)
                # Keep user-supplied TSV labels literal in spreadsheet programs.
                csv_label = "'" + key if key.startswith(("=", "+", "-", "@")) else key
                writer.writerow([name, csv_label, *row[1:]])
            trials = [
                [size, *_summary([r for r in subsets if r["target"] == size])]
                for size in config["sizes"]
            ]
            trials.extend(
                [label, *_summary(rows)]
                for label, rows in zip(["Balanced", "Control"], comparison)
                if rows
            )
            sections.extend(
                [
                    f"<h2>{TITLES[name]}</h2><p>{len(groups):,} references · {used:,} baseline SNPs</p>",
                    _plot(x, groups, subsets, colors),
                    "<h3>Labels among the 30 nearest references</h3>",
                    _table(headers, group_rows, colors),
                    "<h3>Repeated fits</h3>",
                    _table(
                        [
                            "Draw",
                            "References",
                            "Median SNPs used",
                            "Same neighbors",
                            "Leading labels (runs)",
                        ],
                        trials,
                    ),
                ]
            )
    notice = "".join(f"<li>{escape(reason)}</li>" for reason in config["skipped"])
    html = """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PCA sensitivity</title><style>
body{margin:auto;padding:4%;max-width:1100px;color:#18354c;font:16px/1.6 system-ui}
p{max-width:84ch}h1,h2{border-top:3px solid #08796c;padding-top:16px}
h2{margin-top:52px}.scroll{overflow:auto}img,table{width:100%}
table{border-collapse:collapse;font-size:14px}th,td{text-align:left;padding:8px;border-bottom:1px solid #d9e6e7}
th{background:#eaf6f4}td:first-child{font-weight:600}</style>
<h1>PCA sensitivity</h1>"""
    html += f"<p>{config['markers']:,} input SNPs · {config['repeats']} repeats per setting · seed {config['seed']}</p>"
    html += """<p>The star marks your sample. Each panel has its own axes. The two scatter plots show four PCs.
The table compares neighbor counts using 2, 4 and 10 PCs weighted by eigenvalue.
Counts depend on panel composition and cannot establish ancestry percentages.</p>
<p>Each refit uses 10 PCs. The line shows how many of the same 30 individuals remain
from the full-marker baseline, as a median with the 10th–90th percentile range.
A leading label has the most neighbors. A plus sign marks ties.</p>
<p>Balanced draws take equal counts from each known group. Controls draw the same total
at random. Both exclude unlabelled references. When a baseline neighbor is excluded
it cannot be retained. Read group means alongside the overlap counts.</p>"""
    if notice:
        html += f"<h3>Skipped comparisons</h3><ul>{notice}</ul>"
    (out / "index.html").write_text(
        html + "".join(sections) + "</html>", encoding="utf-8"
    )
