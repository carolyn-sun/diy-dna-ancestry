"""Prepare targets for the Zenodo HGDP + 1KG panel and filter single-sample calls."""

import gzip
import json
import mmap
import statistics
import sys
from collections import Counter
from itertools import groupby
from pathlib import Path


def targets():
    with open("/ref/primary.fa.fai") as index:
        fai = {s[0]: list(map(int, s[1:])) for s in map(str.split, index)}
    autosomes = {f"chr{i}" for i in range(1, 23)}
    with (
        open("/ref/primary.fa", "rb") as fasta,
        open("/panel/hgdp_pruned.bim") as panel,
        mmap.mmap(fasta.fileno(), 0, access=mmap.ACCESS_READ) as seq,
    ):
        for (chrom, pos), group in groupby(
            map(str.split, panel), lambda r: (r[0], int(r[3]))
        ):
            rows = list(group)
            if len(rows) != 1 or chrom not in autosomes:
                continue
            _, marker, _, _, alt, ref = rows[0]
            if (
                len(alt) != 1
                or len(ref) != 1
                or {alt, ref} in [{"A", "T"}, {"G", "C"}]
                or not set(alt + ref) <= set("ACGT")
            ):
                continue
            if marker != f"{chrom}:{pos}:{ref}:{alt}":
                continue
            size, start, bases, width = fai[chrom]
            idx = start + ((pos - 1) // bases) * width + (pos - 1) % bases
            if 1 <= pos <= size and chr(seq[idx]).upper() == ref:
                print(chrom, pos, ref + "," + alt, sep="\t")


def records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 10:
                raise ValueError("Expected exactly one VCF sample")
            chrom, pos, _, ref, alt, _, flt, _, fmt, sample = fields
            if len(alt) != 1 or len(ref) != 1 or alt not in "ACGT":
                continue
            values = dict(zip(fmt.split(":"), sample.split(":")))
            gt = values.get("GT", ".").replace("|", "/")
            if gt == "1/0":
                gt = "0/1"
            if gt in ("0/0", "0/1", "1/1"):
                yield (chrom, pos, ref, alt), gt, flt, values


def passing_depth(gt, fields):
    try:
        dp = int(fields["DP"])
        ad = list(map(int, fields["AD"].split(",")))
        pl = list(map(int, fields["PL"].split(",")))
    except (KeyError, ValueError):
        return None
    if not 10 <= dp <= 500 or len(ad) != 2 or len(pl) != 3 or sum(ad) < 0.9 * dp:
        return None
    if pl[gt.count("1")] != min(pl) or sorted(pl)[1] - min(pl) < 20:
        return None
    af = ad[1] / sum(ad)
    if {"0/0": af <= 0.1, "0/1": 0.25 <= af <= 0.75, "1/1": af >= 0.9}[gt]:
        return dp
    return None


def filter_calls(old_vcf=None):
    old = {key: (gt, flt) for key, gt, flt, _ in records(old_vcf)} if old_vcf else {}
    compare, genotypes = Counter(), Counter()
    depths = []
    with open("panel.vcf.tmp", "w") as out:
        print("##fileformat=VCFv4.2", file=out)
        with gzip.open("allcalls.vcf.gz", "rt") as raw:
            for line in raw:
                if not line.startswith("#"):
                    break
                if line.startswith("##contig="):
                    out.write(line)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=out)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE", file=out)
        for key, gt, _, fields in records("allcalls.vcf.gz"):
            dp = passing_depth(gt, fields)
            if dp is None:
                continue
            if key in old:
                previous, flt = old[key]
                compare[flt + "_shared"] += 1
                if previous != gt:
                    continue
                compare[flt + "_match"] += 1
            depths.append(dp)
            genotypes[gt] += 1
            chrom, pos, ref, alt = key
            print(
                chrom,
                pos,
                ":".join(key),
                ref,
                alt,
                ".",
                "PASS",
                ".",
                "GT",
                gt,
                sep="\t",
                file=out,
            )
    if not depths:
        raise ValueError(
            "No calls passed. Check the reference build, contigs and read coverage."
        )

    Path("panel.vcf.tmp").replace("panel.vcf")
    print(
        json.dumps(
            dict(
                retained=len(depths),
                gt=genotypes,
                median_depth=statistics.median(depths),
                concordance=compare,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    if sys.argv[1] == "targets":
        targets()
    elif sys.argv[1] == "filter":
        filter_calls(*sys.argv[2:])
