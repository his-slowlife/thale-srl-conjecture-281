#!/usr/bin/env python3
"""Recompute Conjecture 281 genotype counts from gnomAD v4.1.1 sites VCFs.

This is computational reproducibility using the same underlying public dataset,
not independent biological replication. Only compact derived counts are saved.
"""
import argparse
import json
import math
from pathlib import Path

import pysam

BASE = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.1/vcf"
URLS = {
    kind: f"{BASE}/{kind}/gnomad.{kind}.v4.1.1.sites.chr16.vcf.bgz"
    for kind in ("genomes", "exomes")
}


def scalar(value):
    return value[0] if isinstance(value, tuple) else value


def genotype_counts(n, ac_deletion, hom_deletion):
    """Recover diploid genotype counts from AN, AC, and deletion homozygotes."""
    assert n > 0 and ac_deletion >= 2 * hom_deletion
    het = ac_deletion - 2 * hom_deletion
    hom_reference = n - hom_deletion - het
    assert min(hom_reference, het, hom_deletion) >= 0
    p = ac_deletion / (2 * n)
    expected = [n * (1 - p) ** 2, n * 2 * p * (1 - p), n * p**2]
    observed = [hom_reference, het, hom_deletion]
    chi2 = sum((o - e) ** 2 / e for o, e in zip(observed, expected))
    return {
        "N": n,
        "AC_deletion": ac_deletion,
        "AN": 2 * n,
        "hom_deletion": hom_deletion,
        "het": het,
        "hom_reference": hom_reference,
        "hom_reference_percent": 100 * hom_reference / n,
        "deletion_AF": p,
        "reference_AF": 1 - p,
        "hwe_expected_hom_reference_het_hom_deletion": expected,
        "hwe_chi2_1df": chi2,
        "hwe_p_approx": math.erfc(math.sqrt(chi2 / 2)),
    }


def compact_record(record):
    return {
        "id": record.id,
        "pos": record.pos,
        "ref": record.ref,
        "alts": list(record.alts),
        **{
            key: scalar(record.info.get(key))
            for key in ("AC", "AN", "AF", "nhomalt")
        },
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = {
        "evidence_label": "computational_reproducibility",
        "source": "gnomAD v4.1.1 public sites VCF",
        "urls": URLS,
        "variant": "chr16:4206754 TC>T (GRCh38)",
        "genomes": {},
        "exomes": {},
        "other_records": {"genomes": [], "exomes": []},
    }
    for kind, url in URLS.items():
        variants = pysam.VariantFile(url)
        target = next(
            record
            for record in variants.fetch("chr16", 4206753, 4206755)
            if record.id == "rs58255304"
            and record.ref == "TC"
            and list(record.alts) == ["T"]
        )
        info = target.info
        groups = ("all", "afr", "nfe", "sas", "eas") if kind == "genomes" else ("all",)
        for group in groups:
            suffix = "" if group == "all" else "_" + group
            result[kind][group] = genotype_counts(
                scalar(info["AN" + suffix]) // 2,
                scalar(info["AC" + suffix]),
                scalar(info["nhomalt" + suffix]),
            )
        for record in variants.fetch("chr16", 4206726, 4208104):
            if record.id in {"rs9924822", "rs201805957"}:
                result["other_records"][kind].append(compact_record(record))

    assert result["genomes"]["all"]["hom_reference"] == 17298
    assert result["exomes"]["all"]["hom_reference"] == 46065
    assert result["genomes"]["all"]["hom_reference_percent"] == 22.765319014529375
    nonsense = [
        record
        for records in result["other_records"].values()
        for record in records
        if record["id"] == "rs201805957"
    ]
    result["rs201805957_homozygotes_genomes_plus_exomes"] = sum(
        record["nhomalt"] for record in nonsense
    )
    assert result["rs201805957_homozygotes_genomes_plus_exomes"] == 63

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
