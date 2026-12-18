#!/usr/bin/env python3
"""Verify selected SRL/QRS records in the pinned Open Targets 26.09 API."""
import argparse
import json
from pathlib import Path

import requests

ENDPOINT = "https://api.platform.opentargets.org/api/v4/graphql"
QRS_LOCUS = "f686a54c436cd4bbfdf8ebb27908f440"
LV_EXON_LOCUS = "16c52d8911df92f9d93dd85747ee8810"
VARIANTS = ("16_4206754_TC_T", "16_4207285_T_C")

VARIANT_QUERY = """
query($id: String!) {
  variant(variantId: $id) {
    id rsIds referenceAllele alternateAllele
    credibleSets(page: {index: 0, size: 100}) {
      count
      rows {
        studyLocusId studyId studyType position pValueMantissa pValueExponent
        beta standardError sampleSize qtlGeneId
        variant { id rsIds }
        study {
          traitFromSource projectId nSamples
          target { approvedSymbol }
          biosample { biosampleName }
        }
      }
    }
  }
}
"""

COLOC_QUERY = """
query {
  credibleSet(studyLocusId: "f686a54c436cd4bbfdf8ebb27908f440") {
    studyLocusId studyId studyType pValueMantissa pValueExponent beta standardError
    variant { id rsIds }
    study { traitFromSource nSamples initialSampleSize }
    locus(variantIds: ["16_4206754_TC_T"], page: {index: 0, size: 10}) {
      count
      rows {
        variant { id rsIds }
        posteriorProbability beta pValueMantissa pValueExponent is95CredibleSet
      }
    }
    colocalisation(
      studyTypes: [eqtl, sqtl, tuqtl, pqtl, gwas]
      page: {index: 0, size: 100}
    ) {
      count
      rows {
        h3 h4 clpp colocalisationMethod numberColocalisingVariants betaRatioSignAverage
        otherStudyLocus {
          studyLocusId studyId studyType
          variant { id rsIds }
          study {
            traitFromSource projectId
            target { approvedSymbol }
            biosample { biosampleName }
          }
        }
      }
    }
  }
}
"""


def post(query, variables=None):
    response = requests.post(
        ENDPOINT, json={"query": query, "variables": variables or {}}, timeout=180
    )
    response.raise_for_status()
    payload = response.json()
    if "errors" in payload:
        raise RuntimeError(payload["errors"])
    return payload


def compact_locus(row):
    study = row["study"]
    return {
        "studyLocusId": row["studyLocusId"],
        "studyId": row["studyId"],
        "studyType": row["studyType"],
        "leadVariant": row["variant"],
        "pValueMantissa": row["pValueMantissa"],
        "pValueExponent": row["pValueExponent"],
        "beta_for_alternate_allele": row["beta"],
        "standardError": row["standardError"],
        "traitFromSource": study["traitFromSource"],
        "projectId": study["projectId"],
        "target": (study.get("target") or {}).get("approvedSymbol"),
        "biosample": (study.get("biosample") or {}).get("biosampleName"),
        "nSamples": study.get("nSamples"),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    variants = {}
    for variant_id in VARIANTS:
        payload = post(VARIANT_QUERY, {"id": variant_id})
        (args.output_dir / f"opentargets_2609_{variant_id}.json").write_text(
            json.dumps(payload, indent=2) + "\n"
        )
        variants[variant_id] = payload["data"]["variant"]

    coloc_payload = post(COLOC_QUERY)
    (args.output_dir / "opentargets_2609_qrs_colocalisation.json").write_text(
        json.dumps(coloc_payload, indent=2) + "\n"
    )
    qrs = coloc_payload["data"]["credibleSet"]
    qrs_pip = qrs["locus"]["rows"][0]["posteriorProbability"]
    lv_coloc = next(
        row
        for row in qrs["colocalisation"]["rows"]
        if row["otherStudyLocus"]["studyLocusId"] == LV_EXON_LOCUS
    )
    lv_exon = next(
        compact_locus(row)
        for row in variants["16_4206754_TC_T"]["credibleSets"]["rows"]
        if row["studyLocusId"] == LV_EXON_LOCUS
    )
    upstream = next(
        compact_locus(row)
        for row in variants["16_4206754_TC_T"]["credibleSets"]["rows"]
        if row["studyId"]
        == "fusion_leafcutter_muscle_naive_16_4204634_4206953_clu_2522_-"
    )
    summary = {
        "evidence_label": "computational_reproducibility",
        "source": "Open Targets Platform 26.09 legacy GraphQL API",
        "endpoint": ENDPOINT,
        "qrs": {
            "studyId": qrs["studyId"],
            "trait": qrs["study"]["traitFromSource"],
            "nSamples": qrs["study"]["nSamples"],
            "initialSampleSize": qrs["study"]["initialSampleSize"],
            "leadVariant": qrs["variant"],
            "beta_for_deletion_allele": qrs["beta"],
            "standardError": qrs["standardError"],
            "pValueMantissa": qrs["pValueMantissa"],
            "pValueExponent": qrs["pValueExponent"],
            "rs58255304_posteriorProbability": qrs_pip,
        },
        "lv_exon_qtl": lv_exon,
        "qrs_lv_exon_colocalisation": lv_coloc,
        "skeletal_muscle_upstream_junction_qtl": upstream,
        "coordinate_note": "FUSION Leafcutter reports 4206953; the locked 1-based junction notation uses 4206952 as the last exonic base. These are coordinate-convention equivalents, not two biological sites.",
        "interpretation": "High H4 supports a shared locus signal. It does not identify rs58255304 as causal; report PIP and CLPP alongside H4.",
    }
    assert summary["qrs"]["nSamples"] == 212199
    assert abs(qrs_pip - 0.24006392786424513) < 1e-15
    assert abs(lv_coloc["h4"] - 0.9963335329220955) < 1e-15
    assert abs(lv_coloc["clpp"] - 0.20378223219875422) < 1e-15
    assert lv_exon["beta_for_alternate_allele"] == 0.432024
    (args.output_dir / "opentargets_2609_verification.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
