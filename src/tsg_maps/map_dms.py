import logging
from pathlib import Path

import pandas as pd

from tsg_maps.utils.log import setup_logging

log = logging.getLogger(__name__)

IN_MAF = Path("data/processed/cbioportal/mutations.oncokb.maf")
IN_VARIANTS = Path("data/processed/dms/variants.tsv")
OUT_MAPPED = Path("data/processed/map/variants_mapped.tsv")  # one row per DMS variant

# OncoKB ONCOGENIC values counted as drivers
DRIVER_LABELS = ["Oncogenic", "Likely Oncogenic"]


def patient_variants(maf):
    # one row per (gene, variant) seen in patients, missense only
    mis = maf[maf["Variant_Classification"] == "Missense_Mutation"]
    mis = mis.assign(
        gene=mis["Hugo_Symbol"],
        variant=mis["HGVSp_Short"].str.removeprefix("p."),  # match DMS key
        driver=mis["ONCOGENIC"].isin(DRIVER_LABELS),
        curated=mis["VARIANT_IN_ONCOKB"].eq(True),  # only curated variants
    )
    # curated driver - OncoKB reviewed this exact variant
    # else the label is inferred
    # (hotspot or truncation rule)
    mis = mis.assign(driver_curated=mis["driver"] & mis["curated"])

    # NOTE: not every Missense_Mutation is a single substitution. cBioPortal classifies
    # di-nucleotide changes as missense (e.g. E1352_E1353delinsDK) and some studies report
    # only p.MUTATED with no position. Kept here; they simply never match a DMS key.

    groups = mis.groupby(["gene", "variant"])
    out = groups["ONCOGENIC"].first().to_frame()  # first non-NaN label
    out["n_labels"] = groups["ONCOGENIC"].nunique()  # should be 1
    # >1 means conflicting labels
    # e.g. if TP53 p.R175H is Oncogenic in one study and Unknown in another
    out["driver"] = groups["driver"].any()  # driver if any sample is labelled a driver
    out["driver_curated"] = groups["driver_curated"].any()
    out["n_samples"] = groups["Tumor_Sample_Barcode"].nunique()  # duplicates counted once
    return out.reset_index()


def map_variants(variants, patients):
    # the patient side is missense only
    # so DMS stop variants don't match
    dms = variants[variants["mut_type"] == "missense"]
    # a gene that was never downloaded would look entirely unobserved
    dms = dms[dms["gene"].isin(patients["gene"].unique())]

    # keep every DMS variant; the ones no patient carries get NaN from the right side
    out = dms.merge(patients, on=["gene", "variant"], how="left", validate="one_to_one")

    out["observed"] = out["n_samples"].notna()
    # fillna before astype: astype(bool) alone would turn NaN into True
    out["driver"] = out["driver"].fillna(False).astype(bool)
    out["driver_curated"] = out["driver_curated"].fillna(False).astype(bool)
    out["n_samples"] = out["n_samples"].fillna(0).astype(int)
    return out


def main():
    setup_logging()

    maf = pd.read_csv(IN_MAF, sep="\t", low_memory=False)
    log.info("read %d rows from %s", len(maf), IN_MAF)

    patients = patient_variants(maf)
    log.info(
        "%d missense variants in patients, %d drivers (%d curated)",
        len(patients),
        patients["driver"].sum(),
        patients["driver_curated"].sum(),
    )
    conflicts = patients[patients["n_labels"] > 1]
    if len(conflicts):
        log.warning("%d variants with conflicting ONCOGENIC labels", len(conflicts))

    variants = pd.read_csv(IN_VARIANTS, sep="\t")
    log.info("read %d rows from %s", len(variants), IN_VARIANTS)

    mapped = map_variants(variants, patients)
    log.info(
        "%d DMS missense variants in %d genes, %d observed in patients, %d drivers (%d curated)",
        len(mapped),
        mapped["gene"].nunique(),
        mapped["observed"].sum(),
        mapped["driver"].sum(),
        mapped["driver_curated"].sum(),
    )
    # patient variants with no DMS row: outside the tested domains, or a key that cannot match
    log.info("%d patient variants not in the DMS map", len(patients) - mapped["observed"].sum())

    OUT_MAPPED.parent.mkdir(parents=True, exist_ok=True)
    mapped.to_csv(OUT_MAPPED, sep="\t", index=False)
    log.info("wrote %d rows to %s", len(mapped), OUT_MAPPED)


if __name__ == "__main__":
    main()
