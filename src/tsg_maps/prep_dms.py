import logging
from pathlib import Path

import numpy as np
import pandas as pd

from tsg_maps.utils.log import setup_logging

log = logging.getLogger(__name__)

IN_DMS = Path("data/09_combined_TSG_aPCA_variant_table.tsv")
IN_MUT = Path("data/raw/cbioportal/mutations.tsv")
OUT_ROWS = Path("data/processed/dms/rows.tsv")  # one row per measurement, for library-level work
OUT_VARIANTS = Path("data/processed/dms/variants.tsv")  # one row per variant, for mapping
OUT_ISOFORM = Path("data/processed/dms/isoform_check.tsv")


def filter_rows(df):
    # filter out WT rows and missing rows
    # WT is True for both wild-type row styles ('wt' and NaN mutation)
    keep = ~df["WT"] & ~df["missing"]
    return df[keep]


def add_key(df):
    # in the DMS data the mutation column counts relative to domain
    # it will later allow to join with cBioPortal data

    # add column "variant" for protein-level change, e.g. E276A
    # same format as cBioPortal proteinChange
    # first to int because of NaN's are float
    # then back to str because we want to concatenate names with strings
    pos = df["pos_in_uniprot"].astype(int).astype(str)
    # stops are kept as e.g. E276*; mut_type tells them apart from missense
    mut_type = df["mut_aa"].eq("*").map({True: "stop", False: "missense"})
    return df.assign(variant=df["wt_aa"] + pos + df["mut_aa"], mut_type=mut_type)


def join_libraries(s):
    return ",".join(sorted(s.unique()))


def inverse_variance(df, value, sigma):
    # inverse-variance weighted mean per variant
    # 1. each repeat weighted by 1/sigma^2, so noisier measurements count less
    # 2. combined sigma = 1/sqrt(sum of weights)
    w = 1 / df[sigma] ** 2
    tmp = pd.DataFrame({"gene": df["gene"], "variant": df["variant"], "w": w, "wx": w * df[value]})
    # min_count=1, so a variant with no scored repeat gets NaN, not 0
    sums = tmp.groupby(["gene", "variant"])[["w", "wx"]].sum(min_count=1)
    return sums["wx"] / sums["w"], 1 / np.sqrt(sums["w"])


def dedupe(df):
    # deduplicate so that it's one row per protein-level variant

    # group rows with same gene and variant
    groups = df.groupby(["gene", "variant"])

    # identical within a group (they make up the key), so take the first
    out = groups[["wt_aa", "pos_in_uniprot", "mut_aa", "mut_type"]].first()
    out["pos_in_uniprot"] = out["pos_in_uniprot"].astype(int)  # back to int
    # repeats (overlapping domains in 2 libraries) combined by inverse-variance weighting
    out["scaled_gr"], out["scaled_gr_sigma"] = inverse_variance(df, "scaled_gr", "scaled_gr_sigma")
    out["fitness_dom"], out["sigma_dom"] = inverse_variance(df, "fitness_dom", "sigma_dom")
    out["n_rows"] = groups.size()
    out["libraries"] = groups["library"].agg(join_libraries)

    # gene and variant are the index after groupby
    return out.reset_index()


def patient_residues(mut):
    # reference (patient) residue and position from missense proteinChange
    # e.g. R276W -> R, 276
    missense = mut[mut["mutationType"] == "Missense_Mutation"]
    parts = missense["proteinChange"].str.extract(r"^([A-Z])(\d+)[A-Z]$")

    residues = pd.DataFrame(
        {
            "gene": missense["hugoGeneSymbol"],
            "ref_aa": parts[0],
            "pos_in_uniprot": pd.to_numeric(parts[1]),
        }
    )
    # one row per residue, not per patient
    # so unique gene, position, reference residue rows
    return residues.dropna().drop_duplicates()


def isoform_check(variants, mut):
    # per gene - does the DMS wt_aa match cBioPortal's reference residue?
    # if ~100% match = same numbering
    # if else much lower = isoform offset

    # take unique positions and residues from DMS data
    dms = variants[["gene", "pos_in_uniprot", "wt_aa"]].drop_duplicates()

    # only positions present in both sources can be compared
    both = dms.merge(patient_residues(mut), on=["gene", "pos_in_uniprot"])
    both["match"] = both["wt_aa"] == both["ref_aa"]

    # summary counting and calculating fraction of matches per gene
    groups = both.groupby("gene")
    out = groups.size().to_frame("n_positions")  # rows per gene, as column
    out["n_match"] = groups["match"].sum()
    out["frac_match"] = out["n_match"] / out["n_positions"]
    return out.reset_index()


def main():
    setup_logging()
    df = pd.read_csv(IN_DMS, sep="\t", low_memory=False)
    log.info("read %d rows from %s", len(df), IN_DMS)

    df = add_key(filter_rows(df))
    log.info("kept %d rows after dropping WT and missing rows", len(df))
    log.info("mut_type counts: %s", df["mut_type"].value_counts().to_dict())

    OUT_ROWS.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_ROWS, sep="\t", index=False)
    log.info("wrote %d rows to %s", len(df), OUT_ROWS)

    variants = dedupe(df)
    n_genes = variants["gene"].nunique()
    log.info("%d unique variants in %d genes", len(variants), n_genes)

    mut = pd.read_csv(IN_MUT, sep="\t", low_memory=False)
    log.info("read %d mutations from %s", len(mut), IN_MUT)

    iso = isoform_check(variants, mut)
    off = iso[iso["frac_match"] < 1]
    log.info("isoform check covered %d of %d genes", len(iso), n_genes)
    log.warning("%d genes below 100%% match: %s", len(off), off["gene"].tolist())

    variants.to_csv(OUT_VARIANTS, sep="\t", index=False)  # TODO: handle offset isoforms
    log.info("wrote %d rows to %s", len(variants), OUT_VARIANTS)
    iso.to_csv(OUT_ISOFORM, sep="\t", index=False)
    log.info("wrote %d rows to %s", len(iso), OUT_ISOFORM)


if __name__ == "__main__":
    main()
