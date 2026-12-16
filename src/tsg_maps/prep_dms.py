import logging
from pathlib import Path

import pandas as pd

from tsg_maps.utils.log import setup_logging

log = logging.getLogger(__name__)

IN_DMS = Path("data/09_combined_TSG_aPCA_variant_table.tsv")
IN_MUT = Path("data/raw/cbioportal/mutations.tsv")
OUT_VARIANTS = Path("data/processed/dms/variants.tsv")
OUT_ISOFORM = Path("data/processed/dms/isoform_check.tsv")


def filter_rows(df):
    # filter out WT rows, missing rows and stop mutations
    # NOTE: this might be specific for the DMS data I got
    # WT is True for both wild-type row styles ('wt' and NaN mutation)
    keep = ~df["WT"] & ~df["missing"] & (df["mut_aa"] != "*")
    return df[keep]


def add_key(df):
    # in the DMS data the mutation column counts relative to domain
    # it will later allow to join with cBioPortal data

    # add column "variant" for protein-level change, e.g. E276A
    # same format as cBioPortal proteinChange
    # first to int because of NaN's are float
    # then back to str because we want to concatenate names with strings
    pos = df["pos_in_uniprot"].astype(int).astype(str)
    return df.assign(variant=df["wt_aa"] + pos + df["mut_aa"])


def join_libraries(s):
    return ",".join(sorted(s.unique()))


def dedupe(df):
    # deduplicate so that it's one row per protein-level variant

    # group rows with same gene and variant
    groups = df.groupby(["gene", "variant"])

    # identical within a group (they make up the key), so take the first
    out = groups[["wt_aa", "pos_in_uniprot", "mut_aa"]].first()
    out["pos_in_uniprot"] = out["pos_in_uniprot"].astype(int)  # back to int
    out["scaled_gr"] = groups["scaled_gr"].mean()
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

    df = filter_rows(df)
    log.info("kept %d rows after dropping WT, missing and stop rows", len(df))

    variants = dedupe(add_key(df))
    n_genes = variants["gene"].nunique()
    log.info("%d unique variants in %d genes", len(variants), n_genes)

    mut = pd.read_csv(IN_MUT, sep="\t", low_memory=False)
    log.info("read %d mutations from %s", len(mut), IN_MUT)

    iso = isoform_check(variants, mut)
    off = iso[iso["frac_match"] < 1]
    log.info("isoform check covered %d of %d genes", len(iso), n_genes)
    log.warning("%d genes below 100%% match: %s", len(off), off["gene"].tolist())

    OUT_VARIANTS.parent.mkdir(parents=True, exist_ok=True)
    variants.to_csv(OUT_VARIANTS, sep="\t", index=False)  # TODO: handle offset isoforms
    log.info("wrote %d rows to %s", len(variants), OUT_VARIANTS)
    iso.to_csv(OUT_ISOFORM, sep="\t", index=False)
    log.info("wrote %d rows to %s", len(iso), OUT_ISOFORM)


if __name__ == "__main__":
    main()
