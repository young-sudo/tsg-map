import logging
from pathlib import Path

import pandas as pd

from tsg_maps.utils.log import setup_logging

log = logging.getLogger(__name__)

IN = Path("data/raw/cbioportal/mutations.tsv")
OUT = Path("data/processed/cbioportal/mutations.maf")

# cBioPortal column to MAF column read by oncokb-annotator (case-insensitive there)
COLUMNS = {
    "hugoGeneSymbol": "Hugo_Symbol",
    "mutationType": "Variant_Classification",
    "sampleId": "Tumor_Sample_Barcode",
    "proteinChange": "HGVSp_Short",
    "proteinPosStart": "Protein_Start",
    "proteinPosEnd": "Protein_End",
    "ncbiBuild": "NCBI_Build",
    "mutationStatus": "Mutation_Status",
}

# kept under their cBioPortal names, for joining back later
ID_COLUMNS = ["studyId", "patientId", "entrezGeneId"]


def to_maf(df):
    maf = df[[*COLUMNS, *ID_COLUMNS]].rename(columns=COLUMNS)
    maf["HGVSp_Short"] = "p." + maf["HGVSp_Short"]
    return maf


def main():
    setup_logging()
    df = pd.read_csv(IN, sep="\t", low_memory=False)
    log.info("read %d rows from %s", len(df), IN)

    maf = to_maf(df)
    top = maf["Variant_Classification"].value_counts().head(5)
    log.info("top classifications: %s", top.to_dict())

    OUT.parent.mkdir(parents=True, exist_ok=True)
    maf.to_csv(OUT, sep="\t", index=False)
    log.info("wrote %d rows to %s", len(maf), OUT)


if __name__ == "__main__":
    main()
