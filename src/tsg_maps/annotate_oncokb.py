import logging
import os
import sys
from pathlib import Path

import pandas as pd

from tsg_maps.utils.log import setup_logging

log = logging.getLogger(__name__)

IN = Path("data/processed/cbioportal/mutations.maf")
OUT = Path("data/processed/cbioportal/mutations.oncokb.maf")
# the annotator reads and writes files: unique queries go in, annotated queries come out
QUERIES = Path("data/processed/cbioportal/oncokb_queries.maf")
QUERIES_ANNOTATED = Path("data/processed/cbioportal/oncokb_queries.annotated.maf")
# submodule; AnnotatorCore.py is a plain script there, not an installed package
ANNOTATOR_DIR = Path("oncokb-annotator")

# columns the annotator's answer depends on
# rows equal on these get the same annotation
QUERY_COLS = [
    "Hugo_Symbol",
    "HGVSp_Short",
    "Variant_Classification",
    "Protein_Start",
    "Protein_End",
    "NCBI_Build",
    "Mutation_Status",
]


def unique_queries(maf):
    # one row per distinct query, so each is sent to OncoKB only once
    # the other columns (sample, study) are kept from the first row of each
    return maf.drop_duplicates(subset=QUERY_COLS)


def join_annotations(maf, annotated):
    # the columns OncoKB added: everything in the annotated file that the MAF lacks
    oncokb_cols = [c for c in annotated.columns if c not in maf.columns]

    # give every MAF row the annotation of its query;
    # left: keep all MAF rows, even ones the annotator skipped (e.g. germline)
    # many_to_one: raise if a query appears twice in the annotated file
    return maf.merge(
        annotated[QUERY_COLS + oncokb_cols],
        on=QUERY_COLS,
        how="left",
        validate="many_to_one",
    )


def main():
    setup_logging()

    token = os.environ.get("ONCOKB_API_TOKEN")
    if not token:
        log.error("ONCOKB_API_TOKEN not set; run with: uv run --env-file .env python -m ...")
        sys.exit(1)

    # AnnotatorCore comes from the oncokb-annotator submodule (not an installed package),
    # so put its folder on the import path first.
    # NOTE: Import after setup_logging()
    # AnnotatorCore runs its own logging.basicConfig() on import,
    # which would otherwise make our setup_logging() a no-op.
    sys.path.insert(0, str(ANNOTATOR_DIR))
    import AnnotatorCore  # pyright: ignore[reportMissingImports]

    AnnotatorCore.setoncokbapitoken(token)
    AnnotatorCore.validate_oncokb_token()  # logs the expiry date, calls exit() if invalid

    # after validation, so the expiry message above is still shown;
    # hides the per-row "cancer type should be defined" messages
    logging.getLogger("AnnotatorCore").setLevel(logging.WARNING)

    maf = pd.read_csv(IN, sep="\t", low_memory=False)
    log.info("read %d rows from %s", len(maf), IN)

    queries = unique_queries(maf)
    queries.to_csv(QUERIES, sep="\t", index=False)
    log.info("wrote %d unique queries to %s", len(queries), QUERIES)

    # NOTE: not running through MafAnnotator.py, because
    # it only accepts API token as an explicit command-line argument
    # also... there are conflicts with the annotator's own logging
    # This might need checking if the annotator is updated
    # one call - the annotator sends the queries to OncoKB in batches of 200
    # TODO: implement caching and chunking
    log.info("annotating %s with OncoKB", QUERIES)
    AnnotatorCore.processalterationevents(
        eventfile=str(QUERIES),
        outfile=str(QUERIES_ANNOTATED),
        previousoutfile="",  # -p cache, broken in the annotator, not used
        defaultCancerType="",  # not needed for ONCOGENIC
        cancerTypeMap={},  # sample to cancer type not needed either
        annotatehotspots=False,
        user_input_query_type=AnnotatorCore.QueryType.HGVSP_SHORT,
        default_reference_genome=None,  # use each row's NCBI_Build
        include_descriptions=False,
    )
    log.info("wrote annotated queries to %s", QUERIES_ANNOTATED)

    annotated = pd.read_csv(QUERIES_ANNOTATED, sep="\t", low_memory=False)
    out = join_annotations(maf, annotated)
    counts = out["ONCOGENIC"].value_counts(dropna=False)
    log.info("ONCOGENIC counts: %s", counts.to_dict())

    out.to_csv(OUT, sep="\t", index=False)
    log.info("wrote %d rows to %s", len(out), OUT)


if __name__ == "__main__":
    main()
