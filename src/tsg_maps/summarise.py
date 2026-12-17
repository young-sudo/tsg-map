import logging
from pathlib import Path

import pandas as pd

from tsg_maps.utils.log import setup_logging

log = logging.getLogger(__name__)

IN_MAPPED = Path("data/processed/map/variants_mapped.tsv")
IN_ISOFORM = Path("data/processed/dms/isoform_check.tsv")
OUT_SUMMARY = Path("data/processed/map/summary.tsv")  # one row per gene


def summarise(mapped, isoform):
    # one row per gene: the counts behind the two percentages
    groups = mapped.groupby("gene")
    out = groups.agg(
        n_tested=("variant", "size"),
        n_observed=("observed", "sum"),
        n_driver=("driver", "sum"),
        n_driver_curated=("driver_curated", "sum"),
    )

    # share of the DMS map that is a known driver
    out["pct_tested"] = 100 * out["n_driver"] / out["n_tested"]
    # share of the variants patients actually carry; NaN when nothing was observed
    out["pct_observed"] = 100 * out["n_driver"] / out["n_observed"]

    # frac_match flags genes whose DMS positions disagree with cBioPortal's transcript,
    # so their joins (and therefore every count above) are untrustworthy
    out = out.reset_index().merge(isoform[["gene", "frac_match"]], on="gene", how="left")
    return out.sort_values("gene")


def main():
    setup_logging()

    mapped = pd.read_csv(IN_MAPPED, sep="\t")
    log.info("read %d rows from %s", len(mapped), IN_MAPPED)

    isoform = pd.read_csv(IN_ISOFORM, sep="\t")
    log.info("read %d rows from %s", len(isoform), IN_ISOFORM)

    summary = summarise(mapped, isoform)
    log.info("summarised %d genes", len(summary))
    flagged = summary[summary["frac_match"] < 1]
    if len(flagged):
        genes = flagged["gene"].tolist()
        log.warning("%d genes below 100%% isoform match: %s", len(genes), genes)

    summary.to_csv(OUT_SUMMARY, sep="\t", index=False)
    log.info("wrote %d rows to %s", len(summary), OUT_SUMMARY)


if __name__ == "__main__":
    main()
