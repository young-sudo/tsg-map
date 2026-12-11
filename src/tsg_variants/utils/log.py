import logging

def setup_logging(level=logging.INFO):
    logging.basicConfig(
        level=level,
        format="[%(asctime)s] %(levelname)s %(name)s: %(message)s",
    )

# usage
# log = logging.getLogger(__name__)

# log.debug("hidden: below INFO")
# log.info("fetching %d studies", 241)
# log.warning("study %s has no mutation profile", "acc_tcga")
# log.exception("fetch failed")
