import logging
from pathlib import Path


def setup_logging(level=logging.INFO, logfile="logs/tsg_maps.log"):
    Path(logfile).parent.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=level,
        format="[%(asctime)s] %(levelname)s %(module)s.%(funcName)s:%(lineno)d: %(message)s",
        handlers=[
            logging.StreamHandler(),  # sys.stderr by default
            logging.FileHandler(logfile),
        ],
    )


# usage
# log = logging.getLogger(__name__)

# log.debug("hidden: below INFO")
# log.info("fetching %d studies", 241)
# log.warning("study %s has no mutation profile", "acc_tcga")
# log.exception("fetch failed")
