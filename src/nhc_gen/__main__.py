"""Entry point for ``python -m nhc_gen`` and the ``nhc-gen`` console script."""

import os
import sys
import logging
import tempfile

from .config import parse_args
from .pipeline import run as run_pipeline


def main() -> None:
    """CLI entry point: parse arguments, prepare runtime, launch pipeline."""
    config = parse_args()

    logging.basicConfig(
        level=logging.DEBUG if config.debug else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%H:%M:%S",
    )
    # Quiet down noisy third-party loggers unless in debug mode
    if not config.debug:
        logging.getLogger("rdkit").setLevel(logging.WARNING)

    _setup_tempdir()

    logger = logging.getLogger("nhc_gen")
    logger.info("Starting nhc-gen v%s", __import__(__package__).__version__)

    run_pipeline(config)


def _setup_tempdir() -> None:
    """Point ``tempfile`` at a RAM-backed directory when available.

    xTB generates several intermediate files per optimisation; routing them
    through ``/dev/shm`` (tmpfs) avoids disk I/O and improves throughput on
    high-core-count machines.
    """
    if os.path.isdir("/dev/shm"):
        tmp_base = os.path.join("/dev/shm", "nhc_gen_tmp")
        os.makedirs(tmp_base, exist_ok=True)
        tempfile.tempdir = tmp_base


if __name__ == "__main__":
    main()
