"""CLI argument parsing and run configuration."""

import argparse
from dataclasses import dataclass, field
from typing import Optional


@dataclass
class Config:
    """Immutable run configuration assembled from CLI arguments."""

    input_csv: str
    output_dir: str = "./output"
    au_c_dist: float = 1.98
    cl_dist: float = 2.30
    num_dirs: int = 200
    workers: Optional[int] = None
    method: str = "gfn2"
    charge: int = 0
    uhf: int = 0
    debug: bool = False


def parse_args(argv: Optional[list[str]] = None) -> Config:
    """Parse command-line arguments into a ``Config`` dataclass.

    Args:
        argv: Argument list (defaults to ``sys.argv[1:]``).

    Returns:
        Populated Config instance.
    """
    parser = argparse.ArgumentParser(
        description="NHC-AuCl complex structure generation pipeline",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument("input_csv", help="CSV file with 'ID' and 'SMILES' columns")
    parser.add_argument("-o", "--output-dir", default="./output", help="Output directory")
    parser.add_argument("--au-c-dist", type=float, default=1.98, help="Au-C distance (Angstrom)")
    parser.add_argument("--cl-dist", type=float, default=2.30, help="Cl-Au distance (Angstrom)")
    parser.add_argument("--num-dirs", type=int, default=200, help="Fibonacci sphere candidate directions")
    parser.add_argument(
        "-w", "--workers", type=int, default=None,
        help="Parallel worker count (default: CPU count - 10)"
    )
    parser.add_argument("--method", default="gfn2", choices=["gfn1", "gfn2"], help="xTB method")
    parser.add_argument("--charge", type=int, default=0, help="Molecular charge")
    parser.add_argument("--uhf", type=int, default=0, help="Unpaired electrons")
    parser.add_argument("--debug", action="store_true", help="Verbose debug logging")

    args = parser.parse_args(argv)
    return Config(**vars(args))
