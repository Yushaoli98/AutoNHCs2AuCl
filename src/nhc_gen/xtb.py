"""xTB semi-empirical quantum chemistry subprocess wrapper."""

import os
import shutil
import subprocess
import logging

logger = logging.getLogger(__name__)


def optimize(
    in_xyz: str,
    out_xyz: str,
    method: str = "gfn2",
    charge: int = 0,
    uhf: int = 0,
) -> bool:
    """Run a geometry optimisation with ``xtb``.

    The subprocess is pinned to a single thread (``OMP_NUM_THREADS=1``) to
    prevent CPU oversubscription when many workers run in parallel.

    Args:
        in_xyz: Path to input XYZ file.
        out_xyz: Path for the optimised XYZ output.
        method: xTB Hamiltonian (``"gfn1"`` or ``"gfn2"``).
        charge: Total molecular charge.
        uhf: Number of unpaired electrons.

    Returns:
        ``True`` if the optimisation succeeded and ``xtbopt.xyz`` was produced.
    """
    method_flag = method[-1]  # "gfn2" -> "2", "gfn1" -> "1"
    workdir = os.path.dirname(in_xyz) or "."

    cmd = [
        "xtb", os.path.basename(in_xyz),
        "--opt",
        "--gfn", method_flag,
        "--chrg", str(charge),
        "--uhf", str(uhf),
    ]

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    try:
        subprocess.run(cmd, capture_output=True, text=True, check=True, cwd=workdir, env=env)
    except Exception as exc:
        logger.debug("xTB subprocess failed: %s", exc)
        return False

    src = os.path.join(workdir, "xtbopt.xyz")
    if not os.path.exists(src):
        logger.debug("xTB did not produce xtbopt.xyz in %s", workdir)
        return False

    os.makedirs(os.path.dirname(out_xyz) or ".", exist_ok=True)
    shutil.move(src, out_xyz)
    return True
