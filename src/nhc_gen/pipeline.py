"""Parallel pipeline: SMILES → NHC-AuCl optimised structures."""

import os
import logging
import tempfile
import multiprocessing
import concurrent.futures

import numpy as np
import pandas as pd
from rdkit import Chem

from . import xyz
from .config import Config
from .molecule import find_carbene_carbon, mol_to_coords, generate_nhc_conformer
from .xtb import optimize as xtb_optimize
from .direction import select_best as select_direction
from .complex import generate_aucl

logger = logging.getLogger(__name__)


def _optimise_complex(
    elems: list[str],
    coords: np.ndarray,
    opt_path: str,
    config: Config,
) -> None:
    """Optimise the full NHC–AuCl complex with xTB.

    Falls back to writing the unoptimised geometry if xTB fails.
    """
    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            in_xyz = os.path.join(tmpdir, "complex.xyz")
            out_xyz = os.path.join(tmpdir, "complex_opt.xyz")

            xyz.write(in_xyz, elems, coords)
            success = xtb_optimize(
                in_xyz, out_xyz,
                method=config.method,
                charge=config.charge,
                uhf=config.uhf,
            )

            if success and os.path.exists(out_xyz):
                opt_coords = xyz.read_coords(out_xyz)
                xyz.write_with_header(opt_path, elems, opt_coords)
            else:
                xyz.write_with_header(opt_path, elems, coords)
    except Exception:
        logger.debug("Complex optimisation fallback to unoptimised structure", exc_info=True)
        xyz.write_with_header(opt_path, elems, coords)


# ---------------------------------------------------------------------------
# Module-level function required by ProcessPoolExecutor (must be picklable)
# ---------------------------------------------------------------------------
def process_row(row_dict: dict, config: Config) -> dict:
    """Generate and optimise a single NHC–AuCl complex from a CSV row.

    Args:
        row_dict: Dictionary with ``ID`` and ``SMILES`` keys.
        config: Run configuration.

    Returns:
        On success ``{"ID": ..., "carbene_idx": ..., "au_idx": ..., "cl_idx": ...}``.
        On failure ``{"ID": ..., "error": "..."}``.
    """
    try:
        mol_id = str(row_dict["ID"])
        smiles = str(row_dict["SMILES"])

        # --- Parse SMILES and locate the carbene carbon -------------------
        nhc_mol = Chem.MolFromSmiles(smiles)
        if nhc_mol is None:
            return {"ID": mol_id, "error": "Cannot parse SMILES"}

        carb_idxs = find_carbene_carbon(nhc_mol)
        if not carb_idxs:
            return {"ID": mol_id, "error": "No [C:999] tagged carbon found"}
        carb_idx = carb_idxs[0]

        # --- Generate and optimise NHC 3D structure -----------------------
        nhc_opt = generate_nhc_conformer(smiles, carb_idx)
        elems = [a.GetSymbol() for a in nhc_opt.GetAtoms()]
        coords = mol_to_coords(nhc_opt)
        carb_xyz = coords[carb_idx]

        # --- Select AuCl attachment direction -----------------------------
        try:
            direction = select_direction(
                carb_xyz, coords, elems,
                mol=nhc_opt, carb_idx=carb_idx,
                num_dirs=config.num_dirs,
                au_c_dist=config.au_c_dist,
            )
        except Exception:
            logger.debug("Direction selection failed for %s, using [0,0,1]", mol_id)
            direction = np.array([0.0, 0.0, 1.0])

        # --- Attach AuCl --------------------------------------------------
        au_elems, au_coords = generate_aucl(
            carb_xyz, direction,
            au_c_dist=config.au_c_dist,
            cl_dist=config.cl_dist,
        )
        au_idx = len(elems)
        cl_idx = len(elems) + 1

        total_elems = elems + au_elems
        total_coords = np.vstack([coords, au_coords])

        # --- Optimise the full complex ------------------------------------
        opt_path = os.path.join(config.output_dir, f"{mol_id}_opt.xyz")
        _optimise_complex(total_elems, total_coords, opt_path, config)

        return {
            "ID": mol_id,
            "carbene_idx": carb_idx,
            "au_idx": au_idx,
            "cl_idx": cl_idx,
        }

    except Exception as exc:
        logger.debug("Failed %s: %s", row_dict.get("ID", "?"), exc)
        return {
            "ID": str(row_dict.get("ID", "unknown")),
            "error": str(exc),
        }


# ---------------------------------------------------------------------------
# Pipeline entry point
# ---------------------------------------------------------------------------
def run(config: Config) -> None:
    """Run the full parallel pipeline.

    Reads the input CSV, dispatches each row to a worker process for
    3D generation and xTB optimisation, then writes the atom-index
    summary and error report.

    Args:
        config: Run configuration.
    """
    os.makedirs(config.output_dir, exist_ok=True)

    # ---- Load input ------------------------------------------------------
    df = pd.read_csv(config.input_csv)
    records = df.to_dict(orient="records")
    logger.info("Loaded %d records from %s", len(records), config.input_csv)

    # ---- Parallel dispatch -----------------------------------------------
    cpu_count = multiprocessing.cpu_count()
    max_workers = config.workers or max(1, cpu_count - 10)
    logger.info("Starting with %d workers (CPU cores: %d)", max_workers, cpu_count)

    results: list[dict] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(process_row, row, config): row.get("ID")
            for row in records
        }
        for future in concurrent.futures.as_completed(futures):
            row_id = futures[future]
            try:
                results.append(future.result())
            except Exception as exc:
                results.append({"ID": row_id, "error": str(exc)})

    # ---- Write atom-index summary ----------------------------------------
    success = [r for r in results if r and "error" not in r]
    if success:
        idx_path = os.path.join(config.output_dir, "atom_indices.csv")
        pd.DataFrame(success).to_csv(idx_path, index=False)
        logger.info("Wrote atom index → %s", idx_path)

    # ---- Write error report ----------------------------------------------
    errors = [r for r in results if r and "error" in r]
    if errors:
        err_path = os.path.join(config.output_dir, "errors.csv")
        pd.DataFrame(errors).to_csv(err_path, index=False)
        logger.warning("Wrote %d error(s) → %s", len(errors), err_path)
