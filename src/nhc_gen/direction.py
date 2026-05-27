"""Buried-volume direction selection for AuCl attachment.

Uses PCA-based best-fit plane normal estimation and Monte Carlo buried
volume integration (SambVca-style) to score candidate approach directions.
"""

import numpy as np
from scipy.spatial import KDTree

from .molecule import get_vdw_radius

# --- SambVca-style buried volume parameters -------------------------------
_BV_SPHERE_RADIUS = 3.5      # Sphere radius centred at metal (Angstrom)
_BV_N_SAMPLES = 5000         # Monte Carlo samples per direction
_VDW_SCALE = 1.17            # vdW scaling factor (SambVca standard)


def select_best(
    carb_xyz: np.ndarray,
    coords: np.ndarray,
    elems: list[str],
    mol: object = None,
    carb_idx: int | None = None,
    num_dirs: int = 200,
    au_c_dist: float = 1.98,
    probe_radius: float = 1.0,
    angle_limit: float = 90.0,
) -> np.ndarray:
    """Select the optimal direction for AuCl approach.

    The algorithm:
      1. Generates candidate directions on a Fibonacci sphere.
      2. Computes the ligand-plane normal via PCA (SVD) on all atoms
         within a 3.5 A radius of the carbene carbon.
      3. For each candidate direction, places a hypothetical metal at
         *au_c_dist* from the carbene and evaluates the **buried volume
         fraction** using Monte Carlo integration inside a 3.5 A sphere
         (SambVca-style).  The direction with the smallest buried volume
         (least steric clash) is returned.

    Args:
        carb_xyz: Carbene carbon position (3-element array).
        coords: (N, 3) array of all ligand atom positions.
        elems: Element symbols for every ligand atom.
        mol: RDKit ``Mol`` (optional, used for neighbour fallback).
        carb_idx: Index of the carbene carbon in ``mol`` (optional).
        num_dirs: Number of Fibonacci-sphere direction samples.
        au_c_dist: Au–C distance in Angstrom (determines metal centre).
        probe_radius: Kept for API compatibility (unused in scoring).
        angle_limit: Discard directions more than this many degrees from
            the PCA plane normal.

    Returns:
        Best-fit unit vector (3-element array).
    """
    # ----- 1. Fibonacci sphere directions ---------------------------------
    i = np.arange(0, num_dirs, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / num_dirs)
    theta = np.pi * (1.0 + 5.0**0.5) * i
    directions = np.column_stack(
        [np.cos(theta) * np.sin(phi),
         np.sin(theta) * np.sin(phi),
         np.cos(phi)]
    )

    # ----- 2. PCA plane normal --------------------------------------------
    normal = _pca_plane_normal(carb_xyz, coords, mol, carb_idx)

    # ----- 3. Score each direction ----------------------------------------
    kdtree = KDTree(coords)
    best_score = float("inf")
    best_dir = normal.copy()

    for u in directions:
        angle = np.degrees(np.arccos(np.clip(np.dot(u, normal), -1.0, 1.0)))
        if abs(angle) > angle_limit:
            continue

        metal_pos = carb_xyz + u * au_c_dist
        bv = _buried_volume(metal_pos, coords, elems, kdtree)

        if bv < best_score:
            best_score = bv
            best_dir = u

    return best_dir


# ---------------------------------------------------------------------------
# PCA plane normal
# ---------------------------------------------------------------------------

def _pca_plane_normal(
    carb_xyz: np.ndarray,
    coords: np.ndarray,
    mol: object = None,
    carb_idx: int | None = None,
    radius: float = 3.5,
) -> np.ndarray:
    """Best-fit plane normal at the carbene centre via PCA (SVD).

    All atoms within *radius* of the carbene carbon are collected and
    their coordinates centred.  Singular value decomposition gives the
    three principal axes; the third singular vector (smallest variance)
    is the plane normal.

    Falls back to the cross-product of the two nearest neighbours when
    fewer than 3 atoms are available within the sphere.

    The normal is oriented away from the molecular centre of mass.
    """
    # Collect nearby atoms
    dists = np.linalg.norm(coords - carb_xyz, axis=1)
    nearby_mask = dists <= radius
    n_nearby = int(np.sum(nearby_mask))

    if n_nearby < 3:
        # --- fallback: cross product of two nearest neighbours ------------
        order = np.argsort(dists)
        v1 = coords[order[1]] - carb_xyz
        v2 = coords[order[2]] - carb_xyz
        normal = np.cross(v1, v2)
        norm = np.linalg.norm(normal)
        return normal / norm if norm > 0 else np.array([0.0, 0.0, 1.0])

    # --- PCA via SVD ------------------------------------------------------
    centred = coords[nearby_mask] - carb_xyz
    _, _, Vt = np.linalg.svd(centred, full_matrices=False)
    normal = Vt[2]          # third right-singular vector = smallest variance

    # Orient away from the molecular centre of mass
    com = coords.mean(axis=0)
    if np.dot(normal, com - carb_xyz) > 0:
        normal = -normal

    return normal


# ---------------------------------------------------------------------------
# Monte Carlo buried volume (SambVca-style)
# ---------------------------------------------------------------------------

def _buried_volume(
    metal_pos: np.ndarray,
    coords: np.ndarray,
    elems: list[str],
    kdtree: KDTree,
) -> float:
    """Estimate the steric buried volume fraction at *metal_pos*.

    Uses Monte Carlo integration: :attr:`_BV_N_SAMPLES` points are drawn
    uniformly within a sphere of radius :attr:`_BV_SPHERE_RADIUS` centred
    on *metal_pos*.  Each point is checked for overlap with any ligand
    atom (scaled van der Waals spheres).  The fraction of "buried" points
    is returned as a measure of steric congestion.

    A fixed random seed (42) is used so that all candidate directions for
    a given molecule are evaluated on the same Monte Carlo ensemble,
    reducing sampling noise in the relative comparison.

    Returns:
        Buried volume fraction in [0, 1].
    """
    rng = np.random.default_rng(seed=42)
    n = _BV_N_SAMPLES
    r = _BV_SPHERE_RADIUS

    # Uniform points inside a sphere — Marsaglia method
    u = rng.normal(size=(n, 3))
    norm_u = np.linalg.norm(u, axis=1, keepdims=True)
    # Guard against division by zero (one-in-2^64 event)
    norm_u = np.where(norm_u > 0.0, norm_u, 1.0)
    radii = rng.random(n) ** (1.0 / 3.0) * r

    samples = u / norm_u * radii
    samples += metal_pos

    # Nearest-neighbour lookup
    dists, idxs = kdtree.query(samples, k=1)

    # Build scaled vdW array and check occupancy
    vdw = np.array([get_vdw_radius(e) * _VDW_SCALE for e in elems])

    return float(np.mean(dists < vdw[idxs]))
