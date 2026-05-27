"""Buried-volume direction selection for AuCl attachment."""

import numpy as np
from scipy.spatial import KDTree

from .molecule import get_vdw_radius


def select_best(
    carb_xyz: np.ndarray,
    coords: np.ndarray,
    elems: list[str],
    mol: object = None,
    carb_idx: int | None = None,
    num_dirs: int = 200,
    probe_radius: float = 1.0,
    angle_limit: float = 90.0,
) -> np.ndarray:
    """Pick the direction with minimal steric clash for AuCl approach.

    The algorithm samples candidate directions on a Fibonacci sphere, evaluates
    each by placing a probe sphere at the Buried-volume radius and measuring
    overlap with ligand atoms, then returns the unit vector with the lowest
    clash score.

    Args:
        carb_xyz: Carbene carbon position (3-element array).
        coords: (N, 3) array of all ligand atom positions.
        elems: Element symbols for every ligand atom.
        mol: RDKit ``Mol`` (needed for neighbour detection when provided).
        carb_idx: Index of the carbene carbon in ``mol``.
        num_dirs: Number of Fibonacci-sphere direction samples.
        probe_radius: Radius of the probe sphere used for clash detection.
        angle_limit: Discard directions more than this many degrees from the
            ligand-plane normal.

    Returns:
        Best-fit unit vector (3-element array).
    """
    # ----- Fibonacci sphere directions -----------------------------------
    idx = np.arange(0, num_dirs, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / num_dirs)
    theta = np.pi * (1.0 + 5.0**0.5) * idx
    directions = np.column_stack(
        [np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]
    )

    # ----- Plane normal (cross product of two carbene neighbours) --------
    normal = _plane_normal(carb_xyz, coords, mol, carb_idx)
    max_dist = float(np.max(np.linalg.norm(coords - carb_xyz, axis=1)))
    bur_radius = min(3.5, max_dist * 0.5)

    # ----- Score each direction -------------------------------------------
    kdtree = KDTree(coords)
    k = min(len(coords), 20)
    best_score = float("inf")
    best_dir = normal

    for u in directions:
        angle = np.degrees(np.arccos(np.clip(np.dot(u, normal), -1.0, 1.0)))
        if abs(angle) > angle_limit:
            continue

        probe = carb_xyz + u * bur_radius
        dists, idxs = kdtree.query(probe, k=k)

        # np.isscalar → single-result query, wrap into arrays
        if np.isscalar(dists):
            dists = np.array([dists])
            idxs = np.array([idxs])

        score = 0.0
        for d, j in zip(dists, idxs):
            vdw = get_vdw_radius(elems[j])
            if d < vdw + probe_radius:
                overlap = vdw + probe_radius - float(d)
                score += overlap**2 * vdw

        if score < best_score:
            best_score = score
            best_dir = u

    return best_dir


def _plane_normal(
    carb_xyz: np.ndarray,
    coords: np.ndarray,
    mol: object,
    carb_idx: int | None,
) -> np.ndarray:
    """Compute the normal to the ligand plane at the carbene centre."""
    if mol is not None and carb_idx is not None:
        carb_atom = mol.GetAtomWithIdx(carb_idx)
        neighbours = [nbr.GetIdx() for nbr in carb_atom.GetNeighbors()][:2]
        if len(neighbours) < 2:
            raise ValueError("Carbene carbon has fewer than 2 neighbours")
    else:
        dists = np.linalg.norm(coords - carb_xyz, axis=1)
        neighbours = np.argsort(dists)[1:3]

    v1 = coords[neighbours[0]] - carb_xyz
    v2 = coords[neighbours[1]] - carb_xyz
    normal = np.cross(v1, v2)
    norm = np.linalg.norm(normal)
    return normal / norm if norm > 0 else np.array([0.0, 0.0, 1.0])
