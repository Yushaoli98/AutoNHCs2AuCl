"""AuCl fragment generation."""

import numpy as np


def generate_aucl(
    carb_xyz: np.ndarray,
    direction: np.ndarray,
    au_c_dist: float = 1.98,
    cl_dist: float = 2.30,
) -> tuple[list[str], np.ndarray]:
    """Place Au and Cl atoms along *direction* from the carbene carbon.

    The Au atom is placed at *au_c_dist* from the carbene carbon, and the
    Cl atom a further *cl_dist* beyond Au along the same vector, maintaining
    a linear C–Au–Cl geometry.

    Args:
        carb_xyz: Carbene carbon position (3-element array).
        direction: Unit vector for the AuCl axis.
        au_c_dist: Au–C bond length in Angstrom.
        cl_dist: Cl–Au distance in Angstrom.

    Returns:
        ``(element_symbols, coordinates)`` where *coordinates* has shape
        ``(2, 3)`` for Au then Cl.
    """
    u = np.asarray(direction, dtype=float)
    u /= np.linalg.norm(u)

    au = carb_xyz + u * au_c_dist
    cl = au + u * cl_dist

    return ["Au", "Cl"], np.vstack([au, cl])
