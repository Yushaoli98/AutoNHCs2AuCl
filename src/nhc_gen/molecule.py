"""RDKit-based molecular operations for NHC ligands."""

import os
import logging
import tempfile

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from . import xyz
from .xtb import optimize as xtb_optimize

logger = logging.getLogger(__name__)


def find_carbene_carbon(mol: Chem.Mol) -> list[int]:
    """Locate carbon atoms tagged with ``[C:999]`` in a molecule.

    Args:
        mol: RDKit Mol object.

    Returns:
        List of atom indices tagged with molAtomMapNumber 999.
    """
    indices: list[int] = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "C" and atom.HasProp("molAtomMapNumber"):
            try:
                if int(atom.GetProp("molAtomMapNumber")) == 999:
                    indices.append(atom.GetIdx())
            except ValueError:
                continue
    return indices


def mol_to_coords(mol: Chem.Mol) -> np.ndarray:
    """Extract (N, 3) coordinate array from a molecule's conformer."""
    conf = mol.GetConformer()
    return np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])


def get_vdw_radius(elem: str) -> float:
    """Van der Waals radius (Angstrom) for common elements."""
    radii = {
        "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
        "P": 1.80, "S": 1.80, "Cl": 1.75, "Br": 1.85, "I": 1.98,
        "Au": 1.66,
    }
    return radii.get(elem, 1.7)


def generate_nhc_conformer(smiles: str, carbene_idx: int | None = None) -> Chem.Mol:
    """Generate a 3D conformer for an NHC molecule and optimise with xTB.

    Args:
        smiles: NHC SMILES string.
        carbene_idx: Atom index of the carbene carbon whose attached
            hydrogens should be removed before embedding.

    Returns:
        RDKit Mol with an optimised 3D conformer.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Cannot parse SMILES: {smiles}")

    mol = Chem.AddHs(mol)

    if carbene_idx is not None:
        mol = _remove_carbene_hydrogens(mol, carbene_idx)

    AllChem.EmbedMolecule(mol, AllChem.ETKDG())
    _optimise_with_xtb(mol)
    return mol


def _remove_carbene_hydrogens(mol: Chem.Mol, carbene_idx: int) -> Chem.Mol:
    """Strip hydrogen atoms bound to the carbene carbon.

    The carbene carbon in an NHC should retain its lone pair rather than
    having a fourth (hydrogen) substituent after 3D embedding.
    """
    rw = Chem.RWMol(mol)
    atom = rw.GetAtomWithIdx(carbene_idx)
    to_remove = [nbr.GetIdx() for nbr in atom.GetNeighbors() if nbr.GetSymbol() == "H"]
    for idx in sorted(to_remove, reverse=True):
        rw.RemoveAtom(idx)
    return rw.GetMol()


def _optimise_with_xtb(mol: Chem.Mol) -> None:
    """Replace the molecule's 3D coordinates with the xTB-optimised geometry."""
    with tempfile.TemporaryDirectory() as tmpdir:
        in_xyz = os.path.join(tmpdir, "nhc.xyz")
        out_xyz = os.path.join(tmpdir, "nhc_opt.xyz")

        elems = [a.GetSymbol() for a in mol.GetAtoms()]
        coords = mol_to_coords(mol)
        xyz.write(in_xyz, elems, coords)

        if xtb_optimize(in_xyz, out_xyz) and os.path.exists(out_xyz):
            opt_coords = xyz.read_coords(out_xyz)
            for i, (x, y, z) in enumerate(opt_coords):
                mol.GetConformer().SetAtomPosition(i, (float(x), float(y), float(z)))
