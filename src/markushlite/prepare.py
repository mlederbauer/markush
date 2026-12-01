"""Turn whatever the user has (SMILES, Mols, a file) into clean RDKit molecules."""

from __future__ import annotations

from pathlib import Path

from rdkit import Chem
from rdkit.rdBase import BlockLogs


def _largest_fragment(mol: Chem.Mol) -> Chem.Mol:
    frags = Chem.GetMolFrags(mol, asMols=True)
    return max(frags, key=lambda f: (f.GetNumHeavyAtoms(), Chem.MolToSmiles(f)))


def read_file(path: str | Path) -> list[str | Chem.Mol]:
    """Read ``.sdf`` or a text file with one SMILES per line (first token; blank
    lines and ``#`` comments ignored; ``-`` reads stdin)."""
    if str(path) == "-":
        import sys
        text = sys.stdin.read()
    elif Path(path).suffix.lower() == ".sdf":
        return list(Chem.SDMolSupplier(str(path)))  # None entries are reported as unparseable
    else:
        text = Path(path).read_text()
    out = []
    for line in text.splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            out.append(line.split()[0])
    return out


def prepare(inputs, *, strip_salts: bool = False) -> tuple[list[Chem.Mol], list[tuple[object, str]]]:
    """Return ``(mols, skipped)``. ``skipped`` holds ``(input, reason)`` for
    anything unusable: unparseable, empty, or not a str / Mol.

    ``strip_salts`` keeps only the largest fragment of multi-component inputs.
    """
    mols, skipped = [], []
    for x in inputs:
        if isinstance(x, str):
            with BlockLogs():
                mol = Chem.MolFromSmiles(x.strip()) if x.strip() else None
            if mol is None:
                skipped.append((x, "empty" if not x.strip() else "cannot parse SMILES"))
                continue
        elif isinstance(x, Chem.Mol):
            mol = x
        else:
            skipped.append((x, "unparseable" if x is None else f"unsupported type {type(x).__name__}"))
            continue
        mol = Chem.RemoveHs(mol)
        if mol.GetNumAtoms() == 0:
            skipped.append((x, "empty molecule"))
            continue
        if strip_salts and len(Chem.GetMolFrags(mol)) > 1:
            mol = _largest_fragment(mol)
        mols.append(mol)
    return mols, skipped
