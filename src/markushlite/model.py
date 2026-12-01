"""The Markush data model: a core molecule plus variable sites.

A Markush structure here is a fixed RDKit core molecule and a tuple of sites.
Every site varies independently of the others, and the set of molecules the
Markush describes is the Cartesian product of all site choices.

Two kinds of site are supported (Barnard's s- and p-variation):

* ``RGroup``: a fixed core atom carrying one of several options.
* ``PositionVariation``: one of several options, attached at any one of a set
  of core atoms.

An *option* is a tuple of fragment SMILES, each with exactly one ``*`` marking
the attachment point. The empty tuple ``()`` means "nothing attached" (H).
"""

from __future__ import annotations

import itertools
import json
from dataclasses import dataclass, replace
from functools import cached_property

from rdkit import Chem
from rdkit.rdBase import BlockLogs

Option = tuple[str, ...]
H: Option = ()


class MarkushError(ValueError):
    """Raised for an invalid Markush structure."""


@dataclass(frozen=True)
class RGroup:
    atom: int
    options: tuple[Option, ...]
    label: int = 0

    def choices(self) -> list[tuple[int, Option]]:
        return [(self.atom, o) for o in self.options]


@dataclass(frozen=True)
class PositionVariation:
    atoms: tuple[int, ...]
    options: tuple[Option, ...]
    label: int = 0

    def choices(self) -> list[tuple[int, Option]]:
        return [(a, o) for o in self.options for a in self.atoms]


Site = RGroup | PositionVariation


def canonical(mol: Chem.Mol) -> str:
    """Canonical isomeric SMILES, the identity used everywhere in this package."""
    return Chem.MolToSmiles(mol)


def _bond_valence(bt: Chem.BondType) -> int:
    v = {Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}
    if bt not in v:
        raise MarkushError(f"unsupported attachment bond type {bt}")
    return v[bt]


def _parse_fragment(smi: str) -> tuple[Chem.Mol, int, Chem.BondType]:
    frag = Chem.MolFromSmiles(smi)
    if frag is None:
        raise MarkushError(f"cannot parse fragment {smi!r}")
    dummies = [a for a in frag.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 1 or dummies[0].GetDegree() != 1:
        raise MarkushError(f"fragment {smi!r} needs exactly one '*' with one bond")
    d = dummies[0]
    bt = d.GetBonds()[0].GetBondType()
    _bond_valence(bt)
    return frag, d.GetIdx(), bt


def assemble(core: Chem.Mol, choices: list[tuple[int, Option]]) -> Chem.Mol:
    """Attach the chosen options to ``core`` and return a sanitized molecule.

    Uses ``Chem.molzip`` so stereochemistry inside fragments is preserved.
    """
    rw = Chem.RWMol(core)
    frags = []
    k = 0
    for atom_idx, option in choices:
        for smi in option:
            k += 1
            frag, d_idx, bt = _parse_fragment(smi)
            frag = Chem.RWMol(frag)
            frag.GetAtomWithIdx(d_idx).SetAtomMapNum(k)
            frags.append(frag)
            anchor = rw.GetAtomWithIdx(atom_idx)
            anchor.SetNumExplicitHs(max(0, anchor.GetNumExplicitHs() - _bond_valence(bt)))
            new = Chem.Atom(0)
            new.SetAtomMapNum(k)
            rw.AddBond(atom_idx, rw.AddAtom(new), bt)
    mol = rw.GetMol()
    for f in frags:
        mol = Chem.CombineMols(mol, f)
    if frags:
        mol = Chem.molzip(mol)
    mol = Chem.Mol(mol)
    Chem.SanitizeMol(mol)
    return mol


class Markush:
    """A core molecule plus independent variable sites."""

    def __init__(self, core: Chem.Mol, sites=()):
        self.core = Chem.Mol(core)
        sites = list(sites)
        # number labels R1..Rn in order if not given
        self.sites: tuple[Site, ...] = tuple(
            s if s.label else replace(s, label=i + 1)
            for i, s in enumerate(sites)
        )
        self.validate()

    # ---------- checks ----------
    def problems(self) -> list[str]:
        """Bookkeeping problems; an empty list means the definition is consistent."""
        out = []
        n = self.core.GetNumAtoms()
        used: dict[int, int] = {}
        for s in self.sites:
            atoms = (s.atom,) if isinstance(s, RGroup) else s.atoms
            if not s.options:
                out.append(f"R{s.label}: no options")
            if len(set(s.options)) != len(s.options):
                out.append(f"R{s.label}: duplicate options")
            if isinstance(s, PositionVariation):
                if len(atoms) < 1 or len(set(atoms)) != len(atoms):
                    out.append(f"R{s.label}: position atoms must be distinct and non-empty")
                if H in s.options:
                    out.append(f"R{s.label}: position variation cannot have an H option")
            for a in atoms:
                if not 0 <= a < n:
                    out.append(f"R{s.label}: atom {a} not in core (0..{n - 1})")
                elif a in used:
                    out.append(f"R{s.label}: atom {a} already used by R{used[a]}")
                else:
                    used[a] = s.label
            for o in s.options:
                for smi in o:
                    try:
                        _parse_fragment(smi)
                    except MarkushError as e:
                        out.append(f"R{s.label}: {e}")
        return out

    def validate(self, chemistry: bool = False) -> None:
        """Raise MarkushError on bookkeeping problems; with ``chemistry=True``
        also build every member and require it to sanitize."""
        p = self.problems()
        if p:
            raise MarkushError("; ".join(p))
        if chemistry:
            self.enumerate()

    # ---------- the set it describes ----------
    def count(self) -> int:
        """Number of site combinations (an upper bound on distinct molecules,
        reached unless core symmetry makes two combinations identical)."""
        c = 1
        for s in self.sites:
            c *= len(s.choices())
        return c

    def enumerate(self) -> list[Chem.Mol]:
        """All distinct member molecules (deduplicated by canonical SMILES)."""
        seen: dict[str, Chem.Mol] = {}
        _quiet = BlockLogs()  # noqa: F841 - RDKit errors are re-raised below
        for combo in itertools.product(*(s.choices() for s in self.sites)):
            try:
                mol = assemble(self.core, list(combo))
            except Exception as e:  # noqa: BLE001 - surface as MarkushError
                raise MarkushError(f"invalid member for choices {combo}: {e}") from e
            seen.setdefault(canonical(mol), mol)
        return list(seen.values())

    @cached_property
    def _members(self) -> frozenset[str]:
        return frozenset(canonical(m) for m in self.enumerate())

    def smiles(self) -> list[str]:
        """Sorted canonical SMILES of all members."""
        return sorted(self._members)

    def covers(self, mol: Chem.Mol | str) -> bool:
        if isinstance(mol, str):
            mol = Chem.MolFromSmiles(mol)
        return canonical(Chem.RemoveHs(mol)) in self._members

    def __len__(self) -> int:
        return len(self._members)

    # ---------- export / description (see export.py, describe.py) ----------
    def to_dict(self) -> dict:
        from .export import to_dict
        return to_dict(self)

    @classmethod
    def from_dict(cls, d: dict) -> Markush:
        from .export import from_dict
        return from_dict(d)

    def to_json(self, **kw) -> str:
        from .export import to_json
        return to_json(self, **kw)

    @classmethod
    def from_json(cls, s: str) -> Markush:
        from .export import from_json
        return from_json(s)

    def to_mol(self, labels: bool = False) -> Chem.Mol:
        from .export import to_mol
        return to_mol(self, labels=labels)

    def to_molblock(self) -> str:
        from .export import to_molblock
        return to_molblock(self)

    def to_svg(self, width: int = 420, height: int = 360) -> str:
        from .export import to_svg
        return to_svg(self, width, height)

    def legend(self) -> str:
        """One-line description of the variable sites."""
        from .describe import legend
        return legend(self)

    def core_smiles(self, marked: bool = True) -> str:
        """Core SMILES (fixed substituents included). With ``marked`` the
        variable core atoms carry their 1-based core index as atom map number,
        matching the numbers used in :meth:`legend`."""
        from .describe import core_smiles
        return core_smiles(self, marked)

    def __str__(self) -> str:
        from .describe import describe
        return describe(self)

    def __repr__(self) -> str:
        return (f"Markush(core={canonical(self.core)!r}, sites={len(self.sites)}, "
                f"members={len(self)})")

