"""Serialisation and drawing of a Markush structure (JSON, V3000, SVG)."""

from __future__ import annotations

import json
from html import escape

from rdkit import Chem

from .describe import legend_lines
from .model import Markush, PositionVariation, RGroup, assemble, _parse_fragment


# ---------- JSON (lossless) ----------
def to_dict(m: Markush) -> dict:
    core = Chem.Mol(m.core)
    for a in core.GetAtoms():
        a.SetAtomMapNum(a.GetIdx() + 1)
    sites = []
    for s in m.sites:
        d = {"label": s.label, "options": [list(o) for o in s.options]}
        if isinstance(s, RGroup):
            d |= {"type": "rgroup", "atom": s.atom}
        else:
            d |= {"type": "position", "atoms": list(s.atoms)}
        sites.append(d)
    return {"core": Chem.MolToSmiles(core), "sites": sites}


def from_dict(d: dict) -> Markush:
    core = Chem.MolFromSmiles(d["core"])
    order = sorted(range(core.GetNumAtoms()), key=lambda i: core.GetAtomWithIdx(i).GetAtomMapNum())
    core = Chem.RenumberAtoms(core, order)
    for a in core.GetAtoms():
        a.SetAtomMapNum(0)
    sites = []
    for s in d["sites"]:
        opts = tuple(tuple(o) for o in s["options"])
        if s["type"] == "rgroup":
            sites.append(RGroup(s["atom"], opts, s["label"]))
        else:
            sites.append(PositionVariation(tuple(s["atoms"]), opts, s["label"]))
    return Markush(core, sites)


def to_json(m: Markush, **kw) -> str:
    return json.dumps(to_dict(m), **kw)


def from_json(s: str) -> Markush:
    return from_dict(json.loads(s))


# ---------- RDKit mol / V3000 ----------
def _rlabel_atom(label: int) -> Chem.Atom:
    a = Chem.Atom(0)
    a.SetProp("atomLabel", f"R{label}")
    a.SetProp("dummyLabel", f"R{label}")
    a.SetIsotope(label)
    return a


def to_mol(m: Markush, labels: bool = False) -> Chem.Mol:
    """An RDKit molecule for drawing / V3000 export.

    Single-option sites are attached directly. Variable R-groups become dummy
    atoms labelled R<n>. A position variation becomes a V3000 position-variation
    bond (ENDPTS/ATTACH=ANY) to its fragment if it has a single one-fragment
    option (and ``labels`` is False), otherwise to a labelled R<n> dummy.
    """
    fixed = [c for s in m.sites if len(s.choices()) == 1 for c in s.choices()]
    mol = Chem.RWMol(assemble(m.core, fixed) if fixed else m.core)
    for s in m.sites:
        if len(s.choices()) == 1:
            continue
        if isinstance(s, RGroup):
            anchor_atom = mol.GetAtomWithIdx(s.atom)  # the R dummy takes one H's place
            anchor_atom.SetNumExplicitHs(max(0, anchor_atom.GetNumExplicitHs() - 1))
            mol.AddBond(s.atom, mol.AddAtom(_rlabel_atom(s.label)), Chem.BondType.SINGLE)
            continue
        anchor = mol.AddAtom(Chem.Atom(0))
        drop = None
        if not labels and len(s.options) == 1 and len(s.options[0]) == 1:
            frag, d_idx, bt = _parse_fragment(s.options[0][0])
            offset = mol.GetNumAtoms()
            mol.InsertMol(frag)
            other = offset + frag.GetAtomWithIdx(d_idx).GetNeighbors()[0].GetIdx()
            drop = offset + d_idx
        else:
            other, bt = mol.AddAtom(_rlabel_atom(s.label)), Chem.BondType.SINGLE
        mol.AddBond(anchor, other, bt)
        b = mol.GetBondBetweenAtoms(anchor, other)
        b.SetProp("_MolFileBondEndPts", "(%d %s)" % (len(s.atoms), " ".join(str(a + 1) for a in s.atoms)))
        b.SetProp("_MolFileBondAttach", "ANY")
        if drop is not None:
            mol.RemoveAtom(drop)
    out = mol.GetMol()
    out.UpdatePropertyCache(strict=False)
    Chem.SetHybridization(out)
    return out


def to_molblock(m: Markush) -> str:
    """V3000 molblock of :func:`to_mol`. R-group member lists are not written
    (RDKit cannot); use :func:`to_json` for a lossless copy."""
    return Chem.MolToV3KMolBlock(to_mol(m))


# ---------- SVG ----------
def to_svg(m: Markush, width: int = 420, height: int = 360) -> str:
    """Core drawing with R labels and the legend underneath. Core atoms that a
    position variation may use are highlighted and numbered (1-based core
    index, the same numbers the legend uses)."""
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = to_mol(m, labels=True)
    hl = sorted({a for s in m.sites if isinstance(s, PositionVariation) and len(s.choices()) > 1
                 for a in s.atoms})
    lines = legend_lines(m)
    d = rdMolDraw2D.MolDraw2DSVG(width, height + 24 * len(lines) + 8, width, height)
    d.drawOptions().addAtomIndices = False
    if hl:
        mol = Chem.Mol(mol)
        for a in hl:  # atomNote draws a small label next to the atom
            mol.GetAtomWithIdx(a).SetProp("atomNote", str(a + 1))
    d.DrawMolecule(mol, highlightAtoms=hl)
    d.FinishDrawing()
    text = "".join(
        f"<text x='{width // 2}' y='{height + 22 * (i + 1)}' text-anchor='middle' "
        f"font-family='sans-serif' font-size='15'>{escape(t)}</text>"
        for i, t in enumerate(lines)
    )
    return d.GetDrawingText().replace("</svg>", text + "</svg>")
