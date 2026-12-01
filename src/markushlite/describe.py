"""Human-readable text for a Markush structure.

Atom numbers in all text are the 1-based core atom indices; ``core_smiles()``
prints them as atom-map numbers on the variable atoms so they can be located.
"""

from __future__ import annotations

from rdkit import Chem

from .model import H, Markush, Option, PositionVariation, RGroup, assemble

# attachment-rooted fragment SMILES -> familiar abbreviation
_NAMES = {
    "C": "Me", "CC": "Et", "CCC": "nPr", "C(C)C": "iPr", "C(C)(C)C": "tBu",
    "O": "OH", "OC": "OMe", "OCC": "OEt", "N": "NH2", "NC": "NHMe", "N(C)C": "NMe2",
    "S": "SH", "SC": "SMe", "C#N": "CN", "C(F)(F)F": "CF3", "C(=O)O": "COOH",
    "C=O": "CHO", "C(C)=O": "Ac", "C(N)=O": "CONH2", "[N+](=O)[O-]": "NO2",
    "c1ccccc1": "Ph", "S(C)(=O)=O": "SO2Me",
}


def fragment_name(smi: str) -> str:
    """'*C(F)(F)F' -> 'CF3'. Unknown fragments show their attachment-rooted SMILES."""
    frag = Chem.MolFromSmiles(smi)
    dummy = next(a for a in frag.GetAtoms() if a.GetAtomicNum() == 0)
    root = dummy.GetNeighbors()[0].GetIdx()
    rooted = Chem.MolFragmentToSmiles(
        frag, atomsToUse=[a.GetIdx() for a in frag.GetAtoms() if a.GetIdx() != dummy.GetIdx()],
        rootedAtAtom=root, canonical=False)
    return _NAMES.get(rooted, rooted)


def option_name(o: Option) -> str:
    return "H" if o == H else " + ".join(fragment_name(f) for f in o)


def _join(items: list[str], word: str = "or") -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + f" {word} " + items[-1]


def _variable(m: Markush):
    return [s for s in m.sites if len(s.choices()) > 1]


def site_text(s) -> str:
    opts = " / ".join(sorted((option_name(o) for o in s.options), key=lambda n: (n != "H", n)))
    if isinstance(s, RGroup):
        return f"R{s.label} = {opts}  (atom {s.atom + 1})"
    atoms = _join([str(a + 1) for a in s.atoms])
    return f"R{s.label} = {opts}  (at one of atoms {atoms})"


def legend_lines(m: Markush) -> list[str]:
    n = len(m)
    return [f"{n} member{'s' * (n != 1)}"] + [site_text(s) for s in _variable(m)]


def legend(m: Markush) -> str:
    return "; ".join(site_text(s) for s in _variable(m))


def core_smiles(m: Markush, marked: bool = True) -> str:
    core = Chem.Mol(m.core)
    for a in core.GetAtoms():
        a.SetIntProp("_ci", a.GetIdx())
    fixed = [c for s in m.sites if len(s.choices()) == 1 for c in s.choices()]
    mol = assemble(core, fixed) if fixed else core
    var = {a for s in _variable(m) for a in ((s.atom,) if isinstance(s, RGroup) else s.atoms)}
    for a in mol.GetAtoms():
        ci = a.GetIntProp("_ci") if a.HasProp("_ci") else -1
        a.SetAtomMapNum(ci + 1 if marked and ci in var else 0)
        if a.HasProp("_ci"):
            a.ClearProp("_ci")
    return Chem.MolToSmiles(mol)


def describe(m: Markush) -> str:
    out = [f"Markush with {len(m)} member{'s' * (len(m) != 1)}", f"  core: {core_smiles(m)}"]
    out += [f"  {site_text(s)}" for s in _variable(m)]
    if not _variable(m):
        out.append("  (single structure, no variable sites)")
    return "\n".join(out)
