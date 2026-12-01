"""Quick demo: summarise a messy candidate list as Markush structures.

Scenario: an LC-MS/MS run on paracetamol-related material gave you a list of
candidate structures. MS/MS can't tell you *where* on the ring some groups sit,
so you have several positional isomers per peak, plus unrelated hits.
"""

from rdkit import Chem
from rdkit.Chem import Draw

import markushlite as ml

candidates = {
    # peak 1: +O (hydroxylation) somewhere on the ring of acetanilide
    "peak1_a": "CC(=O)Nc1ccccc1O",
    "peak1_b": "CC(=O)Nc1cccc(O)c1",
    "peak1_c": "CC(=O)Nc1ccc(O)cc1",       # this one is paracetamol
    # peak 2: chlorinated paracetamol, Cl position unknown + N-acyl unknown
    "peak2_a": "CC(=O)Nc1ccc(O)c(Cl)c1",
    "peak2_b": "CC(=O)Nc1ccc(O)cc1Cl",
    "peak2_c": "CCC(=O)Nc1ccc(O)c(Cl)c1",
    "peak2_d": "CCC(=O)Nc1ccc(O)cc1Cl",
    # unrelated hit
    "peak3": "OC(=O)c1ccccc1O",              # salicylic acid
}

mols = [Chem.MolFromSmiles(s) for s in candidates.values()]
print(f"{len(mols)} candidate structures in\n")

# 1) molecules -> Markush structures
groups = ml.from_mols(mols)
print(f"{len(groups)} Markush structures out:\n")
for i, m in enumerate(groups, 1):
    print(f"[{i}] core {Chem.MolToSmiles(m.core)}")
    print(f"    {m.legend() or '(no variation: a single structure)'}")
    print(f"    stands for {len(m)} molecule(s): {m.smiles()}\n")

# 2) and back: expanding all groups gives exactly the input, nothing else
back = {s for m in groups for s in m.smiles()}
assert back == {Chem.CanonSmiles(s) for s in candidates.values()}
print("round trip OK: expanding the Markush structures gives exactly the input\n")

# 3) ask questions about a group
pv = groups[0]
for q in ["CC(=O)Nc1ccc(O)cc1", "CC(=O)Nc1ccc(N)cc1"]:
    print(f"is {q} one of group 1's members?  {pv.covers(q)}")

# 4) save / load (lossless) and export for other tools
pv2 = ml.Markush.from_json(pv.to_json())
assert pv2.smiles() == pv.smiles()
print("\nJSON:", pv.to_json())

# 5) pictures: the Markush structures, and group 2 expanded
img = Draw.MolsToGridImage(
    [m.to_mol() for m in groups], molsPerRow=3, subImgSize=(380, 300),
    legends=[f"[{i}] {m.legend() or 'single structure'}"[:60] for i, m in enumerate(groups, 1)],
)
img.save("markush_groups.png")
img2 = Draw.MolsToGridImage(groups[1].enumerate(), molsPerRow=4, subImgSize=(250, 200),
                            legends=groups[1].smiles())
img2.save("group2_expanded.png")
print("\nwrote markush_groups.png and group2_expanded.png")
