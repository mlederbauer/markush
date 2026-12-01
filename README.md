# markush

Turn a set of candidate molecules into **exact** Markush structures.

```python
import markush as ml

result = ml.markush(["Oc1ccccc1Cl", "Oc1cccc(Cl)c1", "Oc1ccc(Cl)cc1", "CCOC(=O)c1ccccc1"])
print(result)
```
```
4 inputs -> 4 unique -> 2 Markush structures (1 grouped, 1 single)

[1] Markush with 3 members
      core: Oc1cc[cH:5][cH:4][cH:3]1
      R1 = Cl  (at one of atoms 3, 4 or 5)

[2] Markush with 1 member
      core: CCOC(=O)c1ccccc1
      (single structure, no variable sites)
```

`markush()` takes SMILES strings, RDKit Mols, or a path to a `.smi` / `.sdf` file.
Bad entries (empty, unparseable, wrong type) never raise; they are listed in
`result.skipped` with a reason. Command line:

```bash
markush candidates.smi -o markush.json --svg markush.svg
```

```python
result[0].smiles()          # members, canonical SMILES
result[0].enumerate()       # ... as RDKit Mols
result.group_of("Oc1ccccc1Cl")   # which Markush holds this candidate
result.to_json()            # lossless; Markush.from_json() reads one back
result[0].to_molblock()     # V3000 for other tools (position variation as ENDPTS)
result.to_svg("out.svg")    # drawings with legend: out_1.svg, out_2.svg, ...
```

Options: `strip_salts=True` keeps the largest fragment of multi-component inputs;
`min_core_fraction` (default 0.5) requires the core to be at least that
fraction of every member's heavy atoms; `timeout` bounds each MCS call (s).

## Examples

Three chlorophenol isomers and an ester go in:

<img src="assets/in_basic.svg" width="660">

Two Markush structures come out. The chlorophenols share one core with
`R1 = Cl` at one of three positions, and the ester stays alone.

<img src="assets/ex_basic_1.svg" width="300"> <img src="assets/ex_basic_2.svg" width="300">

A longer case, from `examples/quick_demo.py`: eight candidates for
paracetamol-related LC-MS/MS peaks, where the data can't say which ring position
carries the group.

<img src="assets/in_lcms.svg" width="660">

They reduce to three Markush structures:

<img src="assets/ex_lcms_1.svg" width="300"> <img src="assets/ex_lcms_2.svg" width="300"> <img src="assets/ex_lcms_3.svg" width="300">

Going the other way, `m.enumerate()` expands a hand-built Markush
(`RGroup(0, (H, F, Cl))` x `RGroup(3, (H, OH))`) into its 6 members.

<img src="assets/ex_enum.svg" width="660">

## The guarantee

The structures in `markush(mols)` have members that, taken together, are
exactly the valid, unique input molecules: nothing missing, nothing extra,
no overlaps. Identity is RDKit canonical isomeric SMILES (so enantiomers,
isotopes and charges are distinct; tautomers are not merged).

This holds by construction. Every candidate Markush is enumerated and compared
with the input before it is accepted, and the final partition is asserted again
before returning. If nothing fits, a molecule comes back as a one-member
Markush. The heuristics only affect how *compact* the answer is.

## Reading the output

Atom numbers in the legend are 1-based core atom indices. `core` prints the
core with those numbers as atom maps on the variable atoms, and the SVG
highlights and numbers the same atoms. `R1 = H / OH (atom 1)` is an R-group on
one atom; `R1 = Cl (at one of atoms 3, 4 or 5)` is a position variation.
Common fragments are abbreviated (Me, OMe, CF3, COOH, NO2, Ph, ...).

## What is supported

Of the four Markush variation types (Barnard; ACD/Labs): substituent (s-), position (p-),
frequency (f-) and homology (h-), this package handles:

| feature | class | example |
|---|---|---|
| substituent variation | `RGroup(atom, options)` | R1 = H / F / Cl at core atom 3 |
| position variation | `PositionVariation(atoms, options)` | Cl at any of core atoms 2, 3, 4 |

An *option* is a tuple of fragment SMILES with one `*` attachment each. `()`
(exported as `ml.H`) means "nothing attached". Sites are independent, so the
members are the Cartesian product of all site choices. You can also build
Markush objects by hand:

```python
from markush import Markush, RGroup, PositionVariation, H
m = Markush(Chem.MolFromSmiles("c1ccccc1"),
            [RGroup(0, (H, ("*F",), ("*Cl",))), RGroup(3, (H, ("*O",)))])
m.count()                     # 6 combinations (upper bound; symmetry can merge some)
m.validate(chemistry=True)    # bookkeeping + every member must sanitize
m.problems()                  # list of bookkeeping problems, [] if fine
```

**Not supported yet:** frequency variation (repeat units), homology/generic
groups ("C1-6 alkyl"), atom lists (X = N or CH), nested R-groups, and
correlated choices (the model assumes independence; correlated inputs get split
into several exact Markush structures instead).

## How grouping works

1. Maximum common substructure of the group (`rdFMCS`, complete rings only,
   strict ring fusion). If that fails, the same core with acyclic side chains
   pruned is tried.
2. Every molecule is decomposed on the core (induced matches only). The
   alignments are chosen so substituents line up, trying each placement of the
   first molecule as a seed.
3. Candidate layouts are built from the decompositions: all R-groups; one
   position variation; or a mix of R-groups and position variations.
4. A layout is accepted only if its enumeration contains the group and lies
   inside the input set.
5. A greedy loop grows groups molecule by molecule. A single Markush for
   everything is tried first.

`min_core_fraction` (default 0.5) requires the core to be at least half of every
member's heavy atoms. This prevents degenerate answers such as a one-atom core
with fifteen options.

## Known limits

- Greedy grouping (plus a pairwise merge pass for up to 60 groups): always
  exact, not always the fewest structures. On 60 random libraries generated
  from a known 1-3 site Markush, 46 came back as one structure, none needed
  more than 4. Misses are mostly sets where ring symmetry collapses the product.
- Enantiomers and other stereo variants are separate structures.
- Stereocentres on the atom where a substituent attaches are not rebuilt, so
  such sets fall back to smaller groups (still exact).
- `to_molblock()` writes the core with R-labels and position-variation bonds.
  R-group member lists are only in `to_json()`, because RDKit cannot write V3000
  R-group blocks.
- Pairwise MCS runs during grouping. That's fine for tens to a few hundred
  molecules, but not for large libraries.

## Develop

```bash
pip install -e ".[test]" && pytest
```

Layout: `model.py` (data model, enumeration), `group.py` (grouping algorithm),
`prepare.py` (input cleaning), `describe.py` (text), `export.py` (JSON, V3000,
SVG), `result.py` (`markush()` entry point), `cli.py`.
