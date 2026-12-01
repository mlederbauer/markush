import random

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolEnumerator

import markushlite as ml
from markushlite import H, Markush, MarkushError, PositionVariation, RGroup


def mols(*smis):
    return [Chem.MolFromSmiles(s) for s in smis]


def canon_set(smis):
    return {Chem.CanonSmiles(s) for s in smis}


def assert_exact_partition(result, smis):
    members = [s for m in result for s in m.smiles()]
    assert len(members) == len(set(members)), "groups overlap"
    assert set(members) == canon_set(smis), "members differ from input"


@pytest.mark.parametrize(
    "smis, n_groups",
    [
        (["Oc1ccccc1C", "Oc1cccc(C)c1", "Oc1ccc(C)cc1"], 1),                 # position variation
        (["c1ccccc1", "Fc1ccccc1", "Clc1ccccc1", "Fc1ccc(Cl)cc1"], 1),      # 2x2 R-groups
        (["CCOc1ccccc1", "CCNc1ccccc1", "CCSc1ccccc1"], 1),                 # one R-group, 3 options
        # benzene symmetry: optional CH3 + OH at one of 3 positions == these 4
        (["Oc1ccccc1C", "Oc1cccc(C)c1", "Oc1ccc(C)cc1", "Oc1ccccc1"], 1),
        (["C[C@H](O)CC", "C[C@@H](O)CC"], 2),                               # enantiomers
        (["CCO"], 1),
        (["CCO", "CCO", "OCC"], 1),                                         # duplicates merged
    ],
)
def test_groups_are_exact(smis, n_groups):
    res = ml.from_mols(mols(*smis))
    assert_exact_partition(res, smis)
    assert len(res) == n_groups


def test_unrelated_and_stereo_inputs_stay_exact():
    smis = ["C[C@H](O)c1ccccc1", "C[C@@H](O)c1ccccc1", "C[C@H](O)c1ccncc1", "CCCC", "[Na+].[Cl-]"]
    assert_exact_partition(ml.from_mols(mols(*smis)), smis)


def test_from_mol_requires_single():
    with pytest.raises(ValueError):
        ml.from_mol(mols("C[C@H](O)CC", "C[C@@H](O)CC"))
    m = ml.from_mol(mols("Oc1ccccc1Cl", "Oc1cccc(Cl)c1", "Oc1ccc(Cl)cc1"))
    assert isinstance(m.sites[0], PositionVariation)


def test_manual_markush_count_enumerate_covers():
    core = Chem.MolFromSmiles("c1ccccc1")
    m = Markush(core, [RGroup(0, (H, ("*F",), ("*Cl",))), RGroup(3, (H, ("*O",)))])
    assert m.count() == 6
    assert len(m) == 6
    assert m.covers("Oc1ccc(F)cc1") and m.covers("c1ccccc1")
    assert not m.covers("Oc1ccccc1F")


def test_symmetric_core_count_is_upper_bound():
    m = Markush(Chem.MolFromSmiles("c1ccccc1"), [PositionVariation((0, 1, 2, 3, 4, 5), (("*F",),))])
    assert m.count() == 6 and len(m) == 1


def test_json_roundtrip():
    m = ml.from_mol(mols("c1ccncc1", "Fc1ccncc1", "Clc1ccncc1"))
    m2 = Markush.from_json(m.to_json())
    assert m2.smiles() == m.smiles()


def test_position_variation_agrees_with_rdkit_enumerator():
    m = ml.from_mol(mols("Oc1ccccc1Cl", "Oc1cccc(Cl)c1", "Oc1ccc(Cl)cc1"))
    rd = {Chem.MolToSmiles(x) for x in rdMolEnumerator.Enumerate(Chem.MolFromMolBlock(m.to_molblock()))}
    assert rd == set(m.smiles())


@pytest.mark.parametrize(
    "sites, msg",
    [
        ([RGroup(9, (H, ("*F",)))], "not in core"),
        ([RGroup(0, (H, ("*F",))), RGroup(0, (H, ("*Cl",)))], "already used"),
        ([RGroup(0, (H, ("F",)))], "exactly one"),
        ([PositionVariation((0, 1), (H,))], "cannot have an H"),
        ([RGroup(0, ())], "no options"),
    ],
)
def test_problems(sites, msg):
    with pytest.raises(MarkushError, match=msg):
        Markush(Chem.MolFromSmiles("c1ccccc1"), sites)


def test_chemistry_validation_catches_bad_valence():
    m = Markush(Chem.MolFromSmiles("CC(C)(C)C"), [RGroup(1, (H, ("*F",)))])  # quaternary C + F
    with pytest.raises(MarkushError, match="invalid member"):
        m.validate(chemistry=True)


CORES = ["c1ccccc1", "c1ccncc1", "O=C1CCCN1", "c1ccc2ccccc2c1", "C1CCOC1"]
FRAGS = ["*F", "*Cl", "*C", "*O", "*OC", "*N", "*C#N", "*C(F)(F)F"]


@pytest.mark.parametrize("seed", range(25))
def test_random_roundtrip(seed):
    """Random Markush -> members -> from_mols must give back exactly those members."""
    rng = random.Random(seed)
    core = Chem.MolFromSmiles(rng.choice(CORES))
    free = [a.GetIdx() for a in core.GetAtoms() if a.GetTotalNumHs() > 0]
    rng.shuffle(free)
    sites = []
    for _ in range(rng.randint(1, 2)):
        if rng.random() < 0.5 and len(free) >= 3:
            atoms = tuple(sorted(free[:3]))
            free = free[3:]
            sites.append(PositionVariation(atoms, (( rng.choice(FRAGS),),)))
        elif free:
            opts = [H] + [(f,) for f in rng.sample(FRAGS, rng.randint(1, 3))]
            sites.append(RGroup(free.pop(), tuple(opts)))
    m = Markush(core, sites)
    smis = m.smiles()
    res = ml.from_mols(mols(*smis))
    assert_exact_partition(res, smis)


@pytest.mark.parametrize("seed", range(25, 75))
def test_random_roundtrip_more_seeds_and_sites(seed):
    """Wider sweep: up to 3 sites, larger option lists; always exact."""
    rng = random.Random(seed)
    core = Chem.MolFromSmiles(rng.choice(CORES))
    free = [a.GetIdx() for a in core.GetAtoms() if a.GetTotalNumHs() > 0]
    rng.shuffle(free)
    sites = []
    for _ in range(rng.randint(1, 3)):
        if free:
            opts = [H] + [(f,) for f in rng.sample(FRAGS, rng.randint(1, 3))]
            sites.append(RGroup(free.pop(), tuple(opts)))
    smis = Markush(core, sites).smiles()
    if len(smis) > 60:
        smis = rng.sample(smis, 60)
    res = ml.markush(smis)
    assert_exact_partition(list(res), smis)
    assert len(res) <= len(smis)
