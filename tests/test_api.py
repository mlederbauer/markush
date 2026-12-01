import json

import pytest
from rdkit import Chem

import markushlite as ml
from markushlite.cli import main
from markushlite.describe import fragment_name

PHENOLS = ["Oc1ccccc1Cl", "Oc1cccc(Cl)c1", "Oc1ccc(Cl)cc1"]


def exact(res, smis):
    members = [s for m in res for s in m.smiles()]
    assert len(members) == len(set(members))
    assert set(members) == {Chem.CanonSmiles(s) for s in smis}


# ---------- one-call API & input handling ----------
def test_markush_from_smiles_and_mols():
    assert len(ml.markush(PHENOLS)) == 1
    assert len(ml.markush([Chem.MolFromSmiles(s) for s in PHENOLS])) == 1


def test_messy_input_is_reported_not_fatal():
    res = ml.markush(PHENOLS + ["", "  ", "bad(", None, 42, Chem.Mol(), PHENOLS[0]])
    exact(res, PHENOLS)
    assert [why for _, why in res.skipped] == [
        "empty", "empty", "cannot parse SMILES", "unparseable", "unsupported type int", "empty molecule"]
    assert res.n_unique == 3 and res.n_inputs == 10


def test_empty_and_all_bad_input():
    assert ml.markush([]) == [] and str(ml.markush([])).startswith("0 inputs")
    assert ml.markush(["bad("]) == [] and len(ml.markush(["bad("]).skipped) == 1


def test_salts_kept_by_default_and_strippable():
    assert ml.markush(["CC(=O)O.[Na+]"]).smiles() == [Chem.CanonSmiles("CC(=O)O.[Na+]")]
    assert ml.markush(["CC(=O)O.[Na+]"], strip_salts=True).smiles() == [Chem.CanonSmiles("CC(=O)O")]


def test_hydrogens_charges_isotopes_stereo_survive():
    smis = ["[2H]C(F)(F)F", "C[N+](C)(C)C", "C[C@H](F)Cl", "C[C@@H](F)Cl", "[H]C([H])([H])O"]
    exact(ml.markush(smis), smis[:4] + ["CO"])


def test_group_of_and_order_independence():
    smis = PHENOLS + ["CCCC", "Oc1ccccc1"]
    a, b = ml.markush(smis), ml.markush(smis[::-1])
    exact(a, smis)
    assert a.smiles() == b.smiles()
    assert a.group_of("CCCC").smiles() == [Chem.CanonSmiles("CCCC")]
    assert a.group_of("CCCCC") is None


def test_file_input(tmp_path):
    f = tmp_path / "c.smi"
    f.write_text("# candidates\nOc1ccccc1Cl cand1\n\nOc1cccc(Cl)c1\nOc1ccc(Cl)cc1\n")
    assert len(ml.markush(f)) == 1 and len(ml.markush(str(f))) == 1
    assert ml.markush("Oc1ccccc1Cl").n_inputs == 1  # a bare SMILES string is one candidate


def test_substituent_grid_is_exact_and_compact():
    smis = []
    for x in ("", "F", "Cl", "Br"):
        for y in ("", "C", "O", "N"):
            smis.append(f"{x}c1ccc({y})cc1" if y else f"{x}c1ccccc1")
    res = ml.markush(smis)
    exact(res, smis)
    assert len(res) <= 2


# ---------- readable output ----------
@pytest.mark.parametrize("frag, name", [
    ("*C(F)(F)F", "CF3"), ("*OC", "OMe"), ("*[N+](=O)[O-]", "NO2"), ("*c1ccccc1", "Ph"),
    ("*Cl", "Cl"), ("*CCCCC", "CCCCC"),
])
def test_fragment_names(frag, name):
    assert fragment_name(frag) == name


def test_text_output_is_readable():
    m = ml.markush(PHENOLS)[0]
    text = str(m)
    assert "3 members" in text and "Cl" in text and "*" not in text
    assert "at one of atoms" in text
    assert "[c" in m.core_smiles() and ":" not in m.core_smiles(marked=False)
    assert "R1" in m.legend()
    summary = ml.markush(PHENOLS + ["CCCC"]).summary()
    assert summary == "4 inputs -> 4 unique -> 2 Markush structures (1 grouped, 1 single)"


def test_svg_and_molblock_and_json_for_every_site_type():
    res = ml.markush(PHENOLS + ["c1ccccc1", "Fc1ccccc1", "Clc1ccccc1", "CCCC"])
    for m in res:
        assert m.to_svg().startswith("<?xml") or "<svg" in m.to_svg()
        assert "M  V30" in m.to_molblock()
        assert ml.Markush.from_json(m.to_json()).smiles() == m.smiles()
    assert len(json.loads(res.to_json())) == len(res)


def test_svg_files_written(tmp_path):
    ml.markush(PHENOLS + ["CCCC"]).to_svg(tmp_path / "out.svg")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out_1.svg", "out_2.svg"]


# ---------- CLI ----------
def test_cli(tmp_path, capsys):
    f = tmp_path / "c.smi"
    f.write_text("\n".join(PHENOLS))
    out = tmp_path / "o.json"
    assert main([str(f), "-o", str(out), "--svg", str(tmp_path / "m.svg")]) == 0
    assert "1 Markush structure" in capsys.readouterr().out
    assert len(json.loads(out.read_text())) == 1 and (tmp_path / "m_1.svg").exists()
