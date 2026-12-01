"""Candidates in, Markush structures out."""

import markushlite as ml

# e.g. candidates from MS/MS where the Cl position on the ring is unresolved,
# plus an unrelated candidate
result = ml.markush(["Oc1ccccc1Cl", "Oc1cccc(Cl)c1", "Oc1ccc(Cl)cc1", "CCOC(=O)c1ccccc1"])
print(result)

result.to_svg("markush.svg")  # markush_1.svg, markush_2.svg
assert ml.Markush.from_json(result[0].to_json()).smiles() == result[0].smiles()  # lossless
