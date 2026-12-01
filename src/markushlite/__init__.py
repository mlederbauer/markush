"""markushlite: group molecules into exact Markush structures, and enumerate them back.

    import markushlite as ml
    result = ml.markush(["Oc1ccccc1Cl", "Oc1cccc(Cl)c1", "Oc1ccc(Cl)cc1"])
    print(result)
"""

from .group import from_mol, from_mols
from .model import H, Markush, MarkushError, PositionVariation, RGroup, assemble, canonical
from .result import MarkushSet, markush

__all__ = [
    "H", "Markush", "MarkushError", "MarkushSet", "PositionVariation", "RGroup",
    "assemble", "canonical", "from_mol", "from_mols", "markush",
]
__version__ = "0.2.0"
