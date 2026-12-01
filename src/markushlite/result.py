"""The one-call entry point: ``markush(candidates)``."""

from __future__ import annotations

from pathlib import Path

from rdkit import Chem

from .group import from_mols
from .model import Markush, canonical
from .prepare import prepare, read_file


class MarkushSet(list):
    """A list of :class:`Markush` that together cover the input exactly.

    Extra attributes: ``skipped`` (unusable inputs with reasons),
    ``n_inputs`` and ``n_unique`` (distinct valid molecules).
    """

    skipped: list
    n_inputs: int
    n_unique: int

    def group_of(self, mol: Chem.Mol | str) -> Markush | None:
        """The Markush containing ``mol`` (None if it was not an input)."""
        return next((m for m in self if m.covers(mol)), None)

    def smiles(self) -> list[str]:
        return sorted(s for m in self for s in m.smiles())

    def summary(self) -> str:
        multi = sum(len(m) > 1 for m in self)
        line = (f"{self.n_inputs} input{'s' * (self.n_inputs != 1)} -> {self.n_unique} unique -> "
                f"{len(self)} Markush structure{'s' * (len(self) != 1)} "
                f"({multi} grouped, {len(self) - multi} single)")
        if self.skipped:
            line += f"; skipped {len(self.skipped)}"
        return line

    def report(self) -> str:
        out = [self.summary()]
        for i, m in enumerate(self, 1):
            out.append(f"\n[{i}] " + str(m).replace("\n", "\n    "))
        for x, why in self.skipped:
            out.append(f"\nskipped {x!r}: {why}")
        return "\n".join(out)

    __str__ = report

    def to_json(self, **kw) -> str:
        import json
        return json.dumps([m.to_dict() for m in self], **kw)

    def to_svg(self, path: str | Path) -> None:
        """Write one SVG per structure: ``path`` gets a ``_<n>`` suffix."""
        p = Path(path)
        for i, m in enumerate(self, 1):
            p.with_name(f"{p.stem}_{i}{p.suffix or '.svg'}").write_text(m.to_svg())


def markush(candidates, *, strip_salts: bool = False, min_core_fraction: float = 0.5,
            timeout: int = 10) -> MarkushSet:
    """Group candidate molecules into the fewest exact Markush structures we find.

    ``candidates``: SMILES strings and/or RDKit Mols, or a path to a ``.smi`` /
    ``.sdf`` file. Duplicates are merged; unusable entries are collected in
    ``result.skipped``. The members of the returned structures are exactly the
    valid, unique input molecules (after optional ``strip_salts``).
    """
    if isinstance(candidates, (str, Path)):
        candidates = read_file(candidates) if Path(candidates).exists() or str(candidates) == "-" else [candidates]
    candidates = list(candidates)
    mols, skipped = prepare(candidates, strip_salts=strip_salts)
    groups = from_mols(mols, min_core_fraction=min_core_fraction, timeout=timeout) if mols else []
    res = MarkushSet(sorted(groups, key=lambda m: (-len(m), canonical(m.core))))
    res.skipped, res.n_inputs = skipped, len(candidates)
    res.n_unique = len({canonical(m) for m in mols})
    return res
