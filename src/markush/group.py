"""Group molecules into exact Markush structures (the algorithm).

``from_mols`` partitions the input into Markush structures such that each one
enumerates to exactly its share of the input: no extra molecules and none
missing. This holds by construction. Every candidate Markush is enumerated and
compared with the input by canonical SMILES before it is accepted. A molecule
that fits no group ends up as a one-member Markush (the molecule itself).
"""

from __future__ import annotations

from collections import Counter
from itertools import combinations

from rdkit import Chem
from rdkit.Chem import rdFMCS
from rdkit.rdBase import BlockLogs

from .model import H, Markush, Option, PositionVariation, RGroup, canonical


def from_mols(mols, *, min_core_fraction: float = 0.5, timeout: int = 10) -> list[Markush]:
    """Return Markush structures whose members, together, are exactly ``mols``.

    Duplicates (by canonical SMILES) are merged. Groups are found greedily, so
    the result is exact but not guaranteed to use the fewest structures.

    ``min_core_fraction``: the core must make up at least this fraction of the
    heavy atoms of every member, which stops degenerate answers such as a
    one-atom core with a long list of substituents. Lower it to group more
    aggressively; raise it for tighter, more "obvious" groups.
    """
    uniq: dict[str, Chem.Mol] = {}
    for m in mols:
        if m is None:
            raise ValueError("got None instead of a molecule (failed parse?)")
        m = Chem.RemoveHs(m)
        uniq.setdefault(canonical(m), m)

    remaining = list(uniq)
    results: list[Markush] = []
    if len(remaining) > 1:  # fast path: one Markush for everything
        fit = _fit(list(uniq.values()), set(remaining), timeout, min_core_fraction)
        if fit is not None and set(fit.smiles()) == set(remaining):
            return [fit]
    while remaining:
        allowed = set(remaining)
        group = {remaining[0]}
        best = Markush(uniq[remaining[0]])
        for smi in remaining[1:]:
            if smi in group:
                continue
            trial = [uniq[s] for s in remaining if s in group] + [uniq[smi]]
            fit = _fit(trial, allowed, timeout, min_core_fraction)
            if fit is not None:
                best = fit
                group = set(fit.smiles())
        results.append(best)
        remaining = [s for s in remaining if s not in group]

    results = _merge(results, uniq, timeout, min_core_fraction)

    # Final guarantee: the members are an exact, non-overlapping partition.
    members = [s for m in results for s in m.smiles()]
    assert len(members) == len(set(members)) and set(members) == set(uniq), "internal error"
    return results


def _merge(results: list[Markush], uniq: dict[str, Chem.Mol], timeout: int, min_frac: float,
           max_groups: int = 60) -> list[Markush]:
    """Greedy grouping is order dependent; try to fuse pairs of groups.

    ponytail: pairwise O(k^2) fits, skipped above ``max_groups`` groups. Use
    smarter candidate pairing (shared-core hashing) if libraries get large.
    """
    if len(results) < 2 or len(results) > max_groups:
        return results
    changed = True
    while changed:
        changed = False
        results.sort(key=len)
        for i, j in combinations(range(len(results)), 2):
            smis = set(results[i].smiles()) | set(results[j].smiles())
            fit = _fit([uniq[s] for s in smis], smis, timeout, min_frac)
            if fit is not None and set(fit.smiles()) == smis:
                results = [r for k, r in enumerate(results) if k not in (i, j)] + [fit]
                changed = True
                break
    return results


def from_mol(mols, **kw) -> Markush:
    """Like :func:`from_mols` but require a single exact Markush structure."""
    res = from_mols(mols, **kw)
    if len(res) != 1:
        raise ValueError(f"no single exact Markush; needs {len(res)} (use from_mols)")
    return res[0]


# ---------------------------------------------------------------------------


def _fit(mols, allowed: set[str], timeout: int, min_frac: float) -> Markush | None:
    """A Markush covering all ``mols`` whose members all lie in ``allowed``."""
    with BlockLogs():
        return _fit_quiet(mols, allowed, timeout, min_frac)


def _fit_quiet(mols, allowed, timeout, min_frac):
    want = {canonical(m) for m in mols}
    # most-substituted first: it fixes the core positions the others align to
    mols = sorted(mols, key=lambda m: -m.GetNumAtoms())
    mcs = rdFMCS.FindMCS(
        mols, ringMatchesRingOnly=True, completeRingsOnly=True,
        ringCompare=rdFMCS.RingCompare.StrictRingFusion, timeout=timeout,
    )
    if mcs.numAtoms == 0:
        return None
    query = Chem.MolFromSmarts(mcs.smartsString)
    m0 = mols[0]
    core = None
    for match in sorted(m0.GetSubstructMatches(query, uniquify=False, maxMatches=1000)):
        core = _core_from(m0, match)
        if core is not None:
            break
    if core is None:
        return None
    cores = [core]
    pruned = _prune_chains(core)
    if pruned is not None and pruned.GetNumAtoms() < core.GetNumAtoms():
        cores.append(pruned)

    biggest = max(m.GetNumAtoms() for m in mols)
    for core in cores:
        if core.GetNumAtoms() < min_frac * biggest:
            continue
        for sites in _layouts(core, mols):
            try:
                m = Markush(core, sites)
            except ValueError:
                continue
            if m.count() > max(1000, 10 * len(allowed)):  # cheap guard; symmetry can make count > members
                continue
            try:
                members = set(m.smiles())
            except ValueError:
                continue
            if want <= members <= allowed and all(
                core.GetNumAtoms() >= min_frac * Chem.MolFromSmiles(x).GetNumAtoms() for x in members
            ):
                return m
    return None


def _prune_chains(core: Chem.Mol) -> Chem.Mol | None:
    """Strip acyclic side chains (repeatedly drop non-ring atoms of degree <= 1)."""
    keep = set(range(core.GetNumAtoms()))
    changed = True
    while changed:
        changed = False
        for a in core.GetAtoms():
            i = a.GetIdx()
            if i in keep and not a.IsInRing():
                if sum(1 for x in a.GetNeighbors() if x.GetIdx() in keep) <= 1:
                    keep.discard(i)
                    changed = True
    if not keep:
        return None
    return _core_from(core, tuple(sorted(keep)))


def _layouts(core: Chem.Mol, mols, max_seeds: int = 24):
    """Site layouts from several alignments (one per way of placing mols[0])."""
    seen = set()
    for seed in _valid_decomps(core, mols[0])[:max_seeds]:
        decomps = _decompose_all(core, mols, seed)
        key = tuple(tuple(sorted(d.items())) for d in decomps)
        if not decomps or key in seen:
            continue
        seen.add(key)
        yield from _models(decomps)


def _valid_decomps(core: Chem.Mol, mol: Chem.Mol) -> list[dict[int, Option]]:
    """All distinct decompositions of ``mol`` on ``core`` (induced matches only)."""
    n_bonds = core.GetNumBonds()
    out = {}
    for match in mol.GetSubstructMatches(core, uniquify=False, maxMatches=1000):
        s = set(match)
        if sum(1 for b in mol.GetBonds()
               if b.GetBeginAtomIdx() in s and b.GetEndAtomIdx() in s) != n_bonds:
            continue
        d = _decompose(mol, match)
        if d is not None:
            out.setdefault(tuple(sorted(d.items())), d)
    return [out[k] for k in sorted(out, key=lambda k: tuple(p for p, _ in k))]


def _decompose_all(core: Chem.Mol, mols, seed: dict[int, Option]) -> list[dict[int, Option]]:
    """Decompose each molecule on ``core``; mols[0] uses ``seed``, the rest are
    aligned greedily to maximise shared (position, substituent) pairs."""
    used: Counter = Counter(seed.items())
    out = [seed]
    for mol in mols[1:]:
        best = None
        for d in _valid_decomps(core, mol):
            key = (-sum(used[(p, o)] for p, o in d.items()), tuple(sorted(d)))
            if best is None or key < best[0]:
                best = (key, d)
        if best is None:
            return []
        used.update(best[1].items())
        out.append(best[1])
    return out


def _decompose(mol: Chem.Mol, match: tuple[int, ...]) -> dict[int, Option] | None:
    """Map core position -> sorted tuple of substituent fragment SMILES."""
    core = set(match)
    out: dict[int, Option] = {}
    for qi, a in enumerate(match):
        frags = []
        for b in mol.GetAtomWithIdx(a).GetBonds():
            nbr = b.GetOtherAtomIdx(a)
            if nbr in core:
                continue
            side = _side_chain(mol, nbr, core)
            # the side chain must hang off the core by this single bond
            touching = sum(1 for s in side for x in mol.GetAtomWithIdx(s).GetNeighbors()
                           if x.GetIdx() in core)
            if touching != 1:
                return None
            frags.append(_fragment_smiles(mol, b.GetIdx(), nbr))
        if frags:
            out[qi] = tuple(sorted(frags))
    return out


def _side_chain(mol: Chem.Mol, start: int, core: set[int]) -> set[int]:
    seen, stack = {start}, [start]
    while stack:
        for x in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
            j = x.GetIdx()
            if j not in core and j not in seen:
                seen.add(j)
                stack.append(j)
    return seen


def _fragment_smiles(mol: Chem.Mol, bond_idx: int, side_atom: int) -> str:
    em = Chem.FragmentOnBonds(mol, [bond_idx], addDummies=True, dummyLabels=[(0, 0)])
    for atoms in Chem.GetMolFrags(em, sanitizeFrags=False):
        if side_atom in atoms:
            return Chem.MolFragmentToSmiles(em, atomsToUse=list(atoms))
    raise AssertionError("fragment not found")


def _core_from(mol: Chem.Mol, match: tuple[int, ...]) -> Chem.Mol | None:
    """Cut ``mol`` down to the matched atoms; core atom i == query atom i."""
    keep = set(match)
    rw = Chem.RWMol(mol)
    for qi, a in enumerate(match):
        atom = rw.GetAtomWithIdx(a)
        atom.SetIntProp("_q", qi)
        for b in atom.GetBonds():
            if b.GetOtherAtomIdx(a) not in keep:
                bt = b.GetBondType()
                if bt not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
                    return None
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() + int(b.GetBondTypeAsDouble()))
    rw.BeginBatchEdit()
    for i in range(rw.GetNumAtoms()):
        if i not in keep:
            rw.RemoveAtom(i)
    rw.CommitBatchEdit()
    order = sorted(range(rw.GetNumAtoms()), key=lambda i: rw.GetAtomWithIdx(i).GetIntProp("_q"))
    core = Chem.RenumberAtoms(rw.GetMol(), order)
    for a in core.GetAtoms():
        a.ClearProp("_q")
    try:
        Chem.SanitizeMol(core)
    except Exception:  # noqa: BLE001
        return None
    return core


def _models(decomps: list[dict[int, Option]]):
    """Candidate site layouts, simplest first; the caller verifies each one."""
    if not decomps:
        return
    positions = sorted(set().union(*decomps))
    values = {p: [d.get(p, H) for d in decomps] for p in positions}
    varying = [p for p in positions if len(set(values[p])) > 1]
    fixed = [RGroup(p, (values[p][0],)) for p in positions if p not in varying]

    def rgroups(ps):
        return [RGroup(p, tuple(sorted(set(values[p])))) for p in ps]

    # (a) every varying position is an independent R-group
    yield fixed + rgroups(varying)

    # (b) one substituent that moves around: position variation
    if varying and all(sum(d.get(p, H) != H for p in varying) == 1 for d in decomps):
        opts = sorted({d[p] for d in decomps for p in varying if d.get(p, H) != H})
        yield fixed + [PositionVariation(tuple(varying), tuple(opts))]

    # (c) some positions are R-groups, the rest split into position variations
    #     (positions are grouped when they ever carry the same substituent)
    max_r = len(varying) if len(varying) <= 10 else 2
    for k in range(len(varying)):
        if k > max_r:
            break
        for rset in combinations(varying, k):
            pv = [p for p in varying if p not in rset]
            comps = _components(pv, values)
            if all(sum(d.get(p, H) != H for p in comp) == 1 for comp in comps for d in decomps):
                pvs = [PositionVariation(tuple(c), tuple(sorted({values[p][i] for p in c
                       for i in range(len(decomps)) if values[p][i] != H}))) for c in comps]
                yield fixed + rgroups(rset) + pvs


def _components(ps, values):
    """Group positions that share any non-H substituent (union-find)."""
    parent = {p: p for p in ps}

    def find(p):
        while parent[p] != p:
            p = parent[p]
        return p

    seen: dict[Option, int] = {}
    for p in ps:
        for v in set(values[p]) - {H}:
            if v in seen:
                parent[find(p)] = find(seen[v])
            else:
                seen[v] = p
    groups: dict[int, list[int]] = {}
    for p in ps:
        groups.setdefault(find(p), []).append(p)
    return list(groups.values())
