"""Bead-type hints from fragment partitioning (simulation-free).

Martini 3 bead types are parameterized against water→octanol transfer free energies,
so a bead's chemistry can be matched to a type without running CG. For each role of
a mid-chain monomer this module

  1. maps the monomer's heavy atoms onto the stored ``monomer_smiles`` (the
     hydrogen-capped repeat unit) by graph isomorphism over the mapping's
     ``heavy_atom_bonds``, matching elements;
  2. cuts the bead's fragment out of that molecule and caps the broken bonds with
     hydrogens (as Auto-MartiniM3 does);
  3. predicts its transfer free energy from the RDKit Wildman–Crippen logP,
     ΔG = RT ln10 · logP at 300 K (kJ/mol; positive = prefers octanol = apolar);
  4. ranks the Martini 3 types of the bead's size by distance to that value.

Hydrogen-bond labels come from the *parent* molecule, not the capped fragment, so a
cut inside the monomer does not invent a donor (PVP's tertiary amide N would otherwise
become N–H), and a hydrogen that only caps the bond to the next monomer (PEO's ether
O written as –OH) does not count either:
a bead with a donor atom draws from the ``d`` types, one with only acceptors from
the ``a`` types, otherwise from the plain C/N/P types; charged beads from Q.

Reference values: Souza et al., Nat. Methods 18, 382 (2021), SI
(doi:10.1038/s41592-021-01098-3), as tabulated by Auto-MartiniM3. Crippen logP
under-estimates amide polarity (acetamide −0.51 vs −1.26 measured), so treat the
ranking as a hint for the agent, not a verdict. RDKit is optional: without it, or
when the atom names cannot be matched to the SMILES, ``type_report`` returns None.
"""

from __future__ import annotations

import math
import re

from . import repair as _repair

RT_LN10 = 0.008314 * 300.0 * math.log(10.0)    # kJ/mol per logP unit

# ΔG water→octanol, kJ/mol (Martini 3 SI). a/d share one value per level.
DG_OW: dict[str, float] = {
    "C1": 18.9, "C2": 14.8, "C3": 13.8, "C4": 13.4, "C5": 11.2, "C6": 10.1,
    "N1": 8.1, "N2": 5.6, "N3": 1.8, "N4": 2.2, "N5": 0.0, "N6": -1.1,
    "P1": -2.0, "P2": -3.8, "P3": -5.1, "P4": -7.4, "P5": -9.1, "P6": -9.2,
    "X1": 14.3, "X2": 12.7, "X3": 13.9, "X4": 8.7,
    "N1a": 10.7, "N2a": 7.8, "N3a": 3.8, "N4a": 4.3, "N5a": 2.2, "N6a": 1.0,
    "P1a": 0.2, "P2a": -1.9, "P3a": -3.5, "P4a": -5.1, "P5a": -7.0, "P6a": -7.4,
    "Q1": -10.9, "Q2": -15.1, "Q3": -17.4, "Q4": -18.8, "Q5": -23.0, "D": -26.8,
    "SC1": 14.2, "SC2": 9.9, "SC3": 9.2, "SC4": 8.4, "SC5": 6.3, "SC6": 5.3,
    "SN1": 3.6, "SN2": 2.1, "SN3": -1.8, "SN4": -0.9, "SN5": -3.6, "SN6": -4.2,
    "SP1": -5.2, "SP2": -6.9, "SP3": -7.7, "SP4": -9.8, "SP5": -11.8, "SP6": -12.0,
    "SX1": 9.4, "SX2": 7.2, "SX3": 8.0, "SX4": 4.3,
    "SN1a": 6.0, "SN2a": 3.8, "SN3a": 0.2, "SN4a": 1.1, "SN5a": -1.0, "SN6a": -2.5,
    "SP1a": -3.7, "SP2a": -5.4, "SP3a": -6.1, "SP4a": -7.8, "SP5a": -9.5, "SP6a": -9.6,
    "SQ1": -10.6, "SQ2": -14.3, "SQ3": -18.0, "SQ4": -18.2, "SQ5": -18.2, "SD": -36.4,
    "TC1": 12.0, "TC2": 7.8, "TC3": 6.7, "TC4": 6.4, "TC5": 4.5, "TC6": 3.6,
    "TN1": 2.3, "TN2": 0.3, "TN3": -3.1, "TN4": -2.9, "TN5": -4.9, "TN6": -6.1,
    "TP1": -7.2, "TP2": -8.8, "TP3": -9.8, "TP4": -12.1, "TP5": -15.2, "TP6": -14.8,
    "TX1": 7.6, "TX2": 5.2, "TX3": 5.4, "TX4": 2.7,
    "TN1a": 3.9, "TN2a": 2.3, "TN3a": -1.4, "TN4a": -1.2, "TN5a": -2.8, "TN6a": -4.1,
    "TP1a": -5.0, "TP2a": -6.8, "TP3a": -7.8, "TP4a": -9.5, "TP5a": -13.2, "TP6a": -12.7,
    "TQ1": -14.2, "TQ2": -14.5, "TQ3": -18.7, "TQ4": -16.3, "TQ5": -17.0, "TD": -36.8,
}
for _k in [k for k in DG_OW if k.endswith("a")]:
    DG_OW[_k[:-1] + "d"] = DG_OW[_k]


def size_prefix(n_heavy: int) -> str:
    """Martini 3 size by heavy-atom count: 2 → T, 3 → S, more → regular."""
    return "T" if n_heavy <= 2 else ("S" if n_heavy == 3 else "")


def is_known_type(bead_type: str) -> bool:
    return bead_type in DG_OW


def _strip_size(t: str) -> str:
    return t[1:] if t[:1] in ("S", "T") and t[1:2] in ("C", "N", "P", "X", "Q", "D") else t


def candidate_types(n_heavy: int, *, charged: bool, donor: bool, acceptor: bool,
                    halogen: bool = False) -> list[str]:
    """The Martini 3 types a fragment of this size and labelling may take."""
    pre = size_prefix(n_heavy)
    out = []
    for t in DG_OW:
        if (t[:1] in ("S", "T")) != bool(pre) or (pre and t[0] != pre):
            continue
        core = _strip_size(t)
        if charged:
            ok = core[0] in ("Q", "D")
        elif halogen:
            ok = core[0] == "X"
        elif donor:
            ok = core[0] in ("N", "P") and core.endswith("d")
        elif acceptor:
            ok = core[0] in ("N", "P") and core.endswith("a")
        else:
            ok = core[0] in ("C", "N", "P") and core[-1].isdigit()
        if ok:
            out.append(t)
    return out


def _element(name: str) -> str:
    m = re.match(r"[A-Za-z]", name)
    return m.group(0).upper() if m else "?"


def _monomer_match(state: _repair.MappingState):
    """(RDKit mol of the monomer SMILES, {AA heavy index: SMILES atom index}, mid-monomer
    beads), or None when RDKit, the SMILES or the bonds are missing or do not match."""
    smiles = state.mapping.get("monomer_smiles")
    bonds = state.mapping.get("heavy_atom_bonds")
    if not smiles or not bonds:
        return None
    try:
        import networkx as nx
        from rdkit import Chem
    except ImportError:
        return None
    from .loop import _beads_per_monomer
    n_mon, bpm = _beads_per_monomer(state)
    mid = (n_mon // 2) * bpm
    beads = [state.bead(mid + r) for r in range(1, bpm + 1)]
    heavy = {i: n for b in beads for i, n in zip(b["atom_indices"], b["atom_names"])
             if i in state.heavy_atoms}
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() != len(heavy):
        return None
    g_aa = nx.Graph()
    g_aa.add_nodes_from((i, {"el": _element(n)}) for i, n in heavy.items())
    g_aa.add_edges_from((int(a), int(b)) for a, b in bonds if a in heavy and b in heavy)
    g_sm = nx.Graph()
    g_sm.add_nodes_from((a.GetIdx(), {"el": a.GetSymbol().upper()}) for a in mol.GetAtoms())
    g_sm.add_edges_from((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds())
    gm = nx.algorithms.isomorphism.GraphMatcher(
        g_aa, g_sm, node_match=lambda x, y: x["el"] == y["el"])
    if not gm.is_isomorphic():
        return None
    # hydrogens the SMILES adds only to cap a bond to the next/previous monomer
    links = {}
    for a, b in bonds:
        for x, y in ((int(a), int(b)), (int(b), int(a))):
            if x in heavy and y not in heavy:
                links[gm.mapping[x]] = links.get(gm.mapping[x], 0) + 1
    return mol, dict(gm.mapping), beads, links


def _fragment(mol, keep: set[int]):
    """Capped fragment of ``mol`` holding atoms ``keep`` (broken bonds → hydrogens)."""
    from rdkit import Chem
    m = Chem.RWMol(mol)
    Chem.Kekulize(m, clearAromaticFlags=True)
    for a in m.GetAtoms():
        a.SetNoImplicit(False)
        a.SetNumExplicitHs(0)
    for idx in sorted((a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in keep), reverse=True):
        m.RemoveAtom(idx)
    frag = m.GetMol()
    Chem.SanitizeMol(frag)
    return frag


def type_report(state: _repair.MappingState, top_k: int = 3) -> list[dict] | None:
    """Per role of a mid-chain monomer: capped fragment SMILES, predicted ΔG_OW,
    the current type's tabulated ΔG_OW, and the ``top_k`` closest candidate types."""
    match = _monomer_match(state)
    if match is None:
        return None
    from rdkit import Chem
    from rdkit.Chem import Crippen, Lipinski
    mol, amap, beads, links = match
    # a donor needs a real H: not one that only caps the bond to the next monomer
    donors = {t[0] for t in mol.GetSubstructMatches(Lipinski.HDonorSmarts)
              if mol.GetAtomWithIdx(t[0]).GetTotalNumHs() > links.get(t[0], 0)}
    acceptors = {t[0] for t in mol.GetSubstructMatches(Lipinski.HAcceptorSmarts)}
    out = []
    for r, b in enumerate(beads, start=1):
        keep = {amap[i] for i in b["atom_indices"] if i in amap}
        frag = _fragment(mol, keep)
        dg = RT_LN10 * Crippen.MolLogP(frag)
        charged = any(mol.GetAtomWithIdx(k).GetFormalCharge() for k in keep) or bool(b.get("charge"))
        halogen = any(mol.GetAtomWithIdx(k).GetSymbol() in ("F", "Cl", "Br", "I") for k in keep)
        cands = candidate_types(len(keep), charged=charged, donor=bool(keep & donors),
                                acceptor=bool(keep & acceptors), halogen=halogen)
        cands.sort(key=lambda t: abs(DG_OW[t] - dg))
        out.append({
            "role": r, "fragment": Chem.MolToSmiles(frag), "dg_pred": dg,
            "current": b["bead_type"], "dg_current": DG_OW.get(b["bead_type"]),
            "candidates": [(t, DG_OW[t]) for t in cands[:top_k]],
        })
    return out
