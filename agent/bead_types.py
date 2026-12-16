"""Bead-type hints from fragment partitioning (simulation-free).

Martini 3 bead types are parameterized against water→octanol transfer free energies,
so a bead's chemistry can be matched to a type without running CG. For each role of
a mid-chain monomer this module

  1. maps the monomer's heavy atoms onto the stored ``monomer_smiles`` (the
     hydrogen-capped repeat unit) by graph isomorphism over the mapping's
     ``heavy_atom_bonds``, matching elements;
  2. cuts the bead's fragment out of that molecule and caps the broken bonds with
     hydrogens (as Auto-MartiniM3 does);
  3. takes the fragment's measured log P when ``MEASURED_LOGP`` has it, else the
     RDKit Wildman–Crippen estimate, and converts it, ΔG = RT ln10 · logP at 300 K
     (kJ/mol; positive = prefers octanol = apolar);
  4. ranks the Martini 3 types of the bead's size by distance to that value.

A bead made only of aromatic ring atoms is not cut out on its own (a two-atom slice of
benzene would read as ethylene): it gets the whole ring's log P divided by the number
of beads sharing that ring, as Martini 3 types rings (benzene = 3 × TC5).

Hydrogen-bond labels come from the *parent* molecule, not the capped fragment, so a
cut inside the monomer does not invent a donor (PVP's tertiary amide N would otherwise
become N–H), and a hydrogen that only caps the bond to the next monomer (PEO's ether
O written as –OH) does not count either:
a bead with a donor atom draws from the ``d`` types, one with only acceptors from
the ``a`` types, otherwise from the plain C/N/P types; charged beads from Q.

Reference values: Souza et al., Nat. Methods 18, 382 (2021), SI
(doi:10.1038/s41592-021-01098-3), as tabulated by Auto-MartiniM3. Crippen logP
under-estimates amide polarity (acetamide −0.51 vs −1.26 measured), which is why
measured values come first; treat the ranking as a hint for the agent, not a verdict. RDKit is optional: without it, or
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

# Measured octanol/water log P for fragments our mappings produce (and common ones the
# next polymers will), keyed by RDKit canonical SMILES of the H-capped fragment. Used
# ahead of the Crippen estimate. Values as listed by PubChem (retrieved 2026-12-16)
# from Hansch, Leo & Hoekman, "Exploring QSAR: Hydrophobic, Electronic, and Steric
# Constants" (ACS, 1995) unless noted. (logP, name, PubChem CID, source)
MEASURED_LOGP: dict[str, tuple[float, str, int, str]] = {
    "CC": (+1.81, "ethane", 6324, "Hansch, Leo & Hoekman 1995"),
    "CO": (-0.77, "methanol", 887, "Hansch, Leo & Hoekman 1995"),
    "C=C": (+1.13, "ethylene", 6325, "Hansch, Leo & Hoekman 1995"),
    "C=O": (+0.35, "formaldehyde", 712, "Hansch, Leo & Hoekman 1995"),
    "CCC": (+2.36, "propane", 6334, "Hansch, Leo & Hoekman 1995"),
    "CCO": (-0.31, "ethanol", 702, "Hansch, Leo & Hoekman 1995"),
    "NC=O": (-1.51, "formamide", 713, "Hansch, Leo & Hoekman 1995"),
    "O=CO": (-0.54, "formic acid", 284, "Hansch, Leo & Hoekman 1995"),
    "CNC=O": (-0.97, "N-methylformamide", 31254, "Hansch, Leo & Hoekman 1995"),
    "COC=O": (+0.03, "methyl formate", 7865, "Hansch, Leo & Hoekman 1995"),
    "CC(N)=O": (-1.26, "acetamide", 178, "Hansch, Leo & Hoekman 1995"),
    "CCCC": (+2.89, "butane", 7843, "Hansch, Leo & Hoekman 1995"),
    "CC(C)C": (+2.76, "isobutane", 6360, "Hansch, Leo & Hoekman 1995"),
    "CC=O": (-0.34, "acetaldehyde", 177, "EPA TSCATS"),
    "CC(=O)O": (-0.17, "acetic acid", 176, "Hansch, Leo & Hoekman 1995"),
    "COC(C)=O": (+0.18, "methyl acetate", 6584, "Hansch, Leo & Hoekman 1995"),
    "CCOC=O": (+0.23, "ethyl formate", 8025, "Hansch & Leo, Log P Database"),
    "COC": (+0.10, "dimethyl ether", 8254, "Hansch, Leo & Hoekman 1995"),
    "CC(C)=O": (-0.24, "acetone", 180, "Hansch, Leo & Hoekman 1995"),
    "CN(C)C=O": (-1.01, "N,N-dimethylformamide", 6228, "Hansch, Leo & Hoekman 1995"),
    "CNC(C)=O": (-1.05, "N-methylacetamide", 6582, "Hansch, Leo & Hoekman 1995"),
    "CC(=O)N(C)C": (-0.77, "N,N-dimethylacetamide", 31374, "Hansch, Leo & Hoekman 1995"),
    "c1ccccc1": (+2.13, "benzene", 241, "Hansch, Leo & Hoekman 1995"),
    "Cc1ccccc1": (+2.73, "toluene", 1140, "Hansch, Leo & Hoekman 1995"),
    "CN": (-0.57, "methylamine", 6329, "Hansch, Leo & Hoekman 1995"),
    "CNC": (-0.38, "dimethylamine", 674, "Hansch, Leo & Hoekman 1995"),
    "CN(C)C": (+0.16, "trimethylamine", 1146, "Hansch, Leo & Hoekman 1995"),
    "CC(C)O": (+0.05, "isopropanol", 3776, "Hansch, Leo & Hoekman 1995"),
}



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


# Bead types of Polyply's Martini 3 polymer models (polyply/data/martini3/*.ff, v1.8),
# written on each model's hydrogen-capped repeat unit: (SMILES, beads as atom-index
# sets with their library type, {atom index: bonds to neighbouring monomers}). The
# test set for the cap correction; a match is the same size, class and level
# (C3, N4, P2, ...), labels ignored. PEO's SN3r and PVA's SP2r have no tabulated
# value, so they count by level.
POLYPLY_M3_LIBRARY: dict[str, tuple[str, list[tuple[set[int], str]], dict[int, int]]] = {
    "PE": ("CCCC", [({0, 1, 2, 3}, "C1")], {0: 1, 3: 1}),
    "PMA": ("CCC(=O)OC", [({0, 1}, "TC3"), ({2, 3, 4, 5}, "SN4a")], {0: 1, 1: 1}),
    "PMMA": ("CC(C)C(=O)OC", [({0, 1, 2}, "SC3"), ({3, 4, 5, 6}, "SN4a")], {0: 1, 1: 1}),
    "PS": ("CCc1ccccc1", [({0, 1}, "TC3"), ({2, 3}, "TC5"), ({4, 5}, "TC5"), ({6, 7}, "TC5")],
           {0: 1, 1: 1}),
    "PEO": ("OCC", [({0, 1, 2}, "SN3r")], {0: 1, 2: 1}),
    "PVA": ("CCO", [({0, 1, 2}, "SP2r")], {0: 1, 1: 1}),
}

# kJ/mol per hydrogen cap: a cap on carbon adds apolar surface the chain does not
# have (subtract), a cap on N/O makes an O-H or N-H the chain does not have (add
# back). Fitted against POLYPLY_M3_LIBRARY (see ``calibrate``): the mean |error|
# between hint and library type value falls from 2.0 kJ/mol (no correction) to
# 1.4 at 1.2 (1.0 without PE, whose C1 Martini 3 assigns by convention, -4.9).
CAP_CORRECTION = 1.2


def _level(t: str) -> str:
    """'SN4a' → 'SN4': size, class and level, labels dropped."""
    return re.sub(r"[adr]$", "", t)


def _score_beads(mol, keeps, links, charges, cap_correction, top_k):
    from rdkit import Chem
    from rdkit.Chem import Crippen, Lipinski
    donors = {t[0] for t in mol.GetSubstructMatches(Lipinski.HDonorSmarts)
              if mol.GetAtomWithIdx(t[0]).GetTotalNumHs() > links.get(t[0], 0)}
    acceptors = {t[0] for t in mol.GetSubstructMatches(Lipinski.HAcceptorSmarts)}
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()
             if all(mol.GetAtomWithIdx(k).GetIsAromatic() for k in r)]

    def caps(frag, atoms):
        """(caps on C, caps on N/O): H the fragment has that the chain does not."""
        c = x = 0
        for fa, k in zip(frag.GetAtoms(), sorted(atoms)):
            pa = mol.GetAtomWithIdx(k)
            n = fa.GetTotalNumHs() - (pa.GetTotalNumHs() - links.get(k, 0))
            if pa.GetSymbol() == "C":
                c += n
            elif pa.GetSymbol() in ("N", "O"):
                x += n
        return c, x

    def logp_of(atoms):
        frag = _fragment(mol, atoms)
        fsmi = Chem.MolToSmiles(frag)
        if fsmi in MEASURED_LOGP:
            lp, src = MEASURED_LOGP[fsmi][0], f"measured, {MEASURED_LOGP[fsmi][1]}"
        else:
            lp, src = Crippen.MolLogP(frag), "Crippen estimate"
        return fsmi, RT_LN10 * lp, src, caps(frag, atoms)

    out = []
    for keep, charge in zip(keeps, charges):
        ring = next((rg for rg in rings if keep <= rg), None)
        if ring is not None:
            # a slice of an aromatic ring is not a molecule of its own: give it its
            # share of the whole ring, as Martini 3 does (benzene = 3 × TC5)
            n_share = sum(1 for k in keeps if k and k <= ring)
            rsmi, rdg, rsrc, (cc, cx) = logp_of(ring)
            fsmi = Chem.MolToSmiles(_fragment(mol, keep))
            dg0 = rdg / n_share
            corr = cap_correction * (cx - cc) / n_share
            source = f"1/{n_share} of ring {rsmi}, {rsrc}"
        else:
            fsmi, dg0, source, (cc, cx) = logp_of(keep)
            corr = cap_correction * (cx - cc)
        dg = dg0 + corr
        if cap_correction and (cc or cx):
            source += f"; caps C{cc} N/O{cx} {corr:+.1f}"
        charged = any(mol.GetAtomWithIdx(k).GetFormalCharge() for k in keep) or bool(charge)
        halogen = any(mol.GetAtomWithIdx(k).GetSymbol() in ("F", "Cl", "Br", "I") for k in keep)
        cands = candidate_types(len(keep), charged=charged, donor=bool(keep & donors),
                                acceptor=bool(keep & acceptors), halogen=halogen)
        cands.sort(key=lambda t: abs(DG_OW[t] - dg))
        out.append({"fragment": fsmi, "dg_pred": dg, "source": source,
                    "candidates": [(t, DG_OW[t]) for t in cands[:top_k]]})
    return out


def calibrate(corrections, library=None):
    """For each cap correction: (top-1 matches, top-2 matches, total, mean |error| in
    kJ/mol between the hint and the library type's value) over the library beads, a
    match being the same size, class and level as Polyply's type."""
    from rdkit import Chem
    library = library or POLYPLY_M3_LIBRARY
    rows = []
    for corr in corrections:
        hit1 = hit2 = n = 0
        err = 0.0
        for smi, beads, links in library.values():
            mol = Chem.MolFromSmiles(smi)
            rep = _score_beads(mol, [b for b, _ in beads], links, [0] * len(beads), corr, 2)
            for (_, lib), x in zip(beads, rep):
                levels = [_level(t) for t, _ in x["candidates"]]
                n += 1
                hit1 += levels[:1] == [_level(lib)]
                hit2 += _level(lib) in levels
                err += abs(x["dg_pred"] - DG_OW.get(lib, DG_OW.get(lib[:-1], 0.0)))
        rows.append((corr, hit1, hit2, n, err / n))
    return rows


def type_report(state: _repair.MappingState, top_k: int = 3,
                cap_correction: float | None = None) -> list[dict] | None:
    """Per role of a mid-chain monomer: capped fragment SMILES, predicted ΔG_OW
    (with the cap correction), the current type's tabulated ΔG_OW, and the ``top_k``
    closest candidate types."""
    match = _monomer_match(state)
    if match is None:
        return None
    mol, amap, beads, links = match
    keeps = [{amap[i] for i in b["atom_indices"] if i in amap} for b in beads]
    corr = CAP_CORRECTION if cap_correction is None else cap_correction
    rep = _score_beads(mol, keeps, links, [b.get("charge") for b in beads], corr, top_k)
    return [{"role": r, **x, "current": b["bead_type"], "dg_current": DG_OW.get(b["bead_type"])}
            for r, (b, x) in enumerate(zip(beads, rep), start=1)]
