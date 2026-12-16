"""Build AA→CG mappings + CG topologies for the Polyply Martini 3 library polymers
in the benchmark set (PMMA-20, PS-20), plus a cold-start PVP-20.

Polyply ships these models at bead level only (``polyply/data/martini3/
{PMMA,PS}.martini3.ff``: bead names, types, bonds, angles) with no atom-level
mapping, so the heavy-atom → bead table below is derived from the chemistry and
the CHARMM-GUI atom names (inspected 2026-12-15):

PMMA (residues MMAR/MMAS)
    C1 backbone CH2 · C2 quaternary C · C5 alpha-CH3 · C3 carbonyl C ·
    O1 carbonyl O · O2 ester O · C4 methoxy CH3; C2(i)–C1(i+1) joins monomers.
    VNL (SC3)  = C1, C2, C5        (vinyl backbone)
    EST (SN4a) = C3, O1, O2, C4    (methyl ester)

PS (residues STYRR/STYRS)
    C1 backbone CH2 · C2 backbone CH · C3 ipso · C4/C8 ortho · C5/C7 meta ·
    C6 para; C2(i)–C1(i+1) joins monomers.
    R1 (TC5) = C3, C4   R2 (TC5) = C5, C6   R3 (TC5) = C7, C8   B (TC3) = C1, C2

PVP (residues VIPS/VIPR) — cold start, no library model
    C1 backbone CH2 · C2 backbone CH · N1 lactam N · C3 carbonyl C · O1 carbonyl O ·
    C4/C5/C6 ring CH2. Ring N1-C3-C4-C5-C6-N1; C2(i)-C1(i+1) joins monomers.
    B (TC3) = C1, C2   AM (SP3a) = N1, C3, O1   AL (SC3) = C4, C5, C6
    Bead types by analogy (tertiary amide as a polar acceptor, ring CH2s as SC3);
    bond b0/kb are scorer group tags. Angles are derived from the bonds.

Link direction. Polyply's residue order need not match CHARMM-GUI's, so each
polymer's inter-monomer terms run in the direction the AA trajectory supports.
PS: Polyply bonds B to the *next* residue's R1 (b0 0.27 nm). With B = the
monomer's own CH2+CH, B(i)–R1(i+1) projects to 0.42 nm but B(i)–R1(i−1) (the ring
on the CH that this CH2 bonds to) to ~0.33 nm, so PS links run to i−1 (equivalent
to B = CH(i)+CH2(i+1) with Polyply's direction, without the 1-heavy end bead that
choice leaves). This is an inference from the trajectory, not from a published
atom-level mapping: Polyply's PS model is the provisional M2-derived one.

Hydrogens follow their heavy atom by CHARMM name (H41 → C4); any H without a
match (chain-end caps) goes to the nearest heavy atom in the reference frame.

Outputs (per polymer, next to its AA data):
    reference/<poly>/<NAME>20_mapping.json   canonical, atom-index keyed (1-based),
                                             with the AA heavy-atom bonds inferred
                                             from the trajectory (connected-bead rule)
    reference/<poly>/<NAME>20.itp            Polyply bonded terms, tiled; PS ring
                                             written as its FLEXIBLE bonds so the
                                             scorer sees them
Usage:
    python scripts/build_library_polymer_mapping.py            # both
    python scripts/build_library_polymer_mapping.py pmma
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import MDAnalysis as mda
import numpy as np

REPO = Path(__file__).resolve().parents[1]
N_MON = 20
_MASS = {"C": 12.011, "H": 1.008, "O": 15.999, "N": 14.007, "S": 32.06}

# smiles: the hydrogen-capped repeat unit, so its heavy atoms are exactly one monomer's
# bead spec: (name, type, cg_mass, heavy atom names, comment)
# bonds/angles: tuples of (bead name, monomer offset); offset counts in the link
# direction ``step`` (+1 = next residue, -1 = previous residue in the AA file).
POLYMERS = {
    "pmma": dict(
        name="PMMA20", resname="PMMA", step=+1,
        smiles="CC(C)C(=O)OC",
        source="polyply/data/martini3/PMMA.martini3.ff",
        beads=[("VNL", "SC3", 54.0, ["C1", "C2", "C5"], "vinyl backbone CH2-C(CH3)"),
               ("EST", "SN4a", 72.0, ["C3", "O1", "O2", "C4"], "methyl ester C(=O)OCH3")],
        bonds=[(("VNL", 0), ("EST", 0), 1, 0.352, 9000),
               (("VNL", 0), ("VNL", 1), 1, 0.315, 4000)],
        angles=[(("VNL", 0), ("VNL", 1), ("VNL", 2), 2, 115, 35),
                (("EST", 0), ("VNL", 0), ("VNL", 1), 2, 70, 20)],
    ),
    "ps": dict(
        name="PS20", resname="PS", step=-1,
        smiles="CCc1ccccc1",
        source="polyply/data/martini3/PS.martini3.ff",
        beads=[("R1", "TC5", 45.0, ["C3", "C4"], "ring ipso + ortho"),
               ("R2", "TC5", 45.0, ["C5", "C6"], "ring meta + para"),
               ("R3", "TC5", 45.0, ["C7", "C8"], "ring meta' + ortho'"),
               ("B", "TC3", 45.0, ["C1", "C2"], "backbone CH2-CH")],
        bonds=[(("R1", 0), ("B", 0), 1, 0.27, 8000),
               (("R1", 0), ("R2", 0), 1, 0.29, 10000),   # ring: FLEXIBLE variant
               (("R2", 0), ("R3", 0), 1, 0.29, 10000),
               (("R3", 0), ("R1", 0), 1, 0.29, 10000),
               (("B", 0), ("R1", 1), 1, 0.27, 8000)],
        angles=[(("B", 0), ("R1", 0), ("R2", 0), 1, 136, 100),
                (("B", 0), ("R1", 0), ("R3", 0), 1, 136, 100),
                (("B", 0), ("R1", 1), ("R2", 1), 1, 136, 100),
                (("B", 0), ("R1", 1), ("R3", 1), 1, 136, 100),
                (("R1", 0), ("B", 0), ("R1", 1), 1, 120, 25),
                (("B", 0), ("R1", 1), ("B", 1), 1, 52, 550)],
    ),
    # PVP has no Polyply library model: this is a cold start from chemistry, and
    # the bond b0/kb below are group tags for the scorer, not fitted parameters.
    # Lactam ring N1-C3(=O1)-C4-C5-C6-N1 on backbone C2; C1 is the backbone CH2.
    "pvp": dict(
        name="PVP20", resname="PVP", step=+1,
        smiles="CCN1CCCC1=O",
        source="cold start (no Polyply PVP model); bead types by analogy, see docstring",
        beads=[("B", "TC3", 27.0, ["C1", "C2"], "vinyl backbone CH2-CH"),
               ("AM", "SP3a", 42.0, ["N1", "C3", "O1"], "lactam amide N-C=O"),
               ("AL", "SC3", 42.0, ["C4", "C5", "C6"], "ring CH2-CH2-CH2")],
        bonds=[(("B", 0), ("AM", 0), 1, 0.300, 1),
               (("AM", 0), ("AL", 0), 1, 0.250, 1),
               (("B", 0), ("B", 1), 1, 0.260, 1)],
        angles=[],
    ),
}


def _element(name: str) -> str:
    return name[0]


def build(key: str) -> tuple[dict, str]:
    spec = POLYMERS[key]
    gro = REPO / f"reference/{key}/{key}_no_water.gro"
    u = mda.Universe(str(gro))
    assert len(u.residues) == N_MON, f"{gro}: {len(u.residues)} residues"
    bpm = len(spec["beads"])
    heavy = u.select_atoms("not name H*")

    beads, bead_of = [], {}           # bead_of[(resid, bead name)] = bead_id
    for r, res in enumerate(u.residues, start=1):
        by_name = {a.name: a for a in res.atoms}
        members: dict[str, list] = {}
        for k, (bname, btype, cg_mass, heavy_names, comment) in enumerate(spec["beads"]):
            members[bname] = [by_name[n] for n in heavy_names]
            bead_of[(r, bname)] = (r - 1) * bpm + k + 1
        for a in res.atoms:
            if not a.name.startswith("H"):
                if not any(a in m for m in members.values()):
                    raise SystemExit(f"{key}: heavy atom {a.name} of residue {r} not in any bead")
                continue
            parent = by_name.get("C" + a.name[1]) if len(a.name) >= 2 else None
            if parent is None or np.linalg.norm(a.position - parent.position) > 1.3:
                d = np.linalg.norm(heavy.positions - a.position, axis=1)
                parent = heavy[int(np.argmin(d))]
            for m in members.values():
                if parent in m:
                    m.append(a)
                    break
            else:
                raise SystemExit(f"{key}: H {a.name} of residue {r} has a parent outside the monomer")
        for k, (bname, btype, cg_mass, heavy_names, comment) in enumerate(spec["beads"]):
            atoms = sorted(members[bname], key=lambda a: a.index)
            names = [a.name for a in atoms]
            beads.append({
                "bead_id": bead_of[(r, bname)], "bead_name": bname, "bead_type": btype,
                "cg_mass": cg_mass, "charge": 0, "aa_residue": r, "aa_resname": res.resname,
                "atom_indices": [int(a.index) + 1 for a in atoms], "atom_names": names,
                "heavy_atom_indices": [int(a.index) + 1 for a in atoms if not a.name.startswith("H")],
                "heavy_atom_count": sum(not n.startswith("H") for n in names),
                "aa_mass_sum": round(sum(_MASS[_element(n)] for n in names), 4),
                "comment": comment,
            })

    covered = sorted(i for b in beads for i in b["atom_indices"])
    assert covered == list(range(1, len(u.atoms) + 1)), f"{key}: atoms unassigned or doubled"

    mapping = {
        "molecule": spec["name"], "weighting": "mass", "n_beads": len(beads),
        "n_monomers": N_MON, "beads_per_monomer": bpm, "monomer_smiles": spec["smiles"],
        "provenance": {
            "aa_source": str(gro.relative_to(REPO)),
            "cg_template": spec["source"],
            "heavy_atom_rule": "static table (CHARMM-GUI atom names ↔ Polyply beads), "
                               "scripts/build_library_polymer_mapping.py",
            "hydrogen_rule": "CHARMM name (Hnk → Cn), else nearest heavy atom in the reference frame",
            "link_direction": f"inter-monomer terms run to residue i{spec['step']:+d} in AA order",
        },
        "beads": beads,
    }

    step = spec["step"]

    def bid(r: int, bname: str, off: int) -> int | None:
        rr = r + step * off
        return bead_of.get((rr, bname))

    lines = [f"; {spec['name']} CG topology (Martini 3, Polyply library model)",
             f"; bonded terms from {spec['source']}, tiled over {N_MON} monomers",
             f"; built by scripts/build_library_polymer_mapping.py; inter-monomer terms run to "
             f"residue i{step:+d}",
             "", "[ moleculetype ]", f"{spec['name']}   1", "", "[ atoms ]",
             ";  nr  type  resnr  residue  atom  cgnr  charge  mass"]
    for b in beads:
        lines.append(f"{b['bead_id']:6d}  {b['bead_type']:<5} {b['aa_residue']:5d}  "
                     f"{spec['resname']:<7} {b['bead_name']:<5} {b['bead_id']:5d}    0.000  {b['cg_mass']:7.2f}")
    lines += ["", "[ bonds ]", ";  ai   aj  funct  b0  kb"]
    for r in range(1, N_MON + 1):
        for (a, oa), (c, oc), f, b0, kb in spec["bonds"]:
            i, j = bid(r, a, oa), bid(r, c, oc)
            if i and j:
                lines.append(f"{i:6d} {j:6d}  {f}  {b0:.3f}  {kb:g}")
    lines += ["", "[ angles ]", ";  ai   aj   ak  funct  theta0  ka"]
    for r in range(1, N_MON + 1):
        for (a, oa), (c, oc), (e, oe), f, t0, ka in spec["angles"]:
            i, j, k = bid(r, a, oa), bid(r, c, oc), bid(r, e, oe)
            if i and j and k:
                lines.append(f"{i:6d} {j:6d} {k:6d}  {f}  {t0:g}  {ka:g}")
    return mapping, "\n".join(lines) + "\n"


def main(argv: list[str]) -> None:
    sys.path.insert(0, str(REPO))
    from scripts.add_heavy_atom_bonds import add_bonds

    for key in argv or list(POLYMERS):
        mapping, itp = build(key)
        out = REPO / f"reference/{key}"
        name = POLYMERS[key]["name"]
        (out / f"{name}_mapping.json").write_text(json.dumps(mapping, indent=2) + "\n")
        add_bonds(out / f"{name}_mapping.json", out / f"{key}_no_water.gro",
                  out / f"{key}_no_water_1-200ns.xtc")
        (out / f"{name}.itp").write_text(itp)
        per = {}
        for b in mapping["beads"]:
            per.setdefault(b["bead_name"], set()).add((b["heavy_atom_count"], b["aa_mass_sum"]))
        print(f"{name}: {mapping['n_beads']} beads, {itp.count(chr(10))} itp lines; "
              f"heavy/mass per bead name: { {k: sorted(v) for k, v in per.items()} }")


if __name__ == "__main__":
    main(sys.argv[1:])
