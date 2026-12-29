"""Shared configuration, provenance hashes, structural landmarks, and OpenMM utilities
for the full 10-genotype human SCN8A/Nav1.6 (Q9UQD0) structural & MD conduction panel.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import re
from pathlib import Path
from typing import Any

import numpy as np

PACKAGE_DIR = Path(__file__).resolve().parent
REFERENCE_DIR = PACKAGE_DIR / "reference"
REFERENCE_FASTA = REFERENCE_DIR / "WT_full_length_reference.fasta"
OPM_8FHD = REFERENCE_DIR / "8fhd_opm_rigid.pdb"
REPLICA_PLAN_CSV = REFERENCE_DIR / "md-replica-plan.csv"
VARIANTS_CSV = REFERENCE_DIR / "variants.csv"
DEFAULT_WT_RELEASE = PACKAGE_DIR / "WT_PANEL_RELEASE.json"

CANONICAL_ACCESSION = "Q9UQD0"
CANONICAL_LENGTH = 1980
CANONICAL_SEQUENCE_SHA256 = "48b7226dc34e609ce66665fa7364fb3124108ada1effd7c7ef61ca7ca51b1974"

# Verified WT membrane & protein provenance SHA256 digests from the Nov 19-21 handoff
WT_PACKING_MANIFEST_SHA256 = "63b869b7ffcfa50d7af1611deccf31beccb71019e2d1b19933acd62e5c7de09e"
WT_TOPOLOGY_SHA256 = "150e204962a68395448bc03c62cb224a0a28a4473f368ce480ef40caed9561e3"
WT_RELAXED_COORDINATES_SHA256 = "df60ef12b5038ceb3277e86c8d83fabe03d44e80fc445ade86bff0ba2a1b9a4e"
WT_HEAVY_CIF_SHA256 = "514f2ffc24e8dd469dc7496b9b7b85591a230253f7daa9f501b2f08caf342676"
WT_ALL_ATOM_CIF_SHA256 = "31fdd1e2b4334c04949412774163eab344b3cea300f1d91b2dca2edcf937300e"

AA3_TO_1 = dict(
    zip(
        "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
        "ARNDCQEGHILKMFPSTWYV",
    )
)
AA1_TO_3 = {v: k for k, v in AA3_TO_1.items()}

WATER_RESNAMES = frozenset(("HOH", "WAT", "TIP3", "TIP3P"))
LIPID_RESNAMES = frozenset(("POP", "POPC"))
ION_RESNAMES = frozenset(("NA", "CL"))
PROTECTED_TARGET_ATOMS = frozenset(("N", "CA", "C", "O", "OXT", "CB", "H", "H1", "H2", "H3", "HA"))

# Full 10-genotype panel (Q9UQD0 canonical 1-based numbering)
PANEL_GENOTYPES: tuple[str, ...] = (
    "WT",
    "N1768D",
    "T767I",
    "R850Q",
    "N984K",
    "I1327V",
    "N1466K",
    "R1617Q",
    "N1877S",
    "R1872W",
)

MUTANT_SPECS: dict[str, dict[str, Any]] = {
    "N1768D": {
        "position": 1768,
        "wt_aa1": "N",
        "mut_aa1": "D",
        "wt_aa3": "ASN",
        "mut_aa3": "ASP",
        "delta_q": -1,
        "region": "DIV-S6 intracellular activation gate",
        "in_8fhd": True,
        "protein_with_h_cif_sha256": "06f482ba6c7b9991b23afce50128e1a89aad0d596f577c5463916165dcbf42ed",
        "key_contact_residues": (405, 408, 412, 1640, 1643, 1764, 1772),
    },
    "T767I": {
        "position": 767,
        "wt_aa1": "T",
        "mut_aa1": "I",
        "wt_aa3": "THR",
        "mut_aa3": "ILE",
        "delta_q": 0,
        "region": "DII-S1 (VSD-II / DIII-S5 interface)",
        "in_8fhd": True,
        "protein_with_h_cif_sha256": "01ab962a6afc957073547b3f4873468b2d7714a8c5d4b5aaef5f782e74888ddb",
        "key_contact_residues": (763, 771, 851, 1339, 1343),
    },
    "R850Q": {
        "position": 850,
        "wt_aa1": "R",
        "mut_aa1": "Q",
        "wt_aa3": "ARG",
        "mut_aa3": "GLN",
        "delta_q": -1,
        "region": "DII-S4 gating charge (VSD-II)",
        "in_8fhd": True,
        "protein_with_h_cif_sha256": "f28e558571ce2279b73a3dec6fd12f349e587dd9604dec83a200a5bb698f393d",
        "key_contact_residues": (763, 766, 793, 796, 824, 825, 828),
    },
    "N984K": {
        "position": 984,
        "wt_aa1": "N",
        "mut_aa1": "K",
        "wt_aa3": "ASN",
        "mut_aa3": "LYS",
        "delta_q": 1,
        "region": "DII-S6 distal end / DII-S4-S5 junction",
        "in_8fhd": True,
        "protein_with_h_cif_sha256": "161c6b0ddaf0cba7a31ea3494ac537b6fb53053d44faa22d24e06c78b04ba0c3",
        "key_contact_residues": (866, 978, 979, 988),
    },
    "I1327V": {
        "position": 1327,
        "wt_aa1": "I",
        "mut_aa1": "V",
        "wt_aa3": "ILE",
        "mut_aa3": "VAL",
        "delta_q": 0,
        "region": "DIII-S5 base (S6 gate / IFM backing)",
        "in_8fhd": True,
        "protein_with_h_cif_sha256": "078a1f3902f26590b166b3aa9ebcc0f25b86ecdd9b4b4db2b0598af0cd55b506",
        "key_contact_residues": (1320, 1323, 1331, 1459, 1463, 1755),
    },
    "N1466K": {
        "position": 1466,
        "wt_aa1": "N",
        "mut_aa1": "K",
        "wt_aa3": "ASN",
        "mut_aa3": "LYS",
        "delta_q": 1,
        "region": "DIII-S6 end / DIII-DIV inactivation linker",
        "in_8fhd": True,
        "protein_with_h_cif_sha256": "2b0b2502d03503f3b3d8b722efeef12e028c5ec6c6d685c13178e33f6114982f",
        "key_contact_residues": (1322, 1323, 1326, 1462, 1470),
    },
    "R1617Q": {
        "position": 1617,
        "wt_aa1": "R",
        "mut_aa1": "Q",
        "wt_aa3": "ARG",
        "mut_aa3": "GLN",
        "delta_q": -1,
        "region": "DIV-S4 R1 gating charge (fast-inactivation VSD-IV)",
        "in_8fhd": True,
        "protein_with_h_cif_sha256": "27db027f5b4bc06f821a02e0a1641f1c98e2c95ccd8de54e9ea9714994fad3f9",
        "key_contact_residues": (271, 272, 273, 274, 276, 1613, 1621),
    },
    "N1877S": {
        "position": 1877,
        "wt_aa1": "N",
        "mut_aa1": "S",
        "wt_aa3": "ASN",
        "mut_aa3": "SER",
        "delta_q": 0,
        "region": "CTD (DIII-DIV linker interface; unresolved in 8FHD)",
        "in_8fhd": False,
        "protein_with_h_cif_sha256": "9d73f56856fb26104735d820ba5cf1762088f62e72671251f30147961919fd59",
        "key_contact_residues": (1503, 1801, 1873),
    },
    "R1872W": {
        "position": 1872,
        "wt_aa1": "R",
        "mut_aa1": "W",
        "wt_aa3": "ARG",
        "mut_aa3": "TRP",
        "delta_q": -1,
        "region": "CTD (DIII-DIV linker interface; unresolved in 8FHD)",
        "in_8fhd": False,
        "protein_with_h_cif_sha256": "9cdfab62fb00e0645cccbbe19fe57db7f2f268fb3d479c8fe7338079e068f8a7",
        "key_contact_residues": (1499, 1500, 1502, 1868, 1876),
    },
}

# Verified structural landmarks in canonical human Nav1.6 (Q9UQD0)
DISULFIDES: frozenset[tuple[int, int]] = frozenset(
    ((281, 333), (324, 339), (906, 912), (944, 953), (1356, 1376), (1721, 1736))
)
MODELED_LINKERS: tuple[tuple[int, int], ...] = (
    (463, 537),
    (596, 622),
    (1040, 1065),
    (1090, 1171),
)
DEKA_RESIDUES: tuple[int, int, int, int] = (370, 936, 1413, 1705)  # D370, E936, K1413, A1705
IFM_RESIDUES: tuple[int, int, int] = (1479, 1480, 1481)  # I1479, F1480, M1481
# Direct heavy-atom IFM receptor pocket partners verified in WT Nav1.6 / 8FHD
IFM_POCKET_RESIDUES: tuple[int, ...] = (
    1315, 1316, 1319,  # DIII S4-S5 linker
    1467, 1470, 1471, 1474,  # DIII-S6 distal / linker entry
    1646, 1649, 1650, 1653, 1654,  # DIV S4-S5 linker
    1759, 1763,  # DIV-S6
)
# CTD <-> DIII-DIV inactivation linker interface residues (around R1872 / N1877)
CTD_LINKER_INTERFACE_CTD: tuple[int, ...] = (1868, 1872, 1873, 1876, 1877)
CTD_LINKER_INTERFACE_D3D4: tuple[int, ...] = (1497, 1498, 1499, 1500, 1501, 1502, 1503, 1504)

# Intracellular S6 activation-gate helix rings (1-based)
S6_GATE_RESIDUES: dict[str, tuple[int, int]] = {
    "DI_S6": (388, 412),
    "DII_S6": (956, 984),
    "DIII_S6": (1439, 1466),
    "DIV_S6": (1743, 1770),
}
# Hydrophobic activation-gate constriction ring (facing pore lumen at z ~ -16 to -8 A)
S6_CONSTRICTION_RING: tuple[int, int, int, int] = (409, 976, 1463, 1765)  # DI, DII, DIII, DIV S6 lower constriction
CTD_RANGE: tuple[int, int] = (1778, 1980)

# Approximate Bondi / CHARMM van der Waals radii (Angstrom) for pore clearance profiles
VDW_RADII_A: dict[str, float] = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "NA": 1.36,
    "CL": 1.75,
}

# Faraday constant in kJ / (mol * V) for exact OpenMM electric field conversion:
# F_z [kJ/(mol*nm)] = q [e] * FARADAY_KJ_MOL_V * (V_mV / 1000) / L_z [nm]
FARADAY_KJ_MOL_V = 96.48533212


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def atomic_json(path: Path, payload: Any) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def minimum_image(delta: np.ndarray, lengths: np.ndarray) -> np.ndarray:
    return delta - np.rint(delta / lengths) * lengths


def wrap(xyz: np.ndarray, lengths: np.ndarray) -> np.ndarray:
    wrapped = np.mod(xyz, lengths)
    return np.where(wrapped >= lengths, 0.0, wrapped)


def kabsch_transform(mobile: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Return (R, t, rmsd) minimizing ||mobile @ R + t - reference||."""
    mc = mobile.mean(axis=0)
    rc = reference.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - mc).T @ (reference - rc))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rot = u @ vt
    trans = rc - mc @ rot
    diff = (mobile @ rot + trans) - reference
    rmsd = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
    return rot, trans, rmsd


def alignment_rmsd(mobile: np.ndarray, reference: np.ndarray) -> float:
    return kabsch_transform(mobile, reference)[2]


def dihedrals(xyz: np.ndarray, quads: np.ndarray) -> np.ndarray:
    """Compute signed dihedral angles in radians for an (N, 4) index array."""
    p0, p1, p2, p3 = xyz[quads[:, 0]], xyz[quads[:, 1]], xyz[quads[:, 2]], xyz[quads[:, 3]]
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = b1 / np.linalg.norm(b1, axis=1, keepdims=True)
    v = b0 - np.sum(b0 * b1_norm, axis=1, keepdims=True) * b1_norm
    w = b2 - np.sum(b2 * b1_norm, axis=1, keepdims=True) * b1_norm
    x = np.sum(v * w, axis=1)
    y = np.sum(np.cross(b1_norm, v) * w, axis=1)
    return np.arctan2(y, x)


def read_reference(path: Path = REFERENCE_FASTA) -> str:
    text = Path(path).read_text(encoding="utf-8-sig")
    if sum(line.startswith(">") for line in text.splitlines()) != 1:
        raise ValueError("Reference FASTA must contain exactly one sequence")
    seq = "".join(line.strip() for line in text.splitlines() if not line.startswith(">")).upper()
    if len(seq) != CANONICAL_LENGTH or set(seq) - set(AA1_TO_3):
        raise ValueError("Reference must be the canonical 1980-residue human Q9UQD0 sequence")
    if hashlib.sha256(seq.encode("ascii")).hexdigest() != CANONICAL_SEQUENCE_SHA256:
        raise ValueError("Reference sequence SHA256 does not match frozen Q9UQD0")
    return seq


def expected_sequence(reference: str, genotype: str) -> str:
    if genotype == "WT":
        return reference
    if genotype not in MUTANT_SPECS:
        raise ValueError(f"Unsupported genotype outside SCN8A panel: {genotype}")
    match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", genotype)
    if not match:
        raise ValueError(f"Malformed variant identifier: {genotype}")
    wt_aa, pos_s, mut_aa = match.groups()
    pos = int(pos_s)
    if reference[pos - 1] != wt_aa:
        raise ValueError(f"{genotype} disagrees with canonical WT residue {reference[pos - 1]} at {pos}")
    return reference[: pos - 1] + mut_aa + reference[pos:]


def load_replica_plan(path: Path = REPLICA_PLAN_CSV) -> dict[tuple[str, int], dict[str, Any]]:
    """Load the pre-assigned unique seeds from md-replica-plan.csv."""
    plan: dict[tuple[str, int], dict[str, Any]] = {}
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            genotype = row["genotype"].strip()
            replica = int(row["replica"])
            plan[(genotype, replica)] = {
                "run_id": row["run_id"].strip(),
                "genotype": genotype,
                "replica": replica,
                "velocity_seed": int(row["velocity_seed"]),
                "equilibration_seed": int(row["equilibration_seed"]),
            }
    return plan


def sulfur_pairs(topology) -> set[tuple[int, int]]:
    return {
        tuple(sorted((int(a.residue.id), int(b.residue.id))))
        for a, b in topology.bonds()
        if a.name == "SG" and b.name == "SG"
    }


def stereo_centers(protein_chain) -> list[tuple[str, str, int, list[int]]]:
    centers = []
    for residue in protein_chain.residues():
        names = {a.name: a.index for a in residue.atoms()}
        if residue.name != "GLY" and {"CA", "N", "C", "CB"}.issubset(names):
            centers.append((str(residue.id), "CA", names["CA"], [names[n] for n in ("N", "C", "CB")]))
        if residue.name == "ILE" and {"CB", "CA", "CG1", "CG2"}.issubset(names):
            centers.append((str(residue.id), "CB", names["CB"], [names[n] for n in ("CA", "CG1", "CG2")]))
        elif residue.name == "THR" and {"CB", "CA", "OG1", "CG2"}.issubset(names):
            centers.append((str(residue.id), "CB", names["CB"], [names[n] for n in ("CA", "OG1", "CG2")]))
    return centers


def stereo_volumes(xyz: np.ndarray, centers: list[tuple[str, str, int, list[int]]], lengths: np.ndarray) -> np.ndarray:
    return np.asarray(
        [np.linalg.det(minimum_image(xyz[neighbors] - xyz[center], lengths)) for _, _, center, neighbors in centers],
        dtype=np.float64,
    )


def check_stereo(
    xyz: np.ndarray,
    centers: list[tuple[str, str, int, list[int]]],
    baseline: np.ndarray,
    lengths: np.ndarray,
) -> dict[str, Any]:
    current = stereo_volumes(xyz, centers, lengths)
    bad = np.flatnonzero((baseline * current <= 0) | (np.abs(current) < 1e-8))
    if len(bad):
        raise ValueError(f"Changed or planar protein stereocenters: {[centers[i][:2] for i in bad[:10]]}")
    return {
        "CA_centers": sum(c[1] == "CA" for c in centers),
        "Ile_Thr_CB_centers": sum(c[1] == "CB" for c in centers),
        "changed_or_planar_centers": 0,
        "minimum_absolute_signed_volume_nm3": float(np.min(np.abs(current))) if len(current) else 0.0,
    }


def get_charmm36_xmls() -> tuple[Path, Path]:
    from openmm import app

    data_dir = Path(app.__file__).parent / "data"
    return (data_dir / "charmm36_2024.xml", data_dir / "charmm36_2024/water.xml")


def create_charmm36_system(
    topology,
    *,
    nonbonded_cutoff_nm: float = 1.2,
    constraints_hbonds: bool = True,
    rigid_water: bool = True,
    hydrogen_mass_amu: float | None = None,
    remove_cm_motion: bool = True,
):
    """Create a CHARMM36 2024 PME OpenMM System with optional 4 fs HMR (3.0 amu)."""
    from openmm import app, unit

    xmls = get_charmm36_xmls()
    field = app.ForceField(*map(str, xmls))
    kwargs: dict[str, Any] = {
        "nonbondedMethod": app.PME,
        "nonbondedCutoff": nonbonded_cutoff_nm * unit.nanometer,
        "constraints": app.HBonds if constraints_hbonds else None,
        "rigidWater": rigid_water,
        "removeCMMotion": remove_cm_motion,
    }
    if hydrogen_mass_amu is not None:
        if not constraints_hbonds:
            raise ValueError("Hydrogen mass repartitioning requires constraints=app.HBonds")
        kwargs["hydrogenMass"] = float(hydrogen_mass_amu) * unit.amu
    return field.createSystem(topology, **kwargs), xmls


def add_transmembrane_electric_field(system, voltage_mv: float, box_z_nm: float, force_group: int = 25):
    """Add a constant transmembrane electric field along Z to all charged particles.

    Orientation convention (verified on 8FHD-OPM):
      +z = extracellular, -z = intracellular.
      V_m = phi_intra - phi_extra [mV].
      Negative V_m (e.g. -300 mV) yields E_z = V_m / L_z < 0, applying force
      F_z = q * E_z < 0 on Na+ (+1e), driving Na+ inward (+z -> -z).
      Potential energy U(z) = -q_e * Ez * z (evaluated on unwrapped z in OpenMM).

    Note: Use NVT (no Z-scaling barostat) when an electric field is active to avoid
    barostat work artifacts on the linear unwrapped potential.
    """
    import openmm as mm
    from openmm import unit

    if box_z_nm <= 0 or not np.isfinite(box_z_nm):
        raise ValueError(f"Invalid box_z_nm: {box_z_nm}")
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    ez_kj_mol_nm_e = FARADAY_KJ_MOL_V * (float(voltage_mv) / 1000.0) / float(box_z_nm)
    eforce = mm.CustomExternalForce("-q_e * Ez * z")
    eforce.addGlobalParameter("Ez", ez_kj_mol_nm_e)
    eforce.addPerParticleParameter("q_e")
    n_charged = 0
    for i in range(system.getNumParticles()):
        q = nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        if abs(q) > 0.0:
            eforce.addParticle(i, [q])
            n_charged += 1
    eforce.setName(f"TransmembraneElectricField_{voltage_mv:+.0f}mV")
    eforce.setForceGroup(force_group)
    system.addForce(eforce)
    return eforce, {
        "voltage_mV": float(voltage_mv),
        "box_z_nm": float(box_z_nm),
        "Ez_kJ_mol_nm_e": float(ez_kj_mol_nm_e),
        "Ez_mV_per_nm": float(voltage_mv) / float(box_z_nm),
        "charged_particles": n_charged,
        "orientation_convention": "+z extracellular, -z intracellular; negative voltage drives Na+ inward (-z)",
    }


def read_packed_model(directory: Path):
    """Read and cryptographically verify a packed membrane archive (WT or mutant)."""
    from openmm import app, unit

    directory = Path(directory)
    packing_path = directory / "packing-status.json"
    manifest = json.loads(packing_path.read_text(encoding="utf-8-sig"))
    if manifest.get("status") != "PACKED_REQUIRES_SYSTEM_VALIDATION":
        raise ValueError(f"Unexpected packing status in {packing_path}: {manifest.get('status')}")
    for name, meta in manifest["files"].items():
        if sha256(directory / name) != meta["sha256"].lower():
            raise ValueError(f"SHA256 mismatch for {directory / name}")
    cif_name = "packed-WT.cif.gz"
    if not (directory / cif_name).is_file():
        cif_candidates = [n for n in manifest["files"] if n.endswith(".cif.gz")]
        if len(cif_candidates) != 1:
            raise ValueError(f"Cannot locate packed mmCIF in {directory}")
        cif_name = cif_candidates[0]
    with gzip.open(directory / cif_name, "rt", encoding="utf-8") as handle:
        model = app.PDBxFile(handle)
    atoms = list(model.topology.atoms())
    with np.load(directory / "coordinates.npz", allow_pickle=False) as source:
        xyz = np.asarray(source["xyz_nm"], dtype=np.float64)
        box = np.asarray(source["box_nm"], dtype=np.float64)
        if not np.array_equal(source["atom_name"], [a.name for a in atoms]):
            raise ValueError("Atom names or order differ between coordinates.npz and mmCIF")
        if not np.array_equal(source["residue_index"], [a.residue.index for a in atoms]):
            raise ValueError("Residue indices differ between coordinates.npz and mmCIF")
        expected_bonds = {tuple(pair) for pair in np.sort(source["bonds"], axis=1).tolist()}
    bonds = {tuple(sorted((a.index, b.index))) for a, b in model.topology.bonds()}
    if bonds != expected_bonds:
        raise ValueError(
            f"Bond graph mismatch: {len(expected_bonds - bonds)} missing, {len(bonds - expected_bonds)} extra"
        )
    if sulfur_pairs(model.topology) != DISULFIDES:
        raise ValueError("Expected six canonical Nav1.6 disulfides were not preserved")
    view_xyz = np.asarray(model.positions.value_in_unit(unit.nanometer), dtype=np.float64)
    rounding = float(np.max(np.abs(view_xyz - xyz)))
    view_box = np.asarray(model.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer), dtype=np.float64)
    if not np.all(np.isfinite(xyz)) or rounding > 5.1e-6 or not np.allclose(box, view_box, atol=1e-5):
        raise ValueError(f"Coordinate or box readback mismatch (rounding={rounding:.3e} nm)")
    lengths = np.diag(box)
    if not np.allclose(box, np.diag(lengths), atol=1e-8) or not np.all(lengths > 2.4):
        raise ValueError("Expected orthorhombic box larger than twice the 1.2 nm cutoff")
    return model, atoms, xyz, lengths, bonds, manifest, rounding


def select_platform(requested: str = "auto", device_index: str = "0", precision: str = "mixed"):
    """Select an OpenMM Platform and property dictionary cleanly across Windows/Linux."""
    import openmm as mm

    available = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    if requested == "auto":
        for name in ("CUDA", "OpenCL", "CPU", "Reference"):
            if name in available:
                requested = name
                break
    platform = mm.Platform.getPlatformByName(requested)
    props: dict[str, str] = {}
    if requested == "CUDA":
        props = {"DeviceIndex": str(device_index), "Precision": str(precision)}
    elif requested == "OpenCL":
        props = {"DeviceIndex": str(device_index), "Precision": str(precision)}
    return platform, props, requested
