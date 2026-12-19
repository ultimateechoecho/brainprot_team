#!/usr/bin/env python3
"""Prepare and run a clean three-structure MaSIF Phase 2 pilot.
Uses the existing team's Pipeline.py, not an approximation of MaSIF.
No Phase 1 model, existing output, or source coordinates are modified.
"""
import argparse
import csv
import hashlib
import importlib
import json
import os
from pathlib import Path
import re
import sys
from unittest.mock import MagicMock

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PHASE = REPO / "02_phase2_3_surface_and_search"
REFERENCE = PHASE / "phase2_3_export_trimmed/reference/1YCR_real.pdb"
CANDIDATE = HERE.parent / "domains/MDM4_Nterminal_23-111.pdb"
AA = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(), "ARNDCQEGHILKMFPSTWYV"))
IMAGE = "pablogainza/masif@sha256:4e1abc4914e3894e949f81bda204c35525fc3a91da3f0d71dcf91899eee16173"

def atoms(path, chain):
    rows = [l for l in Path(path).read_text().splitlines()
            if l.startswith("ATOM  ") and l[21] == chain]
    if not rows:
        raise ValueError(f"No atoms for chain {chain}: {path}")
    # Standard PDB inputs used here must not contain alternate atom positions.
    if any(l[16] not in (" ", "A") for l in rows):
        raise ValueError(f"Alternate conformations require explicit selection: {path}")
    keys = [(l[21:27], l[12:16]) for l in rows]
    if len(set(keys)) != len(keys):
        raise ValueError(f"Duplicate atom keys: {path}")
    return rows

def coords(rows):
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in rows])
    if not np.isfinite(xyz).all():
        raise ValueError("Nonfinite coordinate")
    return xyz

def write_chain(path, rows):
    path.write_text("\n".join(rows + ["TER", "END"]) + "\n")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def prepare(out):
    inputs = out / "inputs"
    inputs.mkdir(parents=True)
    jobs = [
        ("1YCRB", "B", REFERENCE, 17, 29),
        ("MDM2Crystal", "A", REFERENCE, 25, 109),
        ("MDM4Domain", "A", CANDIDATE, 23, 111),
    ]
    manifest = []
    for sid, chain, source, start, end in jobs:
        lines = atoms(source, chain)
        ca = [l for l in lines if l[12:16].strip() == "CA"]
        residues = [int(l[22:26]) for l in ca]
        if residues != list(range(start, end + 1)):
            raise ValueError(f"Unexpected residues for {sid}: {residues}")
        seq = "".join(AA[l[17:20]] for l in ca)
        if sid == "1YCRB" and seq != "ETFSDLWKLLPEN":
            raise ValueError("Unexpected p53 sequence")
        target = inputs / f"{sid}.pdb"
        write_chain(target, lines)
        assert atoms(target, chain) == lines
        manifest.append(dict(id=sid, chain=chain, file=str(target.relative_to(out)),
                             source=str(source.relative_to(REPO)), source_sha256=sha(source),
                             input_sha256=sha(target), residue_start=start, residue_end=end,
                             residue_count=len(ca), atoms=len(lines), sequence=seq))
        print(f"{sid}: {len(ca)} residues, {len(lines)} atoms, chain {chain}")
    # Ground truth only; never use this to select search centres.
    a = atoms(inputs / "MDM2Crystal.pdb", "A")
    b = atoms(inputs / "1YCRB.pdb", "B")
    d = np.linalg.norm(coords(a)[:,None,:] - coords(b)[None,:,:], axis=2)
    contact = sorted({int(l[22:26]) for l, dist in zip(a, d.min(axis=1)) if dist <= 4.5})
    (out / "native_mdm2_interface.json").write_text(json.dumps(
        dict(cutoff_angstrom=4.5, mdm2_contact_residues=contact,
             native_atom_pair_count=int((d<=4.5).sum()),
             note="Experimental heavy-atom distances; evaluation only"), indent=2)+"\n")
    (out / "input_manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    return manifest

def pipeline():
    # Match existing team's Phase 2 wrappers: mock unused Phase 1 imports only.
    for name in ["biotite", "biotite.structure", "biotite.structure.io",
                 "biotite.structure.io.pdbx", "biotite.structure.io.pdb", "esm", "esm.sdk",
                 "esm.sdk.forge", "esm.sdk.api", "esm.utils", "esm.utils.structure",
                 "esm.utils.structure.input_builder", "esm.models", "esm.models.esmfold2",
                 "esm.models.esmfold2.types"]:
        sys.modules[name] = MagicMock()
    sys.path.insert(0, str(PHASE))
    p = importlib.import_module("Pipeline")
    p.MASIF_DOCKER_IMAGE = IMAGE
    return p

def run(out, manifest, descriptors=False):
    p = pipeline()
    p.check_docker()
    report = []
    for job in manifest:
        sid, chain = job["id"], job["chain"]
        dest = out / "structures" / sid
        entry = {"id": sid, "chain": chain, "status": "started"}
        report.append(entry)
        try:
            source = out / job["file"]
            if sid == "1YCRB":
                p.validate_peptide_structure(source, [])
            protonated = p.masif_protonate(source, sid, dest, chain)
            mesh = p.masif_build_surface(protonated["protonated_pdb"], sid, dest, chain)
            feat = p.masif_compute_features(sid, dest, chain)
            patch = p.masif_extract_patches(sid, dest, chain)
            sid_chain = f"{sid}_{chain}"
            patchdir = Path(patch["feature_directory"])
            shape = np.load(patchdir / "p1_input_feat.npy", mmap_mode="r").shape
            assert mesh["n_vertices"] == feat["report"]["n_vertices"] == patch["n_vertices"] == shape[0]
            entry.update(status="phase2_pass", mesh_vertices=mesh["n_vertices"],
                         feature_shape=list(shape), surface=feat["surface_file"], features=feat["report"],
                         patches=patch["feature_directory"])
            if descriptors:
                desc = p.masif_compute_descriptors(sid, dest, chain)
                entry.update(status="phase3_descriptors_pass", descriptors=desc)
        except Exception as error:
            entry.update(status="failed", error=f"{type(error).__name__}: {error}")
            print(entry["error"], file=sys.stderr)
        finally:
            (out / "run_report.json").write_text(json.dumps(report, indent=2)+"\n")
    if any(x["status"] == "failed" for x in report):
        raise RuntimeError("At least one structure failed; check run_report.json and logs")
    if descriptors:
        evaluate(out, report)

def evaluate(out, report):
    # Same descriptor direction as the existing repository: peptide flipped,
    # protein straight. Global nearest-neighbour site search, not pose docking.
    from scipy.spatial import cKDTree
    by_id = {x["id"]: x for x in report}
    target = np.load(by_id["1YCRB"]["descriptors"]["flipped"])
    tree = cKDTree(target)
    native_peptide = coords(atoms(out/"inputs/1YCRB.pdb", "B"))
    results = []
    for sid in ("MDM2Crystal", "MDM4Domain"):
        record = by_id[sid]
        protein = np.load(record["descriptors"]["straight"])
        d, match = tree.query(protein, k=1)
        path = Path(record["patches"])
        xyz = np.column_stack([np.load(path/f"p1_{axis}.npy").reshape(-1) for axis in "XYZ"])
        if len(xyz) != len(protein):
            raise ValueError(f"Descriptor / vertex count mismatch: {sid}")
        order = np.argsort(d)
        best = int(order[0])
        row = dict(protein=sid, best_descriptor_distance=float(d[best]),
                   protein_vertex=best, peptide_vertex=int(match[best]), vertex_xyz=xyz[best].tolist())
        if sid == "MDM2Crystal":
            distance = cKDTree(native_peptide).query(xyz)[0]
            row.update(top1_distance_to_native_peptide_angstrom=float(distance[best]),
                       nearest_native_distance_top10_angstrom=float(distance[order[:10]].min()),
                       nearest_native_distance_top100_angstrom=float(distance[order[:100]].min()),
                       first_vertex_within_4_5A_rank=next((i+1 for i,k in enumerate(order) if distance[k]<=4.5),None))
        results.append(row)
    (out/"phase3_site_check.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True,help="Fresh output directory; existing dirs refused")
    parser.add_argument("--prepare-only",action="store_true")
    parser.add_argument("--descriptors",action="store_true",help="Also execute Phase 3 and report initial site retrieval")
    args=parser.parse_args()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    manifest=prepare(out)
    if not args.prepare_only:
        run(out,manifest,args.descriptors)

if __name__=="__main__":
    main()
