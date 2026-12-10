#!/usr/bin/env python3
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RS_BIN = os.path.join(ROOT, "target/release/dockq-chainmap")
PY_BIN = os.path.join(ROOT, ".venv/bin/DockQ")
REF_DIR = os.path.join(ROOT, "reference/DockQ")

CASES = [
    ("1A2K default", ["examples/1A2K_r_l_b.model.pdb", "examples/1A2K_r_l_b.pdb"]),
    ("1A2K --no_align", ["examples/1A2K_r_l_b.model.pdb", "examples/1A2K_r_l_b.pdb", "--no_align"]),
    ("dimer_dimer", ["examples/dimer_dimer.model.pdb", "examples/dimer_dimer.pdb"]),
    ("model/native --allowed_mismatches 1", ["examples/model.pdb", "examples/native.pdb", "--allowed_mismatches", "1"]),
    ("1EXB full 8-chain (576 combos)", ["examples/1EXB_r_l_b.model.pdb", "examples/1EXB_r_l_b.pdb"]),
    ("1EXB --mapping AB*:BA*", ["examples/1EXB_r_l_b.model.pdb", "examples/1EXB_r_l_b.pdb", "--mapping", "AB*:BA*"]),
    ("1EXB --mapping :ABC", ["examples/1EXB_r_l_b.model.pdb", "examples/1EXB_r_l_b.pdb", "--mapping", ":ABC"]),
    ("1EXB --mapping ABCDEFGH:BADCFEHG", ["examples/1EXB_r_l_b.model.pdb", "examples/1EXB_r_l_b.pdb", "--mapping", "ABCDEFGH:BADCFEHG"]),
    ("1EXB PDB --mapping DH:AE", ["examples/1EXB_r_l_b.model.pdb", "examples/1EXB_r_l_b.pdb", "--mapping", "DH:AE"]),
    ("1EXB mmCIF.gz --mapping DH:AE", ["examples/1EXB_r_l_b.model.pdb", "examples/1EXB.cif.gz", "--mapping", "DH:AE"]),
    ("6qwn mmCIF.gz --capri_peptide", ["examples/6qwn-assembly1.cif.gz", "examples/6qwn-assembly2.cif.gz", "--capri_peptide"]),
]

TOL = 1e-4  # f32 vs f64 SVD tolerance (actual diff ~5e-6)
max_diff_overall = 0.0

for name, args in CASES:
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as fpy, \
         tempfile.NamedTemporaryFile(suffix=".json", delete=False) as frs:
        py_json_path, rs_json_path = fpy.name, frs.name

    try:
        subprocess.run([PY_BIN, *args, "--short", "--json", py_json_path], cwd=REF_DIR, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
        subprocess.run([RS_BIN, *args, "--short", "--json", rs_json_path], cwd=REF_DIR, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

        with open(py_json_path) as f:
            py_data = json.load(f)
        with open(rs_json_path) as f:
            rs_data = json.load(f)

        assert py_data["best_mapping_str"] == rs_data["best_mapping_str"], \
            f"{name}: mapping mismatch {py_data['best_mapping_str']} vs {rs_data['best_mapping_str']}"

        gd_diff = abs(py_data["GlobalDockQ"] - rs_data["GlobalDockQ"])
        max_diff_overall = max(max_diff_overall, gd_diff)
        assert gd_diff < TOL, f"{name}: GlobalDockQ diff {gd_diff}"

        py_ifaces = list(py_data["best_result"].items())
        rs_ifaces = rs_data["interfaces"]
        assert len(py_ifaces) == len(rs_ifaces), f"{name}: interface count mismatch"

        case_max = gd_diff
        for (nat_pair, py_r), rs_r in zip(py_ifaces, rs_ifaces):
            assert nat_pair == rs_r["native_chain1"] + rs_r["native_chain2"], \
                f"{name}: native pair order mismatch"
            assert py_r["chain1"] == rs_r["model_chain1"] and py_r["chain2"] == rs_r["model_chain2"], \
                f"{name}: model pair mismatch"
            for int_key in ("clashes", "nat_correct", "nat_total", "nonnat_count", "model_total", "len1", "len2"):
                assert py_r[int_key] == rs_r[int_key], f"{name} {nat_pair}: {int_key} {py_r[int_key]} != {rs_r[int_key]}"
            for flt_key in ("DockQ", "iRMSD", "LRMSD", "fnat", "fnonnat", "F1"):
                d = abs(py_r[flt_key] - rs_r[flt_key])
                case_max = max(case_max, d)
                max_diff_overall = max(max_diff_overall, d)
                assert d < TOL, f"{name} {nat_pair}: {flt_key} diff {d} ({py_r[flt_key]} vs {rs_r[flt_key]})"

        print(f"[PASS] {name:38s} | mapping={rs_data['best_mapping_str']:18s} | ifaces={len(rs_ifaces):2d} | max_diff={case_max:.2e}")
    finally:
        os.unlink(py_json_path)
        os.unlink(rs_json_path)

print(f"\nALL {len(CASES)} CASES PASSED! Overall max float diff vs official DockQ v2: {max_diff_overall:.2e}")
