#!/usr/bin/env python3
"""Verify fast-dockq scoring, DockQ compatibility, and batch results."""
import inspect
import json
import os
import subprocess
import tempfile
from pathlib import Path

import fast_dockq as dcm
from fast_dockq import DockQ as compat
from DockQ.DockQ import (
    load_PDB as py_load_PDB,
    run_on_all_native_interfaces as py_run_ifaces,
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EX = os.path.join(ROOT, "reference/DockQ/examples")
CLI = os.path.join(ROOT, "target/release/dockq-chainmap")


def assert_json_parity(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys(), (actual.keys(), expected.keys())
        for key in expected:
            assert_json_parity(actual[key], expected[key])
    elif isinstance(expected, float):
        assert abs(actual - expected) < 1e-4, (actual, expected)
    else:
        assert actual == expected, (actual, expected)


def test_compat_module():
    assert inspect.signature(compat.load_PDB) == inspect.signature(py_load_PDB)
    assert inspect.signature(compat.run_on_all_native_interfaces) == inspect.signature(py_run_ifaces)
    model, native = (os.path.join(EX, name) for name in ("1A2K_r_l_b.model.pdb", "1A2K_r_l_b.pdb"))
    inputs = [compat.load_PDB(model, []), compat.load_PDB(native)]
    oracle = [py_load_PDB(model), py_load_PDB(native)]
    for mapping in (None, {}, {"B": "A", "A": "B"}, {"A": "A", "B": "A", "C": "C"}):
        for low_memory in (True, False):
            kwargs = {} if mapping is None else {"chain_map": mapping}
            actual, total = compat.run_on_all_native_interfaces(*inputs, low_memory=low_memory, **kwargs)
            expected, reference_total = py_run_ifaces(*oracle, low_memory=low_memory, **kwargs)
            assert list(actual) == list(expected)
            assert_json_parity(actual, expected)
            assert abs(total - reference_total) < 1e-4

    for mod, nat, flags, kwargs in [
        (model, native, [], {}),
        (os.path.join(EX, "1HHO_hem.cif"), os.path.join(EX, "2HHB_hem.cif"),
         ["--small_molecule", "--mapping", ":ABEFG"], {"small_molecule": True, "mapping": ":ABEFG"}),
    ]:
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "report.json"
            subprocess.run([os.path.join(ROOT, ".venv/bin/DockQ"), mod, nat, *flags,
                            "--short", "--json", str(out)], check=True, stdout=subprocess.DEVNULL)
            report = json.loads(json.dumps(compat.score(mod, nat, **kwargs)))
            assert_json_parity(report, json.loads(out.read_text()))


def test_python_api_parity():
    print("=== Python API & Drop-in Parity ===")
    for score in (dcm.score, dcm.score_one_vs_many, dcm.score_pairs, compat.score):
        assert inspect.signature(score).parameters["search"].default == "bnb"
    # Single score: protein, multimer, capri_peptide, small_molecule
    r_1a2k = dcm.score(os.path.join(EX, "1A2K_r_l_b.model.pdb"), os.path.join(EX, "1A2K_r_l_b.pdb"))
    assert r_1a2k["best_mapping_str"] == "BAC:ABC"
    assert abs(r_1a2k["GlobalDockQ"] - 0.6526) < 0.001

    r_1exb = dcm.score(os.path.join(EX, "1EXB_r_l_b.model.pdb"), os.path.join(EX, "1EXB_r_l_b.pdb"), n_cpu=8)
    assert r_1exb["best_mapping_str"] == "BACDFHEG:ABDCEGFH"
    assert abs(r_1exb["GlobalDockQ"] - 0.852) < 0.001

    r_pep = dcm.score(
        os.path.join(EX, "6qwn-assembly1.cif.gz"),
        os.path.join(EX, "6qwn-assembly2.cif.gz"),
        capri_peptide=True,
    )
    assert r_pep["best_mapping_str"] == "AF:BG"
    assert abs(r_pep["GlobalDockQ"] - 0.872) < 0.001

    r_sm = dcm.score(
        os.path.join(EX, "1HHO_hem.cif"),
        os.path.join(EX, "2HHB_hem.cif"),
        small_molecule=True,
        mapping=":ABEFG",
    )
    assert r_sm["best_mapping_str"] == "ABDCF:ABEFG"
    assert abs(r_sm["GlobalDockQ"] - 0.658917) < 1e-4
    assert abs(r_sm["best_result"]["AE"]["LRMSD"] - 0.583311) < 1e-4
    assert abs(r_sm["best_result"]["BF"]["LRMSD"] - 28.096083) < 1e-4
    assert abs(r_sm["best_result"]["BG"]["LRMSD"] - 1.311801) < 1e-4
    print("  [PASS] score() protein / multimer / capri_peptide / small_molecule")

    # Drop-in load_PDB + run_on_all_native_interfaces
    m_py = py_load_PDB(os.path.join(EX, "1A2K_r_l_b.model.pdb"))
    n_py = py_load_PDB(os.path.join(EX, "1A2K_r_l_b.pdb"))
    py_res, py_tot = py_run_ifaces(m_py, n_py, chain_map={"A": "A", "B": "B"})

    m_rs = dcm.load_PDB(os.path.join(EX, "1A2K_r_l_b.model.pdb"))
    n_rs = dcm.load_PDB(os.path.join(EX, "1A2K_r_l_b.pdb"))
    rs_res, rs_tot = dcm.run_on_all_native_interfaces(m_rs, n_rs, chain_map={"A": "A", "B": "B"})
    assert abs(py_tot - rs_tot) < 1e-4, f"{py_tot} vs {rs_tot}"
    assert abs(py_res["AB"]["DockQ"] - rs_res[("A", "B")]["DockQ"]) < 1e-4
    print(f"  [PASS] drop-in load_PDB + run_on_all_native_interfaces (diff={abs(py_tot - rs_tot):.2e})")

    # score_one_vs_many + score_pairs + error surfacing
    models = [
        os.path.join(EX, "1A2K_r_l_b.model.pdb"),
        os.path.join(EX, "1A2K_r_l_b.pdb"),
        os.path.join(EX, "nonexistent.pdb"),
    ]
    out = dcm.score_one_vs_many(os.path.join(EX, "1A2K_r_l_b.pdb"), models, n_cpu=8)
    assert len(out) == 3
    assert out[0]["ok"] and abs(out[0]["result"]["GlobalDockQ"] - 0.6526) < 0.001
    assert out[1]["ok"] and abs(out[1]["result"]["GlobalDockQ"] - 1.0) < 1e-6
    assert (not out[2]["ok"]) and ("error" in out[2])

    pairs_out = dcm.score_pairs(
        [
            (os.path.join(EX, "1A2K_r_l_b.model.pdb"), os.path.join(EX, "1A2K_r_l_b.pdb")),
            (os.path.join(EX, "dimer_dimer.model.pdb"), os.path.join(EX, "dimer_dimer.pdb")),
        ],
        n_cpu=8,
    )
    assert all(x["ok"] for x in pairs_out)
    assert abs(pairs_out[1]["result"]["GlobalDockQ"] - 1.0) < 1e-6
    print("  [PASS] score_one_vs_many() & score_pairs() + error surfacing")

    # CLI batch subcommand test
    p = subprocess.run(
        [
            CLI,
            "batch",
            "--native",
            os.path.join(EX, "1A2K_r_l_b.pdb"),
            "--models",
            os.path.join(EX, "1A2K_r_l_b.model.pdb"),
            os.path.join(EX, "1A2K_r_l_b.pdb"),
            "--sort",
            "--format",
            "json",
            "--n_cpu",
            "8",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    j = json.loads(p.stdout)
    assert len(j) == 2 and j[0]["report"]["GlobalDockQ"] >= j[1]["report"]["GlobalDockQ"]
    print("  [PASS] CLI `dockq-chainmap batch --sort --format json`")


if __name__ == "__main__":
    test_compat_module()
    test_python_api_parity()
