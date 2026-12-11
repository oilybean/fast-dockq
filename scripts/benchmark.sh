#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RS_BIN="${ROOT_DIR}/target/release/dockq-chainmap"
PY_BIN="${ROOT_DIR}/.venv/bin/DockQ"
REF_DIR="${ROOT_DIR}/reference/DockQ"

cd "${REF_DIR}"

bench_case() {
    local label="$1"
    local rs_runs="$2"
    shift 2

    echo "=== ${label} ==="
    python3 - "${PY_BIN}" "${RS_BIN}" "${rs_runs}" "$@" <<'PY'
import subprocess, sys, time

py_bin, rs_bin, rs_runs_str, *args = sys.argv[1:]
rs_runs = int(rs_runs_str)

# Time Python DockQ (1 run + warmup? Just 2 runs, report median/min)
py_times = []
for _ in range(2):
    t0 = time.perf_counter()
    subprocess.run([py_bin, *args], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    py_times.append((time.perf_counter() - t0) * 1000.0)

# Time Rust dockq-rs (warmup + N runs)
subprocess.run([rs_bin, *args], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
rs_times = []
for _ in range(rs_runs):
    t0 = time.perf_counter()
    subprocess.run([rs_bin, *args], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    rs_times.append((time.perf_counter() - t0) * 1000.0)

py_min = min(py_times)
rs_min = min(rs_times)
rs_med = sorted(rs_times)[len(rs_times)//2]
print(f"  Python DockQ v2 : {py_min:8.2f} ms (best of 2)")
print(f"  Rust   dockq-rs : {rs_med:8.2f} ms median / {rs_min:6.2f} ms min (of {rs_runs} runs)")
print(f"  Speedup         : {py_min / rs_med:8.1f}x")
PY
}

bench_case "1A2K (3 chains, 2 combos, PDB)" 20 examples/1A2K_r_l_b.model.pdb examples/1A2K_r_l_b.pdb --short
bench_case "dimer_dimer (4 chains, 1 combo, PDB)" 20 examples/dimer_dimer.model.pdb examples/dimer_dimer.pdb --short
bench_case "1EXB (8 chains, 576 combos, PDB)" 3 examples/1EXB_r_l_b.model.pdb examples/1EXB_r_l_b.pdb --short --n_cpu 8
bench_case "1EXB mmCIF.gz (--mapping DH:AE)" 10 examples/1EXB_r_l_b.model.pdb examples/1EXB.cif.gz --mapping DH:AE --short
bench_case "6qwn mmCIF.gz (--capri_peptide)" 10 examples/6qwn-assembly1.cif.gz examples/6qwn-assembly2.cif.gz --capri_peptide --short
