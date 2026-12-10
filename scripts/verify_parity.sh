#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BIN="${ROOT_DIR}/target/release/dockq-chainmap"
REF_DIR="${ROOT_DIR}/reference/DockQ"

compat=()
if [[ "${1:-}" == "--float32-compat" ]]; then
    compat=(--float32-compat)
fi
cd "${REF_DIR}"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
failures=0

check_case() {
    local name="$1"
    local expected="$2"
    local filter_stars="$3"
    shift 3

    local previous_failures="$failures"
    local tmp
    tmp="$scratch/rust"
    "${BIN}" "${compat[@]}" "$@" > "${tmp}"
    if (( ${#compat[@]} )); then
        "${ROOT_DIR}/.venv/bin/DockQ" "$@" --n_cpu 1 > "$scratch/official"
        if ! diff -u "$scratch/official" "${tmp}"; then
            echo "[FAIL live] ${name}"
            failures=$((failures+1))
        fi
    fi

    if [ "${filter_stars}" = "yes" ]; then
        if diff -u <(grep -v '\*' "${expected}") <(grep -v '\*' "${tmp}"); then
            if (( failures == previous_failures )); then echo "[PASS] ${name}"; fi
        else
            echo "[FAIL] ${name}"
            rm -f "${tmp}"
            failures=$((failures+1))
        fi
    else
        if diff -u "${expected}" "${tmp}"; then
            if (( failures == previous_failures )); then echo "[PASS] ${name}"; fi
        else
            echo "[FAIL] ${name}"
            rm -f "${tmp}"
            failures=$((failures+1))
        fi
    fi
    rm -f "${tmp}"
}

check_case "1A2K default" testdata/1A2K.dockq yes examples/1A2K_r_l_b.model.pdb examples/1A2K_r_l_b.pdb
check_case "1A2K --no_align" testdata/1A2K.dockq yes examples/1A2K_r_l_b.model.pdb examples/1A2K_r_l_b.pdb --no_align
check_case "dimer_dimer --short" testdata/dimer_dimer.dockq no examples/dimer_dimer.model.pdb examples/dimer_dimer.pdb --short
check_case "model/native --allowed_mismatches 1" testdata/model.dockq yes examples/model.pdb examples/native.pdb --allowed_mismatches 1
check_case "1EXB full 8-chain (576 combos)" testdata/1EXB.dockq no examples/1EXB_r_l_b.model.pdb examples/1EXB_r_l_b.pdb --short
check_case "1EXB --mapping AB*:BA*" testdata/1EXB_AB.BA.dockq no examples/1EXB_r_l_b.model.pdb examples/1EXB_r_l_b.pdb --short --mapping AB*:BA*
check_case "1EXB --mapping :ABC" testdata/1EXB_.ABC.dockq no examples/1EXB_r_l_b.model.pdb examples/1EXB_r_l_b.pdb --short --mapping :ABC
check_case "1EXB --mapping ABCDEFGH:BADCFEHG" testdata/1EXB_ABCDEFGH.BADCFEHG.dockq no examples/1EXB_r_l_b.model.pdb examples/1EXB_r_l_b.pdb --short --mapping ABCDEFGH:BADCFEHG
check_case "1EXB PDB --mapping DH:AE" testdata/1EXB_DH.AE.dockq yes examples/1EXB_r_l_b.model.pdb examples/1EXB_r_l_b.pdb --mapping DH:AE
check_case "1EXB mmCIF.gz --mapping DH:AE" testdata/1EXB_DH.AE_cif.dockq yes examples/1EXB_r_l_b.model.pdb examples/1EXB.cif.gz --mapping DH:AE
check_case "6qwn mmCIF.gz --capri_peptide" testdata/6q2n_peptide.dockq yes examples/6qwn-assembly1.cif.gz examples/6qwn-assembly2.cif.gz --capri_peptide

(( failures == 0 )) || exit 1
echo "ALL 11 OFFICIAL DOCKQ V2 PARITY TESTS PASSED!"
