"""DockQ 2.1.3-compatible fixed-map scoring and JSON reports."""
from itertools import combinations

from . import _core


def load_PDB(path, chains=[], small_molecule=False, n_model=0):
    return _core.load_PDB(path, chains or None, small_molecule, n_model)


def _interface(info, chain_map, low_memory):
    if low_memory and not info["is_het"]:
        result = {key: info[key] for key in ("DockQ", "chain1", "chain2")}
    else:
        result = {k: v for k, v in info.items() if k not in ("native_chain1", "native_chain2")}
    result["chain_map"] = chain_map
    return result


def run_on_all_native_interfaces(
    model_structure, native_structure, chain_map={"A": "A", "B": "B"},
    no_align=False, capri_peptide=False, low_memory=False,
):
    """Return interface records and their DockQ sum for a native-to-model map."""
    if len(chain_map) < 2:
        return {}, 0
    for chain, model_chain in chain_map.items():
        if chain not in native_structure.chain_ids:
            raise KeyError(chain)
        if model_chain not in model_structure.chain_ids:
            raise KeyError(model_chain)

    maps = [chain_map]
    if len(set(chain_map.values())) < len(chain_map):
        maps = ({a: chain_map[a], b: chain_map[b]} for a, b in combinations(chain_map, 2)
                if chain_map[a] != chain_map[b])
    result = {}
    for mapping in maps:
        try:
            interfaces, _ = _core.run_on_all_native_interfaces(
                model_structure, native_structure, mapping, no_align, capri_peptide
            )
        except _core.NoNativeInterfaces:
            continue
        for pair, info in interfaces.items():
            result["".join(pair)] = _interface(info, chain_map, low_memory)
    return result, sum(info["DockQ"] for info in result.values())


def score(model, native, *, mapping=None, no_align=False, capri_peptide=False,
          small_molecule=False, allowed_mismatches=0, n_cpu=None, search="exhaustive"):
    """Return the seven fields written by DockQ --json after unbudgeted search."""
    if search not in ("exhaustive", "bnb"):
        raise ValueError("search must be 'exhaustive' or 'bnb'")
    report = _core.score(model, native, mapping=mapping, no_align=no_align,
                         capri_peptide=capri_peptide, small_molecule=small_molecule,
                         allowed_mismatches=allowed_mismatches, n_cpu=n_cpu, search=search)
    keys = ("model", "native", "best_dockq", "best_result", "GlobalDockQ",
            "best_mapping", "best_mapping_str")
    result = {k: report[k] for k in keys}
    result["best_result"] = {pair: _interface(info, result["best_mapping"], False)
                             for pair, info in report["best_result"].items()}
    return result
