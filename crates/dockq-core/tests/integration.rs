use std::path::PathBuf;

use dockq_core::chainmap::DockQConfig;
use dockq_core::evaluate_files;

fn ref_example(name: &str) -> Option<PathBuf> {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let p = manifest_dir
        .join("../../reference/DockQ/examples")
        .join(name);
    p.exists().then_some(p)
}

#[test]
fn empty_aligned_interface_uses_the_full_aligned_backbone() {
    use dockq_core::chainmap::{parse_mapping, run_dockq};
    use dockq_core::parser::{pdb::parse_pdb, ParseOptions};

    // Native A1 makes the only contact with B1. The model lacks A1, so
    // the fallback must use the remaining aligned atoms, A2 and B1.
    let native = "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C
ATOM      2  CA  GLY A   2      20.000   0.000   0.000  1.00 20.00           C
ATOM      3  CA  SER B   1       2.000   0.000   0.000  1.00 20.00           C";
    let model = "ATOM      1  CA  GLY A   2      40.000   0.000   0.000  1.00 20.00           C
ATOM      2  CA  SER B   1       2.000   0.000   0.000  1.00 20.00           C";
    let opts = ParseOptions::new();
    let native = parse_pdb(native, "native", &opts).unwrap();
    let model = parse_pdb(model, "model", &opts).unwrap();
    let mapping = parse_mapping(Some("AB:AB")).unwrap();
    let config = DockQConfig {
        no_align: true,
        ..Default::default()
    };
    let report = run_dockq(&model, &native, &mapping, &config).unwrap();
    assert_eq!(report.interfaces.len(), 1);
    // The two aligned atoms are 18 Å apart in the native and 38 Å in the model.
    assert!((report.interfaces[0].irmsd - 10.0).abs() < 1e-6);
}

#[test]
fn test_1a2k_matches_official() {
    let (Some(model), Some(native)) = (
        ref_example("1A2K_r_l_b.model.pdb"),
        ref_example("1A2K_r_l_b.pdb"),
    ) else {
        return;
    };
    let report = evaluate_files(model, native, &DockQConfig::default()).unwrap();
    assert_eq!(report.interfaces.len(), 3);
    assert_eq!(report.best_mapping_str, "BAC:ABC");
    assert!((report.global_dockq - 0.653).abs() < 0.001);
}

#[test]
fn test_1exb_multimer_matches_official() {
    let (Some(model), Some(native)) = (
        ref_example("1EXB_r_l_b.model.pdb"),
        ref_example("1EXB_r_l_b.pdb"),
    ) else {
        return;
    };
    let report = evaluate_files(model, native, &DockQConfig::default()).unwrap();
    assert_eq!(report.interfaces.len(), 16);
    assert_eq!(report.num_combinations, 576);
    assert_eq!(report.best_mapping_str, "BACDFHEG:ABDCEGFH");
    assert!((report.global_dockq - 0.852).abs() < 0.001);
}

#[test]
fn test_6qwn_capri_peptide_mmcif_gz() {
    let (Some(model), Some(native)) = (
        ref_example("6qwn-assembly1.cif.gz"),
        ref_example("6qwn-assembly2.cif.gz"),
    ) else {
        return;
    };
    let config = DockQConfig {
        capri_peptide: true,
        ..Default::default()
    };
    let report = evaluate_files(model, native, &config).unwrap();
    assert_eq!(report.interfaces.len(), 1);
    assert_eq!(report.best_mapping_str, "AF:BG");
    assert!((report.global_dockq - 0.872).abs() < 0.001);
}

#[test]
fn test_1hho_2hhb_small_molecule_hem_po4() {
    let (Some(model), Some(native)) = (
        ref_example("1HHO_hem.cif"),
        ref_example("2HHB_hem.cif"),
    ) else {
        return;
    };
    let config = DockQConfig {
        small_molecule: true,
        mapping: Some(":ABEFG".to_string()),
        ..Default::default()
    };
    let report = evaluate_files(model, native, &config).unwrap();
    assert_eq!(report.interfaces.len(), 4);
    assert_eq!(report.best_mapping_str, "ABDCF:ABEFG");
    assert!((report.global_dockq - 0.659).abs() < 0.001);
}
