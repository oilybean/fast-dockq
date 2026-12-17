pub mod align;
pub mod batch;
pub mod bnb;
pub mod chainmap;
pub mod constants;
pub mod contacts;
pub mod error;
pub mod joint;
pub mod kabsch;
pub mod ligand;
pub mod ligand_compile;
pub mod ligand_metrics;
pub mod parser;
pub mod scoring;
pub mod small_molecule;
pub mod structure;

use std::path::Path;

use chainmap::{parse_mapping, run_dockq, DockQConfig, DockQReport};
use error::Result;
use parser::{load_structure, ParseOptions};

/// Convenience top-level entry point: loads model and native structures and computes DockQ.
pub fn evaluate_files<P: AsRef<Path>, Q: AsRef<Path>>(
    model_path: P,
    native_path: Q,
    config: &DockQConfig,
) -> Result<DockQReport> {
    let parsed_mapping = parse_mapping(config.mapping.as_deref())?;

    let model_opts = ParseOptions {
        chains: parsed_mapping.model_chains_filter.as_deref(),
        parse_hetatms: config.small_molecule,
        auth_chains: !config.small_molecule,
        model_number: 0,
    };
    let native_opts = ParseOptions {
        chains: parsed_mapping.native_chains_filter.as_deref(),
        parse_hetatms: config.small_molecule,
        auth_chains: !config.small_molecule,
        model_number: 0,
    };

    let model = load_structure(model_path, &model_opts)?;
    let native = load_structure(native_path, &native_opts)?;

    run_dockq(&model, &native, &parsed_mapping, config)
}
