use std::path::Path;

use rayon::prelude::*;
use serde::Serialize;

use crate::chainmap::{parse_mapping, run_dockq, DockQConfig, DockQReport};
use crate::error::Result;
use crate::parser::{load_structure, ParseOptions};

#[derive(Debug, Clone, Serialize)]
pub struct BatchOutcome {
    pub model: String,
    pub native: String,
    pub ok: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub report: Option<DockQReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

/// Evaluates many model files against a single native structure in parallel.
/// The native structure is parsed **once** and shared read-only across all worker threads.
pub fn score_one_vs_many<P: AsRef<Path>, Q: AsRef<Path> + Sync>(
    native_path: P,
    model_paths: &[Q],
    config: &DockQConfig,
) -> Result<Vec<BatchOutcome>> {
    if let Some(n) = config.n_threads {
        if n > 0 {
            let _ = rayon::ThreadPoolBuilder::new().num_threads(n).build_global();
        }
    }

    let parsed_mapping = parse_mapping(config.mapping.as_deref())?;
    let native_opts = ParseOptions {
        chains: parsed_mapping.native_chains_filter.as_deref(),
        parse_hetatms: config.small_molecule,
        auth_chains: !config.small_molecule,
        model_number: 0,
    };
    let native_str = native_path.as_ref().to_string_lossy().into_owned();
    let native = load_structure(&native_path, &native_opts)?;

    // Avoid re-initializing global pool inside per-job calls
    let mut job_cfg = config.clone();
    job_cfg.n_threads = None;

    let outcomes: Vec<BatchOutcome> = model_paths
        .par_iter()
        .map(|mp| {
            let model_str = mp.as_ref().to_string_lossy().into_owned();
            let model_opts = ParseOptions {
                chains: parsed_mapping.model_chains_filter.as_deref(),
                parse_hetatms: job_cfg.small_molecule,
                auth_chains: !job_cfg.small_molecule,
                model_number: 0,
            };
            match load_structure(mp, &model_opts)
                .and_then(|model| run_dockq(&model, &native, &parsed_mapping, &job_cfg))
            {
                Ok(report) => BatchOutcome {
                    model: model_str,
                    native: native_str.clone(),
                    ok: true,
                    report: Some(report),
                    error: None,
                },
                Err(e) => BatchOutcome {
                    model: model_str,
                    native: native_str.clone(),
                    ok: false,
                    report: None,
                    error: Some(e.to_string()),
                },
            }
        })
        .collect();

    Ok(outcomes)
}

/// Evaluates arbitrary `(model_path, native_path)` pairs in parallel.
pub fn score_pairs<P: AsRef<Path> + Sync, Q: AsRef<Path> + Sync>(
    pairs: &[(P, Q)],
    config: &DockQConfig,
) -> Result<Vec<BatchOutcome>> {
    if let Some(n) = config.n_threads {
        if n > 0 {
            let _ = rayon::ThreadPoolBuilder::new().num_threads(n).build_global();
        }
    }

    let parsed_mapping = parse_mapping(config.mapping.as_deref())?;
    let mut job_cfg = config.clone();
    job_cfg.n_threads = None;

    let outcomes: Vec<BatchOutcome> = pairs
        .par_iter()
        .map(|(mp, np)| {
            let model_str = mp.as_ref().to_string_lossy().into_owned();
            let native_str = np.as_ref().to_string_lossy().into_owned();
            let model_opts = ParseOptions {
                chains: parsed_mapping.model_chains_filter.as_deref(),
                parse_hetatms: job_cfg.small_molecule,
                auth_chains: !job_cfg.small_molecule,
                model_number: 0,
            };
            let native_opts = ParseOptions {
                chains: parsed_mapping.native_chains_filter.as_deref(),
                parse_hetatms: job_cfg.small_molecule,
                auth_chains: !job_cfg.small_molecule,
                model_number: 0,
            };
            let res = load_structure(mp, &model_opts).and_then(|model| {
                let native = load_structure(np, &native_opts)?;
                run_dockq(&model, &native, &parsed_mapping, &job_cfg)
            });
            match res {
                Ok(report) => BatchOutcome {
                    model: model_str,
                    native: native_str,
                    ok: true,
                    report: Some(report),
                    error: None,
                },
                Err(e) => BatchOutcome {
                    model: model_str,
                    native: native_str,
                    ok: false,
                    report: None,
                    error: Some(e.to_string()),
                },
            }
        })
        .collect();

    Ok(outcomes)
}
