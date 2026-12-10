pub mod mmcif;
pub mod pdb;

use std::fs::File;
use std::io::Read;
use std::path::Path;

use flate2::read::GzDecoder;

use crate::error::{DockQError, Result};
use crate::structure::Structure;

#[derive(Debug, Clone, Default)]
pub struct ParseOptions<'a> {
    pub chains: Option<&'a [String]>,
    pub parse_hetatms: bool,
    pub auth_chains: bool,
    pub model_number: usize,
}

impl<'a> ParseOptions<'a> {
    pub fn new() -> Self {
        Self {
            chains: None,
            parse_hetatms: false,
            auth_chains: true,
            model_number: 0,
        }
    }
}

/// Loads a PDB or mmCIF (plain or `.gz`) structure file.
pub fn load_structure<P: AsRef<Path>>(path: P, opts: &ParseOptions<'_>) -> Result<Structure> {
    let path_ref = path.as_ref();
    let path_str = path_ref.to_string_lossy().into_owned();
    let content = read_text_maybe_gz(path_ref, &path_str)?;

    if content.is_empty() {
        return Err(DockQError::Parse {
            path: path_str,
            message: "Empty structure file".to_string(),
        });
    }

    let looks_cif = is_likely_mmcif(&path_str, &content);
    if looks_cif {
        mmcif::parse_mmcif(&content, &path_str, opts)
    } else {
        match pdb::parse_pdb(&content, &path_str, opts) {
            Ok(s) if !s.chains.is_empty() => Ok(s),
            _ => mmcif::parse_mmcif(&content, &path_str, opts),
        }
    }
}

fn read_text_maybe_gz(path: &Path, path_str: &str) -> Result<String> {
    let file = File::open(path).map_err(|source| DockQError::Io {
        path: path_str.to_string(),
        source,
    })?;

    let mut content = String::new();
    if path_str.ends_with(".gz") {
        let mut decoder = GzDecoder::new(file);
        decoder
            .read_to_string(&mut content)
            .map_err(|source| DockQError::Io {
                path: path_str.to_string(),
                source,
            })?;
    } else {
        let mut reader = std::io::BufReader::new(file);
        reader
            .read_to_string(&mut content)
            .map_err(|source| DockQError::Io {
                path: path_str.to_string(),
                source,
            })?;
    }
    Ok(content)
}

fn is_likely_mmcif(path: &str, content: &str) -> bool {
    let lower = path.to_ascii_lowercase();
    if lower.ends_with(".cif")
        || lower.ends_with(".cif.gz")
        || lower.ends_with(".mmcif")
        || lower.ends_with(".mmcif.gz")
    {
        return true;
    }
    for line in content.lines().take(50) {
        let trimmed = line.trim_start();
        if trimmed.starts_with("data_") || trimmed.starts_with("_atom_site.") {
            return true;
        }
    }
    false
}
