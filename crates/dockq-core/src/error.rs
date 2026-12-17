use thiserror::Error;

#[derive(Debug, Error)]
pub enum DockQError {
    #[error("I/O error reading {path}: {source}")]
    Io {
        path: String,
        #[source]
        source: std::io::Error,
    },

    #[error("Failed to parse structure file {path}: {message}")]
    Parse { path: String, message: String },

    #[error("Need at least two chains in both model and native structures")]
    TooFewChains,

    #[error(
        "Invalid mapping specification '{0}': native chains must be set (e.g. ABC:ABC or :ABC)"
    )]
    InvalidMapping(String),

    #[error("Chain '{chain}' not found in {which} structure")]
    ChainNotFound { which: &'static str, chain: String },

    #[error("No homologous chain found for native chain(s): {0:?}")]
    NoHomologousChain(Vec<String>),

    #[error("Could not find valid chain mapping combinations between model and native")]
    NoValidMapping,

    #[error("Could not find any native interfaces between the selected chains")]
    NoNativeInterfaces,

    #[error("Cannot set up ligand scoring: {0}")]
    LigandSetup(String),

    #[error("Small molecule evaluation is not yet implemented in dockq-core")]
    SmallMoleculeUnsupported,
}

pub type Result<T> = std::result::Result<T, DockQError>;
