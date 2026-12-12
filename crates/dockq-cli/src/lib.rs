use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand, ValueEnum};
use dockq_core::batch::{score_one_vs_many, score_pairs, BatchOutcome};
use dockq_core::chainmap::{DockQConfig, DockQReport, SearchMode};
use dockq_core::evaluate_files;

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliSearchMode {
    Exhaustive,
    Bnb,
}

impl From<CliSearchMode> for SearchMode {
    fn from(m: CliSearchMode) -> Self {
        match m {
            CliSearchMode::Exhaustive => SearchMode::Exhaustive,
            CliSearchMode::Bnb => SearchMode::BranchAndBound,
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum BatchFormat {
    Tsv,
    Json,
}

#[derive(Parser, Debug)]
#[command(
    name = "fast-dockq",
    about = "fast-dockq: exact and bounded chain mapping for DockQ scoring",
    args_conflicts_with_subcommands = true
)]
struct Args {
    #[command(subcommand)]
    command: Option<Commands>,

    /// Path to model file (PDB or mmCIF, plain or .gz)
    model: Option<String>,

    /// Path to native file (PDB or mmCIF, plain or .gz)
    native: Option<String>,

    /// Use CAPRI peptide thresholds (4A fnat, 8A CB/CA interface)
    #[arg(long = "capri_peptide", default_value_t = false)]
    capri_peptide: bool,

    /// Evaluate docking poses of small molecules (HETATM ligands)
    #[arg(long = "small_molecule", default_value_t = false)]
    small_molecule: bool,

    /// Short output format
    #[arg(long, default_value_t = false)]
    short: bool,

    /// Write outputs to a JSON file
    #[arg(long, value_name = "out.json")]
    json: Option<String>,

    /// Verbose header output
    #[arg(short, long, default_value_t = false)]
    verbose: bool,

    /// Align chains by residue numbering instead of sequence alignment
    #[arg(long = "no_align", default_value_t = false)]
    no_align: bool,

    /// Number of CPU threads to use
    #[arg(long = "n_cpu", value_name = "CPU")]
    n_cpu: Option<usize>,

    /// Number of allowed sequence mismatches when matching model chains to native chains
    #[arg(long = "allowed_mismatches", default_value_t = 0)]
    allowed_mismatches: usize,

    /// Specify a chain mapping between model and native (MODELCHAINS:NATIVECHAINS, e.g. AB:HL, :BC, AB*:BA*)
    #[arg(long, value_name = "MODELCHAINS:NATIVECHAINS")]
    mapping: Option<String>,

    /// Chain-mapping search mode: exhaustive (#1-#3 baseline) or bnb (#4 exact branch-and-bound)
    #[arg(long, value_enum, default_value_t = CliSearchMode::Bnb)]
    search: CliSearchMode,

    /// Optional time limit in seconds for BnB search (returns certified [LB, UB] interval if reached)
    #[arg(long = "time_limit", value_name = "SECS")]
    time_limit: Option<f64>,

    /// Early-stop BnB as soon as [LB, UB] certifies a single CAPRI quality class (e.g. UB < 0.23 => Incorrect)
    #[arg(long = "certify_capri", default_value_t = false)]
    certify_capri: bool,

    /// Use single-precision backbone superposition for DockQ output compatibility
    #[arg(long)]
    float32_compat: bool,
}

#[derive(Subcommand, Debug)]
enum Commands {
    /// Parallel batch evaluation (one native vs many models, or arbitrary model/native pairs)
    Batch(BatchArgs),
}

#[derive(Parser, Debug)]
struct BatchArgs {
    /// Native structure file (for one-vs-many mode)
    #[arg(long)]
    native: Option<String>,

    /// Model structure files (space-separated, for one-vs-many mode)
    #[arg(long, num_args = 1..)]
    models: Vec<String>,

    /// Directory containing model .pdb/.cif/.gz files (for one-vs-many mode)
    #[arg(long = "models_dir")]
    models_dir: Option<PathBuf>,

    /// File listing one model path per line (for one-vs-many mode)
    #[arg(long = "models_from")]
    models_from: Option<PathBuf>,

    /// File listing "<model> <native>" per line (for arbitrary pairs mode)
    #[arg(long = "pairs_from")]
    pairs_from: Option<PathBuf>,

    /// Sort successful rows descending by GlobalDockQ
    #[arg(long, default_value_t = false)]
    sort: bool,

    /// Output format: tsv or json
    #[arg(long, value_enum, default_value_t = BatchFormat::Tsv)]
    format: BatchFormat,

    /// Optional output file path (defaults to stdout)
    #[arg(short = 'o', long = "output")]
    output: Option<PathBuf>,

    #[arg(long = "capri_peptide", default_value_t = false)]
    capri_peptide: bool,

    #[arg(long = "small_molecule", default_value_t = false)]
    small_molecule: bool,

    #[arg(long = "no_align", default_value_t = false)]
    no_align: bool,

    #[arg(long = "n_cpu", value_name = "CPU")]
    n_cpu: Option<usize>,

    #[arg(long = "allowed_mismatches", default_value_t = 0)]
    allowed_mismatches: usize,

    #[arg(long, value_name = "MODELCHAINS:NATIVECHAINS")]
    mapping: Option<String>,

    #[arg(long, value_enum, default_value_t = CliSearchMode::Bnb)]
    search: CliSearchMode,

    #[arg(long = "time_limit", value_name = "SECS")]
    time_limit: Option<f64>,

    #[arg(long = "certify_capri", default_value_t = false)]
    certify_capri: bool,

    /// Use single-precision backbone superposition for DockQ output compatibility
    #[arg(long)]
    float32_compat: bool,
}

fn print_header(verbose: bool, capri_peptide: bool) {
    println!("****************************************************************");
    println!("*                       DockQ                                  *");
    println!("*   Docking scoring for biomolecular models                    *");
    println!("*   DockQ score legend:                                        *");
    println!("*    0.00 <= DockQ <  0.23 - Incorrect                         *");
    println!("*    0.23 <= DockQ <  0.49 - Acceptable quality                *");
    println!("*    0.49 <= DockQ <  0.80 - Medium quality                    *");
    println!("*            DockQ >= 0.80 - High quality                      *");
    println!("*   Ref: Mirabello and Wallner, 'DockQ v2: Improved automatic  *");
    println!("*   quality measure for protein multimers, nucleic acids       *");
    println!("*   and small molecules'                                       *");
    println!("*                                                              *");
    println!("*   For comments, please email: bjorn.wallner@.liu.se          *");
    if verbose {
        let fnat_str = if capri_peptide { "4A" } else { "5A" };
        let iface_str = if capri_peptide {
            "8A CB (iRMSD)                    "
        } else {
            "10A all heavy atoms (iRMSD)      "
        };
        println!("*   For the record:                                            *");
        println!("*   Definition of contact <{fnat_str} (Fnat)                           *");
        println!("*   Definition of interface <{iface_str} *");
    }
    println!("****************************************************************");
}

fn print_results(
    report: &DockQReport,
    short: bool,
    verbose: bool,
    capri_peptide: bool,
    small_molecule: bool,
) {
    let score_label = if small_molecule {
        "DockQ-small_molecules"
    } else if capri_peptide {
        "DockQ-capri_peptide"
    } else {
        "DockQ"
    };

    let cert_suffix = if report.exact {
        String::new()
    } else if let Some(cls) = report.certified_capri_class {
        format!(
            " [certified GlobalDockQ in {:.3}..{:.3}, CAPRI={}]",
            report.global_dockq, report.global_dockq_ub, cls
        )
    } else {
        format!(
            " [certified GlobalDockQ in {:.3}..{:.3}]",
            report.global_dockq, report.global_dockq_ub
        )
    };

    if short {
        println!(
            "Total {} over {} native interfaces: {:.3} with {} model:native mapping{}",
            score_label,
            report.interfaces.len(),
            report.global_dockq,
            report.best_mapping_str,
            cert_suffix
        );
        for res in &report.interfaces {
            if let Some(ref het) = res.is_het {
                println!(
                    "LRMSD {:.3} mapping {}{}:{}{} ({}) {} {} {} -> {} {} {}",
                    res.lrmsd,
                    res.model_chain1,
                    res.model_chain2,
                    res.native_chain1,
                    res.native_chain2,
                    het,
                    report.model,
                    res.model_chain1,
                    res.model_chain2,
                    report.native,
                    res.native_chain1,
                    res.native_chain2
                );
            } else {
                println!(
                    "DockQ {:.3} iRMSD {:.3} LRMSD {:.3} fnat {:.3} fnonnat {:.3} F1 {:.3} clashes {} mapping {}{}:{}{} {} {} {} -> {} {} {}",
                    res.dockq,
                    res.irmsd,
                    res.lrmsd,
                    res.fnat,
                    res.fnonnat,
                    res.f1,
                    res.clashes,
                    res.model_chain1,
                    res.model_chain2,
                    res.native_chain1,
                    res.native_chain2,
                    report.model,
                    res.model_chain1,
                    res.model_chain2,
                    report.native,
                    res.native_chain1,
                    res.native_chain2
                );
            }
        }
    } else {
        print_header(verbose, capri_peptide);
        println!("Model  : {}", report.model);
        println!("Native : {}", report.native);
        println!(
            "Total {} over {} native interfaces: {:.3} with {} model:native mapping{}",
            score_label,
            report.interfaces.len(),
            report.global_dockq,
            report.best_mapping_str,
            cert_suffix
        );
        for res in &report.interfaces {
            if let Some(ref het) = res.is_het {
                println!(
                    "Native chains: {}, {} ({})",
                    res.native_chain1, res.native_chain2, het
                );
                println!("\tModel chains: {}, {}", res.model_chain1, res.model_chain2);
                println!("\tLRMSD: {:.3}", res.lrmsd);
            } else {
                println!("Native chains: {}, {}", res.native_chain1, res.native_chain2);
                println!("\tModel chains: {}, {}", res.model_chain1, res.model_chain2);
                println!("\tDockQ: {:.3}", res.dockq);
                println!("\tiRMSD: {:.3}", res.irmsd);
                println!("\tLRMSD: {:.3}", res.lrmsd);
                println!("\tfnat: {:.3}", res.fnat);
                println!("\tfnonnat: {:.3}", res.fnonnat);
                println!("\tF1: {:.3}", res.f1);
                println!("\tclashes: {}", res.clashes);
            }
        }
    }
}

fn is_structure_file(path: &std::path::Path) -> bool {
    let s = path.to_string_lossy().to_ascii_lowercase();
    s.ends_with(".pdb")
        || s.ends_with(".pdb.gz")
        || s.ends_with(".cif")
        || s.ends_with(".cif.gz")
        || s.ends_with(".mmcif")
        || s.ends_with(".mmcif.gz")
}

fn run_batch(args: BatchArgs) -> ExitCode {
    let config = DockQConfig {
        float32_compat: args.float32_compat,
        no_align: args.no_align,
        capri_peptide: args.capri_peptide,
        small_molecule: args.small_molecule,
        allowed_mismatches: args.allowed_mismatches,
        mapping: args.mapping,
        n_threads: args.n_cpu,
        search: args.search.into(),
        time_limit_secs: args.time_limit,
        certify_capri: args.certify_capri,
    };

    let mut outcomes: Vec<BatchOutcome> = if let Some(ref pairs_path) = args.pairs_from {
        let file = match File::open(pairs_path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Error opening {}: {e}", pairs_path.display());
                return ExitCode::FAILURE;
            }
        };
        let mut pairs: Vec<(String, String)> = Vec::new();
        for (idx, line) in BufReader::new(file).lines().enumerate() {
            let line = match line {
                Ok(l) => l,
                Err(e) => {
                    eprintln!("Error reading line {}: {e}", idx + 1);
                    return ExitCode::FAILURE;
                }
            };
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let mut parts = trimmed.split_whitespace();
            match (parts.next(), parts.next()) {
                (Some(m), Some(n)) => pairs.push((m.to_string(), n.to_string())),
                _ => {
                    eprintln!(
                        "Invalid pair at line {} of {}: expected '<model> <native>'",
                        idx + 1,
                        pairs_path.display()
                    );
                    return ExitCode::FAILURE;
                }
            }
        }
        match score_pairs(&pairs, &config) {
            Ok(v) => v,
            Err(e) => {
                eprintln!("Error: {e}");
                return ExitCode::FAILURE;
            }
        }
    } else {
        let Some(ref native) = args.native else {
            eprintln!("Error: batch mode requires either --pairs_from or --native");
            return ExitCode::FAILURE;
        };
        let mut models: Vec<String> = args.models;
        if let Some(ref dir) = args.models_dir {
            let entries = match fs::read_dir(dir) {
                Ok(e) => e,
                Err(e) => {
                    eprintln!("Error reading directory {}: {e}", dir.display());
                    return ExitCode::FAILURE;
                }
            };
            let mut dir_files: Vec<String> = entries
                .filter_map(|e| e.ok().map(|x| x.path()))
                .filter(|p| p.is_file() && is_structure_file(p))
                .map(|p| p.to_string_lossy().into_owned())
                .collect();
            dir_files.sort();
            models.extend(dir_files);
        }
        if let Some(ref list_path) = args.models_from {
            let file = match File::open(list_path) {
                Ok(f) => f,
                Err(e) => {
                    eprintln!("Error opening {}: {e}", list_path.display());
                    return ExitCode::FAILURE;
                }
            };
            for line in BufReader::new(file).lines().map_while(Result::ok) {
                let t = line.trim();
                if !t.is_empty() && !t.starts_with('#') {
                    models.push(t.to_string());
                }
            }
        }
        if models.is_empty() {
            eprintln!("Error: no models provided (use --models, --models_dir, or --models_from)");
            return ExitCode::FAILURE;
        }
        match score_one_vs_many(native, &models, &config) {
            Ok(v) => v,
            Err(e) => {
                eprintln!("Error: {e}");
                return ExitCode::FAILURE;
            }
        }
    };

    if args.sort {
        outcomes.sort_by(|a, b| match (&a.report, &b.report) {
            (Some(ra), Some(rb)) => rb
                .global_dockq
                .partial_cmp(&ra.global_dockq)
                .unwrap_or(std::cmp::Ordering::Equal),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => std::cmp::Ordering::Equal,
        });
    }

    let any_failed = outcomes.iter().any(|o| !o.ok);

    let mut out: Box<dyn Write> = match args.output {
        Some(ref path) => match File::create(path) {
            Ok(f) => Box::new(BufWriter::new(f)),
            Err(e) => {
                eprintln!("Failed to create output file {}: {e}", path.display());
                return ExitCode::FAILURE;
            }
        },
        None => Box::new(BufWriter::new(io::stdout().lock())),
    };

    let write_res: io::Result<()> = match args.format {
        BatchFormat::Json => serde_json::to_writer_pretty(&mut out, &outcomes)
            .map_err(io::Error::other)
            .and_then(|()| writeln!(out)),
        BatchFormat::Tsv => {
            writeln!(out, "model\tnative\tGlobalDockQ\tn_interfaces\tbest_mapping\tstatus")
                .and_then(|()| {
                    for o in &outcomes {
                        if let Some(ref r) = o.report {
                            writeln!(
                                out,
                                "{}\t{}\t{:.6}\t{}\t{}\tok",
                                o.model,
                                o.native,
                                r.global_dockq,
                                r.interfaces.len(),
                                r.best_mapping_str
                            )?;
                        } else {
                            writeln!(
                                out,
                                "{}\t{}\tNaN\t0\t\terror: {}",
                                o.model,
                                o.native,
                                o.error.as_deref().unwrap_or("unknown error")
                            )?;
                        }
                    }
                    Ok(())
                })
        }
    };

    if let Err(e) = write_res.and_then(|()| out.flush()) {
        eprintln!("Failed to write batch output: {e}");
        return ExitCode::FAILURE;
    }

    if any_failed {
        ExitCode::FAILURE
    } else {
        ExitCode::SUCCESS
    }
}

/// Runs the CLI on `argv` (program name first) and returns the process exit status.
///
/// The `fast-dockq` binary and the Python console script both call this.
pub fn run<I, T>(argv: I) -> u8
where
    I: IntoIterator<Item = T>,
    T: Into<std::ffi::OsString> + Clone,
{
    let args = match Args::try_parse_from(argv) {
        Ok(args) => args,
        Err(e) => {
            // Covers --help and --version (status 0) as well as usage errors (status 2).
            let _ = e.print();
            return e.exit_code() as u8;
        }
    };
    if run_args(args) == ExitCode::SUCCESS {
        0
    } else {
        1
    }
}

fn run_args(args: Args) -> ExitCode {

    if let Some(Commands::Batch(batch_args)) = args.command {
        return run_batch(batch_args);
    }

    let (Some(model), Some(native)) = (args.model, args.native) else {
        eprintln!("Error: <MODEL> and <NATIVE> are required (or use the `batch` subcommand)");
        return ExitCode::FAILURE;
    };

    let config = DockQConfig {
        float32_compat: args.float32_compat,
        no_align: args.no_align,
        capri_peptide: args.capri_peptide,
        small_molecule: args.small_molecule,
        allowed_mismatches: args.allowed_mismatches,
        mapping: args.mapping,
        n_threads: args.n_cpu,
        search: args.search.into(),
        time_limit_secs: args.time_limit,
        certify_capri: args.certify_capri,
    };

    match evaluate_files(&model, &native, &config) {
        Ok(report) => {
            if let Some(ref json_path) = args.json {
                match File::create(json_path) {
                    Ok(file) => {
                        if let Err(e) = serde_json::to_writer_pretty(BufWriter::new(file), &report)
                        {
                            eprintln!("Failed to write JSON to {json_path}: {e}");
                            return ExitCode::FAILURE;
                        }
                    }
                    Err(e) => {
                        eprintln!("Failed to create JSON file {json_path}: {e}");
                        return ExitCode::FAILURE;
                    }
                }
            }
            print_results(
                &report,
                args.short,
                args.verbose,
                args.capri_peptide,
                args.small_molecule,
            );
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("Error: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn automatic_mapping_defaults_to_branch_and_bound() {
        let single = Args::parse_from(["fast-dockq", "model.pdb", "native.pdb"]);
        let batch = BatchArgs::parse_from(["batch", "--pairs_from", "pairs.txt"]);
        for mode in [
            single.search.into(),
            batch.search.into(),
            DockQConfig::default().search,
        ] {
            assert_eq!(mode, SearchMode::BranchAndBound);
        }
    }
}
