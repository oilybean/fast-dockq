use std::process::ExitCode;

fn main() -> ExitCode {
    ExitCode::from(dockq_cli::run(std::env::args_os()))
}
