use anyhow::Result;
use arrg_prep::cli::{dispatch, PrepCommand};
use clap::Parser;

#[derive(Debug, Parser)]
#[command(
    name = "arrg-prep",
    version,
    about = "Zero-temp-disk SRA/ENA streaming fetcher, synthetic trimmer, long-read chimera splitter, and native Kraken2 .k2d classifier"
)]
struct Cli {
    #[command(subcommand)]
    command: PrepCommand,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    dispatch(cli.command)
}
