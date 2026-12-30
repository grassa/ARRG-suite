use anyhow::Result;
use arrg_prep::cli::{dispatch, PrepCommand};
use clap::Args;

#[derive(Debug, Args)]
pub struct PrepArgs {
    #[command(subcommand)]
    pub command: PrepCommand,
}

pub fn run(args: PrepArgs) -> Result<()> {
    dispatch(args.command)
}
