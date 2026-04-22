// Copyright 2020 Solomon M. Adams, PharmD, PhD
// Licensed under the MIT license

pub mod reader;
pub mod store;
pub mod dataset;
pub mod tree;
pub mod forest;
pub mod utils;
pub mod variants;
pub mod statistics;
pub mod vcf;

use crate::dataset::Dataset;
use crate::store::GenotypeStore;

use clap::{Parser, Subcommand, ValueEnum};

/// Find genetic interactions from GWAS-scale data.
#[derive(Parser, Debug)]
#[command(author, version, about, long_about = None)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Grow the selection forest and iterate.
    Run(RunArgs),
    /// Epistasis scan over grown trees. Not yet implemented (Phase 5).
    Scan,
    /// Run on a symbolic variant table (HLA-style). Not yet implemented (Phase 4).
    Symbolic,
}

/// Inputs accepted by `run`.
///
/// Mutually exclusive input modes:
///   * `--vcf` + `--pheno` — primary path (Phase 2 onward).
///   * `--csv` + `--variant-file-path` — transitional dev/test path, removed in
///     a later phase.
#[derive(Parser, Debug)]
struct RunArgs {
    // ----- Input -----
    /// VCF input (plain or bgzf-compressed). Requires `--pheno`.
    #[arg(long, group = "input", value_name = "PATH")]
    vcf: Option<String>,

    /// Phenotype TSV (sample_id\tphenotype, no header). Required with `--vcf`.
    #[arg(long, value_name = "PATH")]
    pheno: Option<String>,

    /// CSV/TSV input (transitional). Matches the pre-Phase-2 CLI.
    #[arg(long, group = "input", value_name = "PATH")]
    csv: Option<String>,

    /// Variant-name file. Used only with `--csv`.
    #[arg(long, value_name = "PATH")]
    variant_file_path: Option<String>,

    // ----- VCF loader knobs -----
    /// Minor-allele-frequency floor; variants below it are dropped at load.
    #[arg(long, default_value_t = 0.01)]
    maf_floor: f64,

    /// Per-variant missingness ceiling; variants above it are dropped at load.
    #[arg(long, default_value_t = 0.05)]
    missingness_ceiling: f64,

    /// Genotype encoding. Only `dominant` is implemented in Phase 2.
    #[arg(long, value_enum, default_value_t = EncodingArg::Dominant)]
    encoding: EncodingArg,

    /// Handling of missing genotype calls.
    #[arg(long, value_enum, default_value_t = MissingArg::ImputeMajor)]
    missing: MissingArg,

    // ----- Hyperparameters (unchanged from Phase 1) -----
    /// Provide more verbose output.
    #[arg(long)]
    verbose: bool,
    /// Number of trees in selection forest.
    #[arg(long)]
    n_tree: i32,
    /// MTRY fraction for selection forest.
    #[arg(long)]
    mtry: f64,
    /// Max depth for selection forest.
    #[arg(long)]
    max_depth: i32,
    /// Subject fraction for selection forest.
    #[arg(long)]
    subj_fraction: f64,
    /// Number of trees for iterative forest.
    #[arg(long)]
    n_tree_2: i32,
    /// MTRY fraction for iterative forest.
    #[arg(long)]
    mtry_2: f64,
    /// Max depth for iterative forest.
    #[arg(long)]
    max_depth_2: i32,
    /// Subject fraction for iterative forest.
    #[arg(long)]
    subj_fraction_2: f64,
    /// Number of iterations for iterative forest.
    #[arg(long)]
    n_iter: usize,
    /// Z score to keep variants after selection forest.
    #[arg(long)]
    z_keep: f64,
    /// Outcome is a continuous variable.
    #[arg(long)]
    continuous_outcome: bool,
    /// Write forest to stdout (very verbose output).
    #[arg(long)]
    output_forest: bool,
    /// Number of threads to use.
    #[arg(short, long)]
    threads: usize,
}

#[derive(ValueEnum, Debug, Clone, Copy)]
enum EncodingArg {
    Dominant,
}

#[derive(ValueEnum, Debug, Clone, Copy)]
enum MissingArg {
    Drop,
    ImputeMajor,
    ImputeMinor,
}

impl From<EncodingArg> for vcf::Encoding {
    fn from(value: EncodingArg) -> Self {
        match value {
            EncodingArg::Dominant => vcf::Encoding::Dominant,
        }
    }
}

impl From<MissingArg> for vcf::MissingHandling {
    fn from(value: MissingArg) -> Self {
        match value {
            MissingArg::Drop => vcf::MissingHandling::Drop,
            MissingArg::ImputeMajor => vcf::MissingHandling::ImputeMajor,
            MissingArg::ImputeMinor => vcf::MissingHandling::ImputeMinor,
        }
    }
}

fn main() {
    let cli = Cli::parse();
    match cli.command {
        Command::Run(args) => run(args),
        Command::Scan => {
            eprintln!("`scan` subcommand is not yet implemented (Phase 5).");
            std::process::exit(2);
        }
        Command::Symbolic => {
            eprintln!("`symbolic` subcommand is not yet implemented (Phase 4).");
            std::process::exit(2);
        }
    }
}

fn run(args: RunArgs) {
    utils::make_thread_pool(args.threads);

    // Dispatch on input kind. The two paths build different `Dataset<S>`
    // instantiations, so the rest of the pipeline is generic over S.
    match (args.vcf.as_ref(), args.csv.as_ref()) {
        (Some(vcf_path), None) => {
            let pheno_path = args.pheno.as_ref().unwrap_or_else(|| {
                eprintln!("error: --vcf requires --pheno");
                std::process::exit(2);
            });
            let (data, variants) = load_vcf_inputs(vcf_path, pheno_path, &args);
            run_pipeline(data, variants, &args);
        }
        (None, Some(csv_path)) => {
            let var_path = args.variant_file_path.as_ref().unwrap_or_else(|| {
                eprintln!("error: --csv requires --variant-file-path");
                std::process::exit(2);
            });
            let (data, variants) = load_csv_inputs(csv_path, var_path, &args);
            run_pipeline(data, variants, &args);
        }
        (Some(_), Some(_)) => {
            // clap's `group` should prevent this, but be defensive.
            eprintln!("error: --vcf and --csv are mutually exclusive");
            std::process::exit(2);
        }
        (None, None) => {
            eprintln!("error: one of --vcf or --csv is required");
            std::process::exit(2);
        }
    }
}

fn load_vcf_inputs(
    vcf_path: &str,
    pheno_path: &str,
    args: &RunArgs,
) -> (Dataset<store::PackedStore>, Vec<variants::Variant>) {
    let params = vcf::VcfLoadParams {
        maf_floor: args.maf_floor,
        missingness_ceiling: args.missingness_ceiling,
        encoding: args.encoding.into(),
        missing: args.missing.into(),
    };
    let loaded = vcf::load_vcf(vcf_path, &params).unwrap_or_else(|e| {
        eprintln!("error: {}", e);
        std::process::exit(1);
    });

    let pheno_map = reader::read_phenotype_tsv(pheno_path).unwrap_or_else(|e| {
        eprintln!("error: {}", e);
        std::process::exit(1);
    });
    let phenotypes = reader::align_phenotypes(&loaded.sample_ids, &pheno_map)
        .unwrap_or_else(|e| {
            eprintln!("error: {}", e);
            std::process::exit(1);
        });

    let variants_vec: Vec<variants::Variant> = loaded
        .variant_ids
        .iter()
        .map(|id| variants::Variant::new(id.clone()))
        .collect();

    let data = Dataset::new(
        loaded.store,
        loaded.sample_ids,
        phenotypes,
        args.continuous_outcome,
    );
    (data, variants_vec)
}

fn load_csv_inputs(
    csv_path: &str,
    var_path: &str,
    args: &RunArgs,
) -> (Dataset<store::DenseStore>, Vec<variants::Variant>) {
    let filetype = input_file_type(csv_path);
    let data = match filetype {
        1 => reader::read_matrix_csv(csv_path, ",", args.continuous_outcome),
        2 => reader::read_matrix_csv(csv_path, "\t", args.continuous_outcome),
        _ => {
            eprintln!("error: unsupported --csv filetype for {}", csv_path);
            std::process::exit(2);
        }
    };
    let variants_vec = match filetype {
        1 => reader::read_variant_table(var_path, ",", data.n_variants()),
        2 => reader::read_variant_table(var_path, "\t", data.n_variants()),
        _ => {
            eprintln!("error: unsupported variant file type for {}", var_path);
            std::process::exit(2);
        }
    };
    (data, variants_vec)
}

fn run_pipeline<S: GenotypeStore>(
    mut data: Dataset<S>,
    variants_vec: Vec<variants::Variant>,
    args: &RunArgs,
) {
    eprintln!("Growing initial forest");
    let hp = forest::HyperParameters {
        n_tree: args.n_tree,
        mtry: args.mtry,
        max_depth: args.max_depth,
        subj_fraction: args.subj_fraction,
        continuous_outcome: args.continuous_outcome,
    };
    let hp2 = forest::HyperParameters {
        n_tree: args.n_tree_2,
        mtry: args.mtry_2,
        max_depth: args.max_depth_2,
        subj_fraction: args.subj_fraction_2,
        continuous_outcome: args.continuous_outcome,
    };
    let mut f = forest::Forest::new(hp);
    if let Err(err) = f.grow(&data) {
        println!("Error in initial forest growth: {}. Quitting now!", err);
        std::process::exit(1);
    }
    f.print_var_importance(&variants_vec);
    let k_vars = f.keep_vars(args.z_keep);
    eprintln!(
        "Keeping {:?} variants and initiating iterative grow and prune.",
        &k_vars.len()
    );
    data.set_active_variants(k_vars);
    f.update_hyperparameters(hp2);
    for n in 1..args.n_iter + 1 {
        eprintln!("Growing forest {:?} of {:?}", n, &args.n_iter);
        if let Err(err) = f.grow(&data) {
            println!(
                "Error in iteration {:?}: {}; breaking and returning results!",
                n, err
            );
            break;
        }
        println!("## ITERATION: {}", n);
        println!("#OVERALL_IMPORTANCE");
        f.print_var_importance(&variants_vec);
        if args.output_forest {
            for tree in f.trees.as_ref().unwrap() {
                println!("#TREE");
                tree.print(&0, "0");
            }
        }
    }
}

/// Determine CSV/TSV filetype based on suffix.
fn input_file_type(filename: &str) -> u8 {
    let file_split: Vec<_> = filename.split('.').collect();
    let suffix = file_split[file_split.len() - 1];
    match suffix {
        "csv" => 1,
        "tsv" => 2,
        _ => 0,
    }
}
