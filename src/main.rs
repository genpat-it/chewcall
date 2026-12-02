//! chewcall: Fast allele caller for cgMLST/wgMLST schemas.

use clap::Parser;
use std::path::PathBuf;

mod blast;
mod cds;
mod classify;
mod cluster;
mod dedup;
mod gpu_sw;
mod output;
mod parasail_ffi;
mod pipeline;
mod prodigal_ffi;
mod prodigal_rs;
mod repdet;
mod schema;
mod sw;
mod translate;
mod types;

use types::Config;

#[derive(Parser, Debug)]
#[command(name = "chewcall")]
#[command(about = "Fast allele calling for cgMLST/wgMLST, compatible with chewBBACA schemas")]
#[command(version)]
struct Cli {
    /// Input directory with genome FASTA files
    #[arg(short = 'i', long)]
    input: PathBuf,

    /// Schema directory
    #[arg(short = 'g', long)]
    schema: PathBuf,

    /// Output directory
    #[arg(short = 'o', long)]
    output: PathBuf,

    /// BLAST Score Ratio threshold
    #[arg(long, default_value = "0.6")]
    bsr: f64,

    /// Size threshold for ASM/ALM classification
    #[arg(long, default_value = "0.2")]
    size_threshold: f64,

    /// Minimum sequence length (bp)
    #[arg(long, default_value = "0")]
    min_length: u32,

    /// Translation table (genetic code)
    #[arg(short = 't', long, default_value = "11")]
    translation_table: u8,

    /// Number of CPU cores
    #[arg(long, default_value = "1")]
    cpu: usize,

    /// Prodigal mode (single or meta)
    #[arg(long, default_value = "single")]
    prodigal_mode: String,

    /// Directory with pre-computed CDS FASTA files (from predict_cds.py).
    /// If provided, skips prodigal and reads CDS from these files.
    #[arg(long)]
    cds_input: Option<PathBuf>,

    /// Use GPU (CUDA) for Smith-Waterman alignment
    #[arg(long)]
    gpu: bool,

    /// Path to prodigal binary (default: "prodigal" in PATH)
    #[arg(long)]
    prodigal_path: Option<PathBuf>,

    /// Use libprodigal FFI instead of spawning prodigal subprocess (faster, requires training file)
    #[arg(long)]
    prodigal_ffi: bool,

    /// Alignment mode: "fast" (parasail SIMD, ~15x faster) or "compatible" (BLAST, 100% chewBBACA match)
    #[arg(long, default_value = "fast")]
    mode: String,

    /// Path to blastp binary (required for --mode compatible)
    #[arg(long)]
    blastp_path: Option<PathBuf>,

    /// Update schema in place: append novel alleles (INF) to the schema FASTA files.
    /// By default, chewcall is read-only and writes novel alleles only to the output directory.
    #[arg(long)]
    update_schema: bool,

    /// Minimizer k-mer size for pre-filtering (default: 5)
    #[arg(long, default_value = "5")]
    minimizer_k: usize,

    /// Minimizer window size for pre-filtering (default: 5)
    #[arg(long, default_value = "5")]
    minimizer_w: usize,

    /// Minimum shared minimizer fraction for candidate selection (default: 0.2 = 20%)
    #[arg(long, default_value = "0.2")]
    minimizer_threshold: f64,

    /// Maximum candidate representatives per query passed to Smith-Waterman, ranked by
    /// shared minimizers (top-K; default: 30, matching chewBBACA v3.5.4). 0 = unbounded.
    #[arg(long, default_value = "30")]
    max_targets: usize,

    /// Residual safety net: bypass the minimizer pre-filter and align each unmatched
    /// CDS against all representatives. Eliminates filter-induced misses (equivalent to
    /// chewBBACA's exhaustive per-locus comparison) at higher cost. Off by default.
    #[arg(long)]
    brute_residual: bool,

    /// Locus expansion (fast mode, experimental): when a locus enters the candidate
    /// set with a promising but sub-threshold BSR (>= 0.4), align all of its
    /// representatives, not only the top-ranked ones. Recovers matches that the
    /// minimizer top-K misses (short proteins, ranking ties). Off by default:
    /// concordance with chewBBACA improves on some datasets and worsens on others.
    #[arg(long)]
    locus_expansion: bool,

    /// Minimizer ordering for the fast-mode pre-filter: "hash" (FNV-1a, default,
    /// deterministic) or "lexicographic" (mirrors chewBBACA's Python ordering).
    /// Only affects the Phase 4 candidate selection; reported for determinism studies.
    #[arg(long, default_value = "hash")]
    minimizer_order: String,
}

fn main() {
    let cli = Cli::parse();

    // Set rayon thread pool
    rayon::ThreadPoolBuilder::new()
        .num_threads(cli.cpu)
        .build_global()
        .unwrap();

    let align_mode = match cli.mode.as_str() {
        "fast" => types::AlignMode::Fast,
        "compatible" => types::AlignMode::Compatible,
        other => {
            eprintln!(
                "Error: unknown mode '{}'. Use 'fast' or 'compatible'.",
                other
            );
            std::process::exit(1);
        }
    };

    let config = Config {
        bsr_threshold: cli.bsr,
        size_threshold: cli.size_threshold,
        min_sequence_length: cli.min_length,
        translation_table: cli.translation_table,
        cpu_cores: cli.cpu,
        prodigal_mode: cli.prodigal_mode,
        use_gpu: cli.gpu,
        prodigal_path: cli
            .prodigal_path
            .map(|p| p.to_string_lossy().to_string())
            .unwrap_or_else(|| "prodigal".to_string()),
        align_mode,
        blastp_path: cli
            .blastp_path
            .map(|p| p.to_string_lossy().to_string())
            .unwrap_or_else(|| "blastp".to_string()),
        cds_input: cli.cds_input.is_some(),
        update_schema: cli.update_schema,
        minimizer_k: cli.minimizer_k,
        minimizer_w: cli.minimizer_w,
        minimizer_threshold: cli.minimizer_threshold,
        max_targets: cli.max_targets,
        use_prodigal_ffi: cli.prodigal_ffi,
        brute_residual: cli.brute_residual,
        locus_expansion: cli.locus_expansion,
        lexicographic_minimizers: match cli.minimizer_order.as_str() {
            "hash" => false,
            "lexicographic" => true,
            other => {
                eprintln!(
                    "Error: unknown --minimizer-order '{}'. Use 'hash' or 'lexicographic'.",
                    other
                );
                std::process::exit(1);
            }
        },
    };

    // Discover genome files
    let genome_paths = discover_genomes(&cli.input);
    if genome_paths.is_empty() {
        eprintln!(
            "Error: no genome FASTA files found in {}",
            cli.input.display()
        );
        std::process::exit(1);
    }
    eprintln!("Found {} genome files", genome_paths.len());

    // Run pipeline
    if let Err(e) = pipeline::run_allele_call(
        &genome_paths,
        &cli.schema,
        &cli.output,
        &config,
        cli.cds_input.as_deref(),
    ) {
        eprintln!("Error: {}", e);
        std::process::exit(1);
    }

    eprintln!("Done.");
}

/// Find all FASTA files in input directory.
fn discover_genomes(input_dir: &PathBuf) -> Vec<String> {
    let mut paths = Vec::new();

    if input_dir.is_file() {
        paths.push(input_dir.to_string_lossy().to_string());
        return paths;
    }

    if let Ok(entries) = std::fs::read_dir(input_dir) {
        for entry in entries.flatten() {
            let path = entry.path();
            if let Some(ext) = path.extension() {
                let ext = ext.to_string_lossy().to_lowercase();
                if matches!(ext.as_str(), "fasta" | "fa" | "fna" | "fas" | "fsa") {
                    paths.push(path.to_string_lossy().to_string());
                }
            }
        }
    }

    paths.sort();
    paths
}
