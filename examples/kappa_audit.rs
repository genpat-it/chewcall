//! Audit of the top-kappa candidate cap (Supplementary Section S4.3).
//!
//! Usage: kappa_audit <schema_dir> [kappa=30] [tau=0.2] [--exclude-inferred]
//!
//! For every schema allele, runs the runtime pre-filter (global index over all
//! representatives, MO >= tau, top-kappa by shared minimizers) and records whether
//! at least one representative of the allele's own locus is retained (a) without a
//! cap and (b) with the cap. Alleles retained in (a) but not in (b) are displaced
//! by representatives of other loci: the cross-locus effect outside the per-locus
//! wcr model.

use std::path::Path;

use chewcall::{cluster, schema, translate};
use rayon::prelude::*;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let schema_dir = Path::new(&a[1]);
    let kappa: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(30);
    let tau: f64 = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(0.2);
    let excl = a.iter().any(|s| s == "--exclude-inferred");

    let mut loci: Vec<String> = std::fs::read_dir(schema_dir.join("short"))
        .unwrap()
        .filter_map(|e| {
            let n = e.ok()?.file_name().to_string_lossy().to_string();
            n.strip_suffix("_short.fasta").map(str::to_string)
        })
        .collect();
    loci.sort();
    let sch = schema::load_schema(schema_dir, &loci, 11);
    let reps = &sch.representatives;
    let index = cluster::build_minimizer_index(reps, 5, 5);

    // (locus, allele protein) for every translatable allele
    let mut alleles: Vec<(u32, Vec<u8>)> = Vec::new();
    for (li, l) in loci.iter().enumerate() {
        let mut r = needletail::parse_fastx_file(schema_dir.join(format!("{l}.fasta"))).unwrap();
        while let Some(Ok(rec)) = r.next() {
            let id = String::from_utf8_lossy(rec.id()).to_string();
            if excl && id.contains('*') {
                continue;
            }
            let dna: Vec<u8> = rec.seq().iter().map(|b| b.to_ascii_uppercase()).collect();
            if let Some(p) = translate::translate_cds(&dna, 11, true) {
                alleles.push((li as u32, p));
            }
        }
    }

    let res: Vec<(u32, bool, bool)> = alleles
        .par_iter()
        .map(|(li, p)| {
            let own = |c: &Vec<usize>| c.iter().any(|&ri| reps[ri].locus_idx == *li);
            let unb = cluster::find_clusters_similarity(p, &index, 5, 5, tau, 0);
            let cap = cluster::find_clusters_similarity(p, &index, 5, 5, tau, kappa);
            (*li, own(&unb), own(&cap))
        })
        .collect();

    let n = res.len();
    let miss_tau = res.iter().filter(|r| !r.1).count();
    let displaced: Vec<u32> = res.iter().filter(|r| r.1 && !r.2).map(|r| r.0).collect();
    let mut dl = displaced.clone();
    dl.sort_unstable();
    dl.dedup();
    let mut tl: Vec<u32> = res.iter().filter(|r| !r.1).map(|r| r.0).collect();
    tl.sort_unstable();
    tl.dedup();
    println!(
        "schema={} loci={} alleles={} kappa={} tau={} | below_tau: {} alleles in {} loci | displaced_by_kappa: {} alleles ({:.4}%) in {} loci",
        schema_dir.display(),
        loci.len(),
        n,
        kappa,
        tau,
        miss_tau,
        tl.len(),
        displaced.len(),
        100.0 * displaced.len() as f64 / n as f64,
        dl.len()
    );
    for l in dl.iter().take(20) {
        let c = displaced.iter().filter(|&&x| x == *l).count();
        println!("  displaced locus {} alleles={}", loci[*l as usize], c);
    }
}
