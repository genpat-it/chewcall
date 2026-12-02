//! Diagnose why the minimizer pre-filter misses a CDS for a given locus.
//!
//! Usage: diag_prefilter <schema_dir> <cds.fasta> <cds_id> <locus> [k w]
//!
//! Prints the query's minimizer count, the rank and similarity of every
//! representative of <locus> among all candidates, and the top-35 candidates.

use std::path::Path;

use chewcall::{cluster, parasail_ffi, schema, sw, translate};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (schema_dir, cds_fasta, cds_id, locus) = (&a[1], &a[2], &a[3], &a[4]);
    let k: usize = a.get(5).map(|s| s.parse().unwrap()).unwrap_or(5);
    let w: usize = a.get(6).map(|s| s.parse().unwrap()).unwrap_or(5);

    let mut loci: Vec<String> = std::fs::read_dir(Path::new(schema_dir).join("short"))
        .unwrap()
        .filter_map(|e| {
            let n = e.ok()?.file_name().to_string_lossy().to_string();
            n.strip_suffix("_short.fasta").map(str::to_string)
        })
        .collect();
    loci.sort();
    let sch = schema::load_schema(Path::new(schema_dir), &loci, 11);
    let reps = &sch.representatives;
    let target = loci.iter().position(|l| l == locus).expect("locus") as u32;

    let mut reader = needletail::parse_fastx_file(cds_fasta).unwrap();
    let mut prot = None;
    while let Some(Ok(r)) = reader.next() {
        let id = std::str::from_utf8(r.id())
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .to_string();
        if &id == cds_id {
            let dna: Vec<u8> = r.seq().iter().map(|b| b.to_ascii_uppercase()).collect();
            prot = translate::translate_cds(&dna, 11, true);
        }
    }
    let prot = prot.expect("cds not found / not translatable");
    let index = cluster::build_minimizer_index(reps, k, w);
    let (nq, ranked) = cluster::debug_rank_candidates(&prot, &index, k, w);
    println!(
        "query len={} minimizers={} candidates={}",
        prot.len(),
        nq,
        ranked.len()
    );
    for (rank, &(ri, cnt)) in ranked.iter().enumerate() {
        let r = &reps[ri];
        let is_t = r.locus_idx == target;
        if rank < 35 || is_t {
            let (sc, _, _) = parasail_ffi::sw_simd(&prot, &r.protein_seq);
            let bsr = sc as f64 / sw::self_score(&r.protein_seq) as f64;
            println!(
                "{}rank={:4} shared={:3} sim={:.3} BSR={:.3} len={} {} {}",
                if is_t { ">>" } else { "  " },
                rank + 1,
                cnt,
                cnt as f64 / nq as f64,
                bsr,
                r.protein_seq.len(),
                loci[r.locus_idx as usize],
                r.seq_id
            );
        }
    }
    for (ri, r) in reps.iter().enumerate() {
        if r.locus_idx == target && !ranked.iter().any(|&(x, _)| x == ri) {
            let (sc, _, _) = parasail_ffi::sw_simd(&prot, &r.protein_seq);
            let bsr = sc as f64 / sw::self_score(&r.protein_seq) as f64;
            println!(
                ">>NOT A CANDIDATE (0 shared minimizers) BSR={:.3} {}",
                bsr, r.seq_id
            );
        }
    }
}
