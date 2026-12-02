//! Output generation: write results_alleles.tsv, results_statistics.tsv, etc.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::types::*;

/// Write the allelic profile matrix (results_alleles.tsv).
///
/// Format:
/// - Header: FILE\tlocus1\tlocus2\t...
/// - Rows: genome_path\tallele_or_class\t...
pub fn write_alleles_tsv(
    output_path: &Path,
    genome_names: &[String],
    locus_names: &[String],
    // results[genome_idx][locus_idx]
    results: &[Vec<LocusResult>],
    inferred: &rustc_hash::FxHashSet<(u32, u32)>,
) -> std::io::Result<()> {
    let file = File::create(output_path)?;
    let mut w = BufWriter::new(file);

    // Header
    write!(w, "FILE")?;
    for locus in locus_names {
        write!(w, "\t{}", locus)?;
    }
    writeln!(w)?;

    // Rows (formatted in parallel, written in order)
    write_rows_parallel(&mut w, genome_names, |genome_idx, buf| {
        for locus_idx in 0..locus_names.len() {
            let result = &results[genome_idx][locus_idx];
            buf.push(b'\t');
            push_allele_cell(buf, result, locus_idx as u32, inferred);
        }
    })?;

    Ok(())
}

/// Genomes formatted per parallel window: bounds the memory held by formatted
/// rows (a full matrix can be hundreds of MB) while keeping all cores busy.
const ROW_WINDOW: usize = 256;

/// Format one row per genome in parallel ("name" + caller cells + "\n") and
/// write the rows in genome order, window by window, so the file is
/// byte-identical to a sequential write.
fn write_rows_parallel<W, F>(w: &mut W, genome_names: &[String], fill: F) -> std::io::Result<()>
where
    W: Write,
    F: Fn(usize, &mut Vec<u8>) + Sync,
{
    use rayon::prelude::*;
    for start in (0..genome_names.len()).step_by(ROW_WINDOW) {
        let end = (start + ROW_WINDOW).min(genome_names.len());
        let rows: Vec<Vec<u8>> = (start..end)
            .into_par_iter()
            .map(|genome_idx| {
                let mut buf = Vec::with_capacity(64 * 1024);
                buf.extend_from_slice(genome_names[genome_idx].as_bytes());
                fill(genome_idx, &mut buf);
                buf.push(b'\n');
                buf
            })
            .collect();
        for row in rows {
            w.write_all(&row)?;
        }
    }
    Ok(())
}

#[inline]
fn push_u32(buf: &mut Vec<u8>, v: u32) {
    let mut tmp = itoa_buf(v);
    buf.extend_from_slice(tmp.as_bytes_mut());
}

/// Minimal integer formatter (avoids a String allocation per cell).
struct ItoaBuf {
    bytes: [u8; 10],
    start: usize,
}

impl ItoaBuf {
    fn as_bytes_mut(&mut self) -> &[u8] {
        &self.bytes[self.start..]
    }
}

#[inline]
fn itoa_buf(mut v: u32) -> ItoaBuf {
    let mut bytes = [0u8; 10];
    let mut i = 10;
    loop {
        i -= 1;
        bytes[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    ItoaBuf { bytes, start: i }
}

/// Byte-for-byte equivalent of `format_allele_cell`, written into `buf`.
#[inline]
fn push_allele_cell(
    buf: &mut Vec<u8>,
    result: &LocusResult,
    locus_idx: u32,
    inferred: &rustc_hash::FxHashSet<(u32, u32)>,
) {
    match result.class {
        Classification::EXC => match result.allele_id {
            Some(id) => {
                if inferred.contains(&(locus_idx, id)) {
                    buf.push(b'*');
                }
                push_u32(buf, id);
            }
            None => buf.extend_from_slice(b"EXC"),
        },
        Classification::INF => match result.allele_id {
            Some(id) => {
                buf.extend_from_slice(b"INF-");
                push_u32(buf, id);
            }
            None => buf.extend_from_slice(b"INF"),
        },
        other => buf.extend_from_slice(other.as_str().as_bytes()),
    }
}

/// Format one cell of the allelic matrix.
/// `inferred` tracks alleles that were inferred (had `*` prefix in schema);
/// novel alleles created during this run are also marked with `*`.
#[cfg_attr(not(test), allow(dead_code))]
fn format_allele_cell(
    result: &LocusResult,
    locus_idx: u32,
    inferred: &rustc_hash::FxHashSet<(u32, u32)>,
) -> String {
    match result.class {
        Classification::EXC => {
            if let Some(id) = result.allele_id {
                // Only mark with '*' if the allele was already inferred in the schema
                // (had '*' prefix in the schema FASTA header).
                // Novel alleles discovered during this run are NOT marked with '*'
                // (matching Python chewBBACA behavior for non-Chewie-NS schemas).
                let is_inferred = inferred.contains(&(locus_idx, id));
                if is_inferred {
                    format!("*{}", id)
                } else {
                    format!("{}", id)
                }
            } else {
                "EXC".to_string()
            }
        }
        Classification::INF => {
            if let Some(id) = result.allele_id {
                format!("INF-{}", id)
            } else {
                "INF".to_string()
            }
        }
        other => other.as_str().to_string(),
    }
}

/// Write results_statistics.tsv.
///
/// Counts of each classification per genome.
pub fn write_statistics_tsv(
    output_path: &Path,
    genome_names: &[String],
    _locus_names: &[String],
    results: &[Vec<LocusResult>],
) -> std::io::Result<()> {
    let file = File::create(output_path)?;
    let mut w = BufWriter::new(file);

    let classes = [
        Classification::EXC,
        Classification::INF,
        Classification::PLOT3,
        Classification::PLOT5,
        Classification::LOTSC,
        Classification::NIPH,
        Classification::NIPHEM,
        Classification::ALM,
        Classification::ASM,
        Classification::PAMA,
        Classification::LNF,
    ];

    // Header
    write!(w, "FILE")?;
    for cls in &classes {
        write!(w, "\t{}", cls.as_str())?;
    }
    writeln!(w)?;

    // Rows: one pass per genome, in parallel
    write_rows_parallel(&mut w, genome_names, |genome_idx, buf| {
        let mut counts = [0u32; 11];
        for r in &results[genome_idx] {
            if let Some(slot) = classes.iter().position(|c| *c == r.class) {
                counts[slot] += 1;
            }
        }
        for c in counts {
            buf.push(b'\t');
            push_u32(buf, c);
        }
    })?;

    Ok(())
}

/// Write loci_summary_stats.tsv.
///
/// Counts of each classification per locus.
pub fn write_loci_summary(
    output_path: &Path,
    locus_names: &[String],
    results: &[Vec<LocusResult>],
) -> std::io::Result<()> {
    let file = File::create(output_path)?;
    let mut w = BufWriter::new(file);

    let classes = [
        Classification::EXC,
        Classification::INF,
        Classification::PLOT3,
        Classification::PLOT5,
        Classification::LOTSC,
        Classification::NIPH,
        Classification::NIPHEM,
        Classification::ALM,
        Classification::ASM,
        Classification::PAMA,
        Classification::LNF,
    ];

    // Header
    write!(w, "Locus")?;
    for cls in &classes {
        write!(w, "\t{}", cls.as_str())?;
    }
    writeln!(w)?;

    // One row-major pass (genome by genome) instead of one strided column scan
    // per class; partial counts are summed in parallel.
    use rayon::prelude::*;
    let n_loci = locus_names.len();
    let counts: Vec<[u32; 11]> = results
        .par_iter()
        .fold(
            || vec![[0u32; 11]; n_loci],
            |mut acc, genome| {
                for (locus_idx, r) in genome.iter().enumerate().take(n_loci) {
                    if let Some(slot) = classes.iter().position(|c| *c == r.class) {
                        acc[locus_idx][slot] += 1;
                    }
                }
                acc
            },
        )
        .reduce(
            || vec![[0u32; 11]; n_loci],
            |mut a, b| {
                for (x, y) in a.iter_mut().zip(b.iter()) {
                    for i in 0..11 {
                        x[i] += y[i];
                    }
                }
                a
            },
        );

    for (locus_idx, locus_name) in locus_names.iter().enumerate() {
        write!(w, "{}", locus_name)?;
        for c in counts[locus_idx] {
            write!(w, "\t{}", c)?;
        }
        writeln!(w)?;
    }

    Ok(())
}

/// Write novel alleles FASTA.
pub fn write_novel_alleles(
    output_path: &Path,
    novel_alleles: &[(String, Vec<u8>)], // (header, dna_seq)
) -> std::io::Result<()> {
    let file = File::create(output_path)?;
    let mut w = BufWriter::new(file);

    for (header, seq) in novel_alleles {
        writeln!(w, ">{}", header)?;
        // Write sequence in 80-char lines
        for chunk in seq.chunks(80) {
            w.write_all(chunk)?;
            writeln!(w)?;
        }
    }

    Ok(())
}

/// Write results_contigsInfo.tsv from `n` row producers: `fill(i, buf)` appends
/// the complete lines (zero or more) of producer `i`. Producers are formatted in
/// parallel, window by window, and written in index order.
pub fn write_contigs_info_rows<F>(output_path: &Path, n: usize, fill: F) -> std::io::Result<()>
where
    F: Fn(usize, &mut Vec<u8>) + Sync,
{
    use rayon::prelude::*;
    let file = File::create(output_path)?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "Genome\tContig\tLocus\tStart\tStop\tStrand\tCDS_Length\tClassification"
    )?;
    const WINDOW: usize = 1 << 16;
    const CHUNK: usize = 512;
    for start in (0..n).step_by(WINDOW) {
        let end = (start + WINDOW).min(n);
        let chunks: Vec<Vec<u8>> = (start..end)
            .step_by(CHUNK)
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|c| {
                let mut buf = Vec::new();
                for i in c..(c + CHUNK).min(end) {
                    fill(i, &mut buf);
                }
                buf
            })
            .collect();
        for chunk in chunks {
            w.write_all(&chunk)?;
        }
    }
    Ok(())
}

/// Write results_contigsInfo.tsv (CDS coordinates for valid matches).
pub fn write_contigs_info(output_path: &Path, contigs_info: &[ContigInfo]) -> std::io::Result<()> {
    let file = File::create(output_path)?;
    let mut w = BufWriter::new(file);

    writeln!(
        w,
        "Genome\tContig\tLocus\tStart\tStop\tStrand\tCDS_Length\tClassification"
    )?;

    use rayon::prelude::*;
    // Formatted window by window (bounded memory), chunks in parallel, in order.
    for window in contigs_info.chunks(1 << 20) {
        let chunks: Vec<Vec<u8>> = window
            .par_chunks(16 * 1024)
            .map(|chunk| {
                let mut buf = Vec::with_capacity(chunk.len() * 96);
                for info in chunk {
                    writeln!(
                        buf,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        info.genome,
                        info.contig,
                        info.locus,
                        info.start,
                        info.stop,
                        info.strand,
                        info.cds_length,
                        info.class.as_str()
                    )
                    .expect("write to Vec cannot fail");
                }
                buf
            })
            .collect();
        for chunk in chunks {
            w.write_all(&chunk)?;
        }
    }

    Ok(())
}

/// Write CRC32-hashed allelic profile (results_alleles_hashed.tsv).
/// Each allele ID is replaced with CRC32 hash of its DNA sequence.
/// Non-allele classes (LNF, NIPH, etc.) are kept as-is.
pub fn write_alleles_hashed_tsv(
    output_path: &Path,
    genome_names: &[String],
    locus_names: &[String],
    results: &[Vec<LocusResult>],
    allele_crc32: &rustc_hash::FxHashMap<(u32, u32), u32>,
) -> std::io::Result<()> {
    let file = File::create(output_path)?;
    let mut w = BufWriter::new(file);

    // Header
    write!(w, "FILE")?;
    for locus in locus_names {
        write!(w, "\t{}", locus)?;
    }
    writeln!(w)?;

    // Rows (formatted in parallel, written in order)
    write_rows_parallel(&mut w, genome_names, |genome_idx, buf| {
        for locus_idx in 0..locus_names.len() {
            let result = &results[genome_idx][locus_idx];
            buf.push(b'\t');
            push_hashed_cell(buf, result, locus_idx as u32, allele_crc32);
        }
    })?;

    Ok(())
}

/// Byte-for-byte equivalent of `format_hashed_cell`, written into `buf`.
#[inline]
fn push_hashed_cell(
    buf: &mut Vec<u8>,
    result: &LocusResult,
    locus_idx: u32,
    allele_crc32: &rustc_hash::FxHashMap<(u32, u32), u32>,
) {
    match result.class {
        Classification::EXC | Classification::INF => match result.allele_id {
            Some(id) => match allele_crc32.get(&(locus_idx, id)) {
                Some(&crc) => push_u32(buf, crc),
                None => push_u32(buf, id),
            },
            None => buf.push(b'-'),
        },
        _ => buf.push(b'-'),
    }
}

/// Format a hashed cell: if allele has a CRC32 from DNA sequence, use it.
/// For class labels (LNF, NIPH, etc.), output "-" (matching Python chewBBACA).
#[cfg_attr(not(test), allow(dead_code))]
fn format_hashed_cell(
    result: &LocusResult,
    locus_idx: u32,
    allele_crc32: &rustc_hash::FxHashMap<(u32, u32), u32>,
) -> String {
    match result.class {
        Classification::EXC | Classification::INF => {
            if let Some(id) = result.allele_id {
                if let Some(&crc) = allele_crc32.get(&(locus_idx, id)) {
                    format!("{}", crc)
                } else {
                    // Fallback: just output the ID
                    format!("{}", id)
                }
            } else {
                "-".to_string()
            }
        }
        _ => "-".to_string(),
    }
}

/// Append novel alleles to the schema FASTA files in place.
///
/// For each novel allele, finds the corresponding locus FASTA file and appends
/// the DNA sequence with a header `>locus_name_*N` (where N is the next allele ID,
/// `*` prefix indicates inferred allele, matching chewBBACA convention).
pub fn update_schema_fasta(
    schema_dir: &Path,
    novel_alleles: &[(String, Vec<u8>)], // (header, dna_seq) — header is "locus_cdsid"
    loci_list: &[String],
) -> std::io::Result<()> {
    use std::collections::HashMap;

    if novel_alleles.is_empty() {
        return Ok(());
    }

    // Group novel alleles by locus name
    let mut by_locus: HashMap<&str, Vec<&Vec<u8>>> = HashMap::new();
    for (header, seq) in novel_alleles {
        // Header format: "locus_name_cdsid" — find which locus matches
        for locus_name in loci_list {
            if header.starts_with(locus_name)
                && header.as_bytes().get(locus_name.len()) == Some(&b'_')
            {
                by_locus.entry(locus_name.as_str()).or_default().push(seq);
                break;
            }
        }
    }

    // For each locus, find the max allele ID and append
    for (locus_name, seqs) in &by_locus {
        let fasta_path = schema_dir.join(format!("{}.fasta", locus_name));
        if !fasta_path.exists() {
            eprintln!(
                "[Schema] Warning: {} not found, skipping",
                fasta_path.display()
            );
            continue;
        }

        // Find max allele ID in existing FASTA
        let mut max_id: u32 = 0;
        let content = std::fs::read_to_string(&fasta_path)?;
        for line in content.lines() {
            if let Some(header) = line.strip_prefix('>') {
                // Header format: "locus_name_N" or "locus_name_*N"
                let suffix = header
                    .strip_prefix(locus_name)
                    .and_then(|s| s.strip_prefix('_'));
                if let Some(id_str) = suffix {
                    let id_str = id_str.trim_start_matches('*');
                    if let Ok(id) = id_str.parse::<u32>() {
                        max_id = max_id.max(id);
                    }
                }
            }
        }

        // Append novel alleles
        let file = std::fs::OpenOptions::new().append(true).open(&fasta_path)?;
        let mut w = BufWriter::new(file);
        let mut next_id = max_id + 1;
        for seq in seqs {
            writeln!(w, ">{}_{}", locus_name, next_id)?;
            for chunk in seq.chunks(80) {
                w.write_all(chunk)?;
                writeln!(w)?;
            }
            next_id += 1;
        }
    }

    Ok(())
}

/// Info for one CDS-locus match (for contigsInfo output).
#[derive(Debug)]
pub struct ContigInfo {
    pub genome: String,
    pub contig: String,
    pub locus: String,
    pub start: u32,
    pub stop: u32,
    pub strand: i8,
    pub cds_length: u32,
    pub class: Classification,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all_results() -> Vec<LocusResult> {
        let classes = [
            Classification::EXC,
            Classification::INF,
            Classification::PLOT3,
            Classification::PLOT5,
            Classification::LOTSC,
            Classification::NIPH,
            Classification::NIPHEM,
            Classification::ALM,
            Classification::ASM,
            Classification::PAMA,
            Classification::LNF,
        ];
        let mut v = Vec::new();
        for c in classes {
            for id in [None, Some(0u32), Some(7), Some(123456), Some(u32::MAX)] {
                v.push(LocusResult {
                    class: c,
                    allele_id: id,
                    is_novel: false,
                    dna_hash: None,
                    matches: Vec::new(),
                });
            }
        }
        v
    }

    #[test]
    fn push_cells_match_format_cells() {
        let mut inferred = rustc_hash::FxHashSet::default();
        inferred.insert((3u32, 7u32));
        let mut crc = rustc_hash::FxHashMap::default();
        crc.insert((3u32, 7u32), 4294967295u32);
        crc.insert((3u32, 0u32), 0u32);
        for r in all_results() {
            for locus in [0u32, 3] {
                let mut b = Vec::new();
                push_allele_cell(&mut b, &r, locus, &inferred);
                assert_eq!(b, format_allele_cell(&r, locus, &inferred).into_bytes());
                let mut b = Vec::new();
                push_hashed_cell(&mut b, &r, locus, &crc);
                assert_eq!(b, format_hashed_cell(&r, locus, &crc).into_bytes());
            }
        }
    }
}
