//! FFI bindings to parasail for SIMD-accelerated Smith-Waterman alignment.
//!
//! parasail provides highly optimized SW implementations using SSE4.1, AVX2,
//! and AVX-512 striped algorithms that auto-detect the best instruction set.

use std::os::raw::{c_char, c_int};

// --- C types ---

#[repr(C)]
pub struct ParasailResult {
    _private: [u8; 0],
}

#[repr(C)]
pub struct ParasailMatrix {
    _private: [u8; 0],
}

// --- C function declarations ---

#[link(name = "parasail")]
extern "C" {
    fn parasail_matrix_lookup(name: *const c_char) -> *const ParasailMatrix;

    fn parasail_sw_striped_sat(
        s1: *const c_char,
        s1_len: c_int,
        s2: *const c_char,
        s2_len: c_int,
        open: c_int,
        gap: c_int,
        matrix: *const ParasailMatrix,
    ) -> *mut ParasailResult;

    fn parasail_result_get_score(result: *const ParasailResult) -> c_int;
    fn parasail_result_get_end_query(result: *const ParasailResult) -> c_int;
    fn parasail_result_get_end_ref(result: *const ParasailResult) -> c_int;
    fn parasail_result_free(result: *mut ParasailResult);
}

// --- Safe wrapper ---

/// Thread-safe reference to the BLOSUM62 matrix (parasail matrices are static).
static BLOSUM62_PTR: std::sync::OnceLock<usize> = std::sync::OnceLock::new();

fn get_blosum62() -> *const ParasailMatrix {
    let ptr = *BLOSUM62_PTR.get_or_init(|| {
        let name = b"blosum62\0";
        let ptr = unsafe { parasail_matrix_lookup(name.as_ptr() as *const c_char) };
        assert!(
            !ptr.is_null(),
            "Failed to load BLOSUM62 matrix from parasail"
        );
        ptr as usize
    });
    ptr as *const ParasailMatrix
}

/// SIMD-accelerated Smith-Waterman using parasail.
/// Returns (score, query_end_1based, target_end_1based).
/// Uses the striped algorithm with automatic SIMD width selection (AVX2/SSE4.1).
#[inline]
pub fn sw_simd(query: &[u8], target: &[u8]) -> (i32, u32, u32) {
    if query.is_empty() || target.is_empty() {
        return (0, 0, 0);
    }

    let matrix = get_blosum62();

    let result = unsafe {
        parasail_sw_striped_sat(
            query.as_ptr() as *const c_char,
            query.len() as c_int,
            target.as_ptr() as *const c_char,
            target.len() as c_int,
            11,
            1, // gap_open, gap_extend (BLAST defaults)
            matrix,
        )
    };

    if result.is_null() {
        return (0, 0, 0);
    }

    let score = unsafe { parasail_result_get_score(result) };
    let end_query = unsafe { parasail_result_get_end_query(result) }; // 0-based
    let end_ref = unsafe { parasail_result_get_end_ref(result) }; // 0-based

    unsafe { parasail_result_free(result) };

    (score, (end_query + 1) as u32, (end_ref + 1) as u32) // convert to 1-based
}

/// Per-byte maximum substitution score, clamped at 0, under the exact scoring
/// parasail uses (BLOSUM62 with its own character mapping). Derived from parasail
/// itself: a local alignment of two single residues scores max(0, s(a, b)).
/// Indexed as [query byte] for the row maximum and [target byte] for the column
/// maximum (identical for a symmetric matrix, kept separate for rigour).
struct ScoreBounds {
    row_max: [i32; 256],
    col_max: [i32; 256],
}

static SCORE_BOUNDS: std::sync::OnceLock<ScoreBounds> = std::sync::OnceLock::new();

fn score_bounds() -> &'static ScoreBounds {
    SCORE_BOUNDS.get_or_init(|| {
        let mut row_max = [0i32; 256];
        let mut col_max = [0i32; 256];
        // Translated proteins only contain ASCII; probe all 7-bit bytes and give
        // every other byte the global maximum so the bound stays valid.
        let mut global = 0i32;
        for a in 1u8..=127 {
            for b in 1u8..=127 {
                let (s, _, _) = sw_simd(&[a], &[b]);
                row_max[a as usize] = row_max[a as usize].max(s);
                col_max[b as usize] = col_max[b as usize].max(s);
                global = global.max(s);
            }
        }
        for c in 128..256 {
            row_max[c] = global;
            col_max[c] = global;
        }
        row_max[0] = global;
        col_max[0] = global;
        ScoreBounds { row_max, col_max }
    })
}

/// Upper bound on any local-alignment score of `query` against any target:
/// every aligned pair contributes at most the row maximum of its query residue,
/// gaps only subtract, and each query position is used at most once.
#[inline]
pub fn query_score_upper_bound(query: &[u8]) -> i32 {
    let b = score_bounds();
    query.iter().map(|&c| b.row_max[c as usize]).sum()
}

/// Same bound from the target side (column maxima).
#[inline]
pub fn target_score_upper_bound(target: &[u8]) -> i32 {
    let b = score_bounds();
    target.iter().map(|&c| b.col_max[c as usize]).sum()
}

/// SIMD SW with full position tracking (score, query_start/end, target_start/end).
///
/// Computes target_start by reverse-aligning from the end positions.
/// Only use this when you need start positions (e.g., PLOT3/PLOT5 detection).
pub fn sw_simd_full(query: &[u8], target: &[u8]) -> (i32, u32, u32, u32, u32) {
    let (score, query_end, target_end) = sw_simd(query, target);
    if score <= 0 {
        return (0, 0, 0, 0, 0);
    }

    // To find start positions: reverse both sequences up to the end positions,
    // re-align, and the end positions of the reverse alignment give us the starts.
    let qe = query_end as usize;
    let te = target_end as usize;

    let mut q_rev: Vec<u8> = query[..qe].to_vec();
    q_rev.reverse();
    let mut t_rev: Vec<u8> = target[..te].to_vec();
    t_rev.reverse();

    let (_, rev_qend, rev_tend) = sw_simd(&q_rev, &t_rev);

    // Start positions in original orientation
    let query_start = qe as u32 - rev_qend + 1;
    let target_start = te as u32 - rev_tend + 1;

    (score, query_start, query_end, target_start, target_end)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_identical() {
        let seq = b"ACDEFGHIKLMNPQ";
        let (score, qend, tend) = sw_simd(seq, seq);
        assert!(score > 0);
        assert_eq!(qend, 14);
        assert_eq!(tend, 14);
    }

    #[test]
    fn test_self_score_matches_rust() {
        let seq = b"ACDEFGHIKLMNPQ";
        let (score, _, _) = sw_simd(seq, seq);
        let rust_score = crate::sw::self_score(seq);
        assert_eq!(score, rust_score, "parasail vs Rust self-score mismatch");
    }

    #[test]
    fn test_score_upper_bound_holds() {
        // The bound must never be below the real score, including odd residues.
        let seqs: [&[u8]; 6] = [
            b"ACDEFGHIKLMNPQRSTVWY",
            b"MKKLLPTAAAGLLLLAAQPAMA",
            b"XXXXWWWWCCCC",
            b"MSTNPKPQRKTKRNTNRRPQDVKFPGG*",
            b"BZJUOX",
            b"W",
        ];
        for q in seqs {
            for t in seqs {
                let (s, _, _) = sw_simd(q, t);
                assert!(s <= query_score_upper_bound(q), "query bound violated");
                assert!(s <= target_score_upper_bound(t), "target bound violated");
            }
            let (selfs, _, _) = sw_simd(q, q);
            assert!(selfs <= query_score_upper_bound(q));
        }
    }

    #[test]
    fn test_full_positions() {
        let query = b"ACDEFGHIKLMNPQ";
        let target = b"XXXXXACDEFGHIKLMNPQYYYYY";
        let (score, qs, qe, ts, te) = sw_simd_full(query, target);
        assert!(score > 0);
        assert_eq!(qs, 1);
        assert_eq!(qe, 14);
        assert_eq!(ts, 6); // target starts at position 6
        assert_eq!(te, 19); // target ends at position 19
    }
}
