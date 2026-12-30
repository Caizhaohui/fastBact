use super::*;

fn compute_forward_kmers(seq: &[u8], out: &mut Vec<u64>) {
    let n_win = seq.len() + 1 - ENGINE_C_K;
    out.clear();
    out.resize(n_win, 0u64);
    let mut fwd = 0u64;
    for &b in &seq[..ENGINE_C_K] {
        fwd = (fwd << 2) | (ASCII_TO_2BIT[b as usize] as u64);
    }
    out[0] = fwd;
    for s in 1..n_win {
        let b = ASCII_TO_2BIT[seq[s + ENGINE_C_K - 1] as usize] as u64;
        fwd = ((fwd << 2) | b) & KMER_MASK_31;
        out[s] = fwd;
    }
}

/// Returns `Some(code)` when exactly one alternative 2-bit substitution at
/// base `p` makes every covering k-mer window `[lo..=hi]` solid.
#[inline]
fn unique_valid_substitution(
    table: &KmerTable,
    seq: &[u8],
    fwd_kmers: &[u64],
    p: usize,
    lo: usize,
    hi: usize,
) -> Option<u8> {
    let cur_code = ASCII_TO_2BIT[seq[p] as usize];
    let mut valid_count = 0u8;
    let mut valid_code = 0u8;
    for cand in 0..4u8 {
        if cand == cur_code {
            continue;
        }
        let mut ok = true;
        for (s, &kmer) in fwd_kmers.iter().enumerate().take(hi + 1).skip(lo) {
            let shift = 2 * (ENGINE_C_K - 1 - (p - s));
            let clear = !(3u64 << shift);
            let x = (kmer & clear) | ((cand as u64) << shift);
            if !table.is_solid_kmer(x) {
                ok = false;
                break;
            }
        }
        if ok {
            valid_count += 1;
            valid_code = cand;
            if valid_count > 1 {
                break;
            }
        }
    }
    if valid_count == 1 {
        Some(valid_code)
    } else {
        None
    }
}

/// Applies the accepted substitution at base `p`: writes the ASCII base,
/// updates the rolling forward k-mers, and marks the covering windows solid.
#[inline]
fn apply_substitution(
    seq: &mut [u8],
    fwd_kmers: &mut [u64],
    solid_arr: &mut [bool],
    p: usize,
    lo: usize,
    hi: usize,
    code: u8,
) {
    seq[p] = crate::common::bitseq::TWO_BIT_TO_ASCII[code as usize];
    for s in lo..=hi {
        let shift = 2 * (ENGINE_C_K - 1 - (p - s));
        let clear = !(3u64 << shift);
        fwd_kmers[s] = (fwd_kmers[s] & clear) | ((code as u64) << shift);
        solid_arr[s] = true;
    }
}

pub(super) fn correct_arena(
    arena: &mut BitSeqArena,
    table: &KmerTable,
    arena_mask: Option<&ArenaLowQBits>,
    corrected_bases: &mut usize,
    lowq_corrected_bases: &mut usize,
    modified_reads: &mut usize,
) {
    let mut seq: Vec<u8> = Vec::with_capacity(512);
    let mut orig_kmers: Vec<u64> = Vec::new();
    let mut orig_solid: Vec<bool> = Vec::new();
    let mut fwd_kmers: Vec<u64> = Vec::new();
    let mut solid_arr: Vec<bool> = Vec::new();

    for id in 0..arena.len() as u32 {
        let len = arena.get_len(id) as usize;
        if len < ENGINE_C_K {
            continue;
        }
        arena.extract_ascii_into(id, &mut seq);
        if !seq.iter().all(|&b| is_acgt_ascii(b)) {
            // Ingest guarantees ACGT; skip defensively without touching.
            continue;
        }

        if let Some(bits) = arena_mask {
            // ---------------- Q-aware Phase A (low-Q positions ONLY) ----------------
            // Low-Q positions (Q < 20) are evaluated first with a bilateral
            // immutable `orig_solid` 3-kmer anchor. Anchors are checked
            // strictly against the immutable `orig_solid` to prevent
            // self-generated cascading edits within and across passes.
            // Phase B below then repairs eligible high-Q positions; the two
            // phases together keep `corrected_bases` complete while
            // `lowq_corrected_bases` isolates the low-Q contribution.
            compute_forward_kmers(&seq, &mut orig_kmers);
            let n_win = orig_kmers.len();
            orig_solid.clear();
            orig_solid.extend(orig_kmers.iter().map(|&k| table.is_solid_kmer(k)));

            let gpos_base = arena.offsets[id as usize] as usize;
            let solid_min = table.solid_min();
            let mut read_changed = false;
            // Repeat a few times to handle adjacent low-Q errors whose
            // covering k-mers become solid only after a neighboring repair.
            for _pass in 0..4 {
                compute_forward_kmers(&seq, &mut fwd_kmers);
                solid_arr.clear();
                solid_arr.extend(fwd_kmers.iter().map(|&k| table.is_solid_kmer(k)));
                let mut changed_this_pass = false;

                for p in 0..len {
                    // Phase A evaluates ONLY low-Q positions.
                    if !bits.is_low_q(gpos_base + p) {
                        continue;
                    }
                    let lo = if p >= ENGINE_C_K - 1 {
                        p + 1 - ENGINE_C_K
                    } else {
                        0
                    };
                    let hi = p.min(len - ENGINE_C_K);
                    if lo > hi {
                        continue;
                    }
                    // Never overwrite a base supported by an already-solid
                    // original 31-mer, and never touch a base whose covering
                    // k-mers are all currently solid.
                    if (lo..=hi).any(|s| orig_solid[s]) {
                        continue;
                    }
                    if (lo..=hi).all(|s| solid_arr[s]) {
                        continue;
                    }
                    // Bilateral 3-kmer solid anchor strictly against the
                    // immutable `orig_solid`: either the three downstream
                    // k-mers (which do not cover p, so a substitution at p
                    // cannot repair them) or the three upstream k-mers must
                    // be solid in the original read. The upstream arm
                    // eliminates the 33 bp 3'-tail blind spot.
                    let has_downstream = hi + 3 < n_win
                        && orig_solid[hi + 1]
                        && orig_solid[hi + 2]
                        && orig_solid[hi + 3];
                    let has_upstream =
                        lo >= 3 && orig_solid[lo - 1] && orig_solid[lo - 2] && orig_solid[lo - 3];
                    if !(has_downstream || has_upstream) {
                        continue;
                    }

                    if let Some(valid_code) =
                        unique_valid_substitution(table, &seq, &fwd_kmers, p, lo, hi)
                    {
                        apply_substitution(
                            &mut seq,
                            &mut fwd_kmers,
                            &mut solid_arr,
                            p,
                            lo,
                            hi,
                            valid_code,
                        );
                        *corrected_bases += 1;
                        *lowq_corrected_bases += 1;
                        read_changed = true;
                        changed_this_pass = true;
                    }
                }
                if !changed_this_pass {
                    break;
                }
            }

            // ---------------- Q-aware Phase B (high-Q positions ONLY) ----------------
            // Immediately after Phase A: repairs isolated high-Q errors whose
            // covering k-mers all fail the dual-signal/Phase-B-veto guards.
            // Guards, in order: the position must be high-Q; no covering
            // k-mer may be solid in the immutable original read; no covering
            // k-mer may carry a strong all-HQ corroboration count
            // (`is_phase_b_vetoed`, independent of strand balance, so true
            // strand-biased high-Q alleles are protected); the covering
            // k-mers must not already be all solid; and a downstream-only
            // immutable `orig_solid` 3-kmer anchor must exist (the anchor
            // k-mers do not cover p, so the edit cannot repair them).
            for _pass in 0..4 {
                compute_forward_kmers(&seq, &mut fwd_kmers);
                solid_arr.clear();
                solid_arr.extend(fwd_kmers.iter().map(|&k| table.is_solid_kmer(k)));
                let mut changed_this_pass = false;

                for p in 0..len {
                    // Phase B evaluates ONLY high-Q positions.
                    if bits.is_low_q(gpos_base + p) {
                        continue;
                    }
                    let lo = if p >= ENGINE_C_K - 1 {
                        p + 1 - ENGINE_C_K
                    } else {
                        0
                    };
                    let hi = p.min(len - ENGINE_C_K);
                    if lo > hi {
                        continue;
                    }
                    // Never overwrite a base supported by an already-solid
                    // original 31-mer.
                    if (lo..=hi).any(|s| orig_solid[s]) {
                        continue;
                    }
                    // Phase B corroboration veto: any covering original
                    // k-mer with `hq_cnt >= max(solid_min / 2, 2)` vetoes
                    // the edit.
                    if (lo..=hi).any(|s| table.is_phase_b_vetoed(orig_kmers[s], solid_min)) {
                        continue;
                    }
                    // Never touch a base whose covering k-mers are all
                    // currently solid.
                    if (lo..=hi).all(|s| solid_arr[s]) {
                        continue;
                    }
                    // Downstream-only immutable 3-kmer solid anchor against
                    // `orig_solid`: the next three k-mers must exist and be
                    // solid in the original read.
                    if hi + 3 >= n_win
                        || !orig_solid[hi + 1]
                        || !orig_solid[hi + 2]
                        || !orig_solid[hi + 3]
                    {
                        continue;
                    }

                    if let Some(valid_code) =
                        unique_valid_substitution(table, &seq, &fwd_kmers, p, lo, hi)
                    {
                        apply_substitution(
                            &mut seq,
                            &mut fwd_kmers,
                            &mut solid_arr,
                            p,
                            lo,
                            hi,
                            valid_code,
                        );
                        *corrected_bases += 1;
                        read_changed = true;
                        changed_this_pass = true;
                    }
                }
                if !changed_this_pass {
                    break;
                }
            }
            if read_changed {
                arena
                    .overwrite_seq_checked(id, &seq)
                    .expect("Stage 1 writes length-preserving ACGT substitutions");
                *modified_reads += 1;
            }
        } else {
            // ---------------- Exact legacy anchor-and-extend loop ----------------
            compute_forward_kmers(&seq, &mut orig_kmers);
            let n_win = orig_kmers.len();
            orig_solid.clear();
            orig_solid.extend(orig_kmers.iter().map(|&k| table.is_solid_kmer(k)));

            let mut read_changed = false;
            // Repeat a few times to handle adjacent errors whose downstream
            // k-mers become solid only after a neighboring correction.
            for _pass in 0..4 {
                compute_forward_kmers(&seq, &mut fwd_kmers);
                solid_arr.clear();
                solid_arr.extend(fwd_kmers.iter().map(|&k| table.is_solid_kmer(k)));
                let mut changed_this_pass = false;

                for p in 0..len {
                    let lo = if p >= ENGINE_C_K - 1 {
                        p + 1 - ENGINE_C_K
                    } else {
                        0
                    };
                    let hi = p.min(len - ENGINE_C_K);
                    if lo > hi {
                        continue;
                    }
                    // Never overwrite a base supported by an already-solid
                    // original 31-mer, and never touch a base whose covering
                    // k-mers are all currently solid.
                    if (lo..=hi).any(|s| orig_solid[s]) {
                        continue;
                    }
                    if (lo..=hi).all(|s| solid_arr[s]) {
                        continue;
                    }
                    // The next three downstream k-mers must exist and be solid;
                    // they do not cover p, so a substitution at p cannot repair
                    // them.
                    if hi + 3 >= n_win
                        || !solid_arr[hi + 1]
                        || !solid_arr[hi + 2]
                        || !solid_arr[hi + 3]
                    {
                        continue;
                    }

                    if let Some(valid_code) =
                        unique_valid_substitution(table, &seq, &fwd_kmers, p, lo, hi)
                    {
                        apply_substitution(
                            &mut seq,
                            &mut fwd_kmers,
                            &mut solid_arr,
                            p,
                            lo,
                            hi,
                            valid_code,
                        );
                        *corrected_bases += 1;
                        read_changed = true;
                        changed_this_pass = true;
                    }
                }
                if !changed_this_pass {
                    break;
                }
            }
            if read_changed {
                arena
                    .overwrite_seq_checked(id, &seq)
                    .expect("Stage 1 writes length-preserving ACGT substitutions");
                *modified_reads += 1;
            }
        }
    }
}
