use super::*;

// Resident exact counting table (keys + checked u32 exact counts)
// ---------------------------------------------------------------------------

pub(super) fn hash_packed_key(key: &PackedKey, salt: u64) -> u64 {
    let mut h = splitmix64(salt);
    for &word in key.w.iter() {
        h = splitmix64(h ^ word.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    }
    h
}

/// Pass-2 exact-table byte budget (`T2_SPEC` §1.1): `1_800 MiB` (~1.758 GiB)
/// leaves a `<= 3.5 GiB` peak RSS envelope together with the `1.0 GiB` Bloom
/// filter and scratch buffers. Every Pass-2 shard table reserves
/// `capacity * 44` bytes (40 B key + 4 B count per slot) from the per-round
/// [`ExactTableBudget`]; a bounded `grow_double()` swaps the reservation for
/// the doubled one, so the outstanding account always tracks the transient
/// rehash footprint plus the net extra resident bytes.
pub(super) const PASS2_EXACT_BUDGET_BYTES: usize = 1_800 * 1024 * 1024;

/// Merge-phase exact-table budget (`T2_SPEC` §1.1): the `1.0 GiB` Bloom
/// filter is dropped before the canonical shard merges, so the per-round
/// budget ceiling widens from [`PASS2_EXACT_BUDGET_BYTES`] to `2_600 MiB`
/// for the merge buffers plus the merged tables.
pub(super) const MERGE_EXACT_BUDGET_BYTES: usize = 2_600 * 1024 * 1024;

/// Per-`k`-round exact-table byte budget (`T2_SPEC` §1.1). Pass 2 shard
/// tables and the canonical merge share one `Arc<ExactTableBudget>`: `used`
/// tracks the total outstanding reservation bytes and `cap` is widened from
/// [`PASS2_EXACT_BUDGET_BYTES`] to [`MERGE_EXACT_BUDGET_BYTES`] right after
/// the Bloom filter is dropped and before `build_exact_from_shards` runs.
/// Because every byte is acquired through an RAII [`BudgetReservation`], the
/// mathematical invariant is `used() == 0` once all tables and reservations
/// of the round are dropped — constructor failures, early returns and panics
/// included, with zero double-credit windows.
pub(super) struct ExactTableBudget {
    used: AtomicUsize,
    cap: AtomicUsize,
}

impl ExactTableBudget {
    pub(super) fn new(cap: usize) -> Self {
        Self {
            used: AtomicUsize::new(0),
            cap: AtomicUsize::new(cap),
        }
    }

    #[inline]
    pub(super) fn used(&self) -> usize {
        self.used.load(AtomicOrdering::Acquire)
    }

    /// Widens the ceiling. Called from the single-threaded phase transition
    /// in `process_k` (after `drop(bloom)`, before the shard merges start);
    /// widening is monotonic and never invalidates outstanding reservations.
    pub(super) fn set_cap(&self, cap: usize) {
        debug_assert!(cap >= self.cap.load(AtomicOrdering::Acquire));
        self.cap.store(cap, AtomicOrdering::Release);
    }

    /// Credits `bytes` back. Called from [`BudgetReservation::drop`] only,
    /// exactly once per acquired reservation.
    fn release(&self, bytes: usize) {
        let prev = self.used.fetch_sub(bytes, AtomicOrdering::AcqRel);
        debug_assert!(prev >= bytes, "exact-table budget release underflow");
    }
}

/// RAII byte reservation against an [`ExactTableBudget`] (`T2_SPEC` §1.1):
/// acquisition is an atomic check-and-debit that fails cleanly with
/// `ResourceLimit` when the budget is exhausted, and `Drop` credits the
/// bytes back exactly once. Ownership is moved (never copied) on transfer —
/// e.g. `ExactCountTable::grow_double()` swaps `self.reservation` over to
/// the new guard, which drops the old guard and releases the old-capacity
/// bytes at precisely that point.
pub(super) struct BudgetReservation {
    budget: Arc<ExactTableBudget>,
    bytes: usize,
}

impl BudgetReservation {
    /// Atomically debits `bytes` from `budget`'s remaining allowance. The
    /// CAS loop guarantees that even concurrent multi-shard acquisitions can
    /// never silently exceed the budget (no over-commit, no rollback
    /// window). On success the returned guard holds the debit until it is
    /// dropped; on failure the budget is left completely untouched.
    pub(super) fn try_acquire(budget: &Arc<ExactTableBudget>, bytes: usize) -> Result<Self> {
        let mut cur = budget.used.load(AtomicOrdering::Acquire);
        loop {
            let cap = budget.cap.load(AtomicOrdering::Acquire);
            let next = cur
                .checked_add(bytes)
                .filter(|&total| total <= cap)
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "ResourceLimit: exact-table byte budget exhausted: {} of {} bytes reserved, {} bytes requested",
                        cur,
                        cap,
                        bytes
                    )
                })?;
            match budget.used.compare_exchange_weak(
                cur,
                next,
                AtomicOrdering::AcqRel,
                AtomicOrdering::Acquire,
            ) {
                Ok(_) => {
                    return Ok(Self {
                        budget: Arc::clone(budget),
                        bytes,
                    })
                }
                Err(actual) => cur = actual,
            }
        }
    }
}

impl Drop for BudgetReservation {
    fn drop(&mut self) {
        self.budget.release(self.bytes);
    }
}

pub(super) struct ExactCountTable {
    pub(super) keys: Vec<PackedKey>,
    pub(super) counts: Vec<u32>,
    mask: usize,
    pub(super) len: usize,
    salt: u64,
    /// DUALSIGNAL_STRAND_SPEC §2: when true (transition tables), each `counts`
    /// slot packs the per-strand pair as `(rev_cnt << 16) | fwd_cnt` so the
    /// exact strand split costs zero additional RAM. Vertex tables stay
    /// unpacked (`strand_packed == false`, raw u32 total counts).
    pub(super) strand_packed: bool,
    /// Bounded-growth ceiling. `grow_double()` may double the capacity up to
    /// this power-of-two cap. Callers that construct with
    /// `max_cap == initial_cap` pin a strict fixed-capacity table, preserving
    /// the legacy fixed-cap behavior bit-for-bit.
    max_cap: usize,
    /// Number of bounded `grow_double()` rehashes performed on this table
    /// (telemetry: `[FASTBACT_V2_SEED_K] rehash_count`).
    pub(super) rehash_count: u32,
    /// `T2_SPEC` §1.1: RAII byte reservation against the per-round
    /// [`ExactTableBudget`], exactly covering `keys.len() * 44` bytes.
    /// Dropping the table drops the guard, which credits the bytes back;
    /// `grow_double()` swaps the guard over to the doubled reservation so a
    /// live table always holds exactly one reservation.
    reservation: Option<BudgetReservation>,
}

impl ExactCountTable {
    /// `T2_SPEC` §1.1: bounded-growth constructor used by the Pass 2
    /// per-shard tables and by the canonical merged table. The table starts
    /// at `initial_cap` and may double via `grow_double()` up to `max_cap`
    /// (power of two); `max_cap == initial_cap` pins a strict fixed-capacity
    /// table whose 85% admission ceiling is final. The RAII
    /// [`BudgetReservation`] for `initial_cap * 44` bytes is acquired BEFORE
    /// the arrays are reserved: budget exhaustion fails immediately, and a
    /// physical allocation failure drops the live guard automatically,
    /// crediting the bytes back before the error propagates (RAII rollback,
    /// zero double-release).
    pub(super) fn try_new_bounded_with_budget(
        initial_cap: usize,
        max_cap: usize,
        salt: u64,
        strand_packed: bool,
        budget: &Arc<ExactTableBudget>,
    ) -> Result<Self> {
        ensure!(
            initial_cap >= 2 && initial_cap.is_power_of_two(),
            "exact table capacity {} must be a power of two >= 2",
            initial_cap
        );
        ensure!(
            max_cap >= initial_cap && max_cap.is_power_of_two(),
            "bounded exact table max_cap {} must be a power of two >= initial cap {}",
            max_cap,
            initial_cap
        );
        // Acquire the reservation FIRST: if this fails (budget exhausted) no
        // memory was touched; if the array allocation below fails, the guard
        // is still a plain local binding and `Drop` releases the debit on
        // the early error return.
        let reservation = BudgetReservation::try_acquire(budget, initial_cap.saturating_mul(44))?;
        let mut keys: Vec<PackedKey> = Vec::new();
        keys.try_reserve_exact(initial_cap).map_err(|e| {
            anyhow::anyhow!("ResourceLimit: exact key table allocation failed: {e}")
        })?;
        keys.resize(initial_cap, PackedKey::zero());
        let mut counts: Vec<u32> = Vec::new();
        counts.try_reserve_exact(initial_cap).map_err(|e| {
            anyhow::anyhow!("ResourceLimit: exact count table allocation failed: {e}")
        })?;
        counts.resize(initial_cap, 0);
        Ok(Self {
            keys,
            counts,
            mask: initial_cap - 1,
            len: 0,
            salt,
            strand_packed,
            max_cap,
            rehash_count: 0,
            reservation: Some(reservation),
        })
    }

    /// `T2_SPEC` §1.1: bounded doubling rehash. Acquires the doubled RAII
    /// reservation (`new_cap * 44` bytes) from the table's own budget BEFORE
    /// allocating, rehashes every occupied entry into the doubled table
    /// preserving the raw `u32` word verbatim (`(rev << 16) | fwd` for
    /// packed strand tables), swaps the arrays in, drops the old arrays
    /// immediately, and finally swaps `self.reservation` over to the new
    /// guard — that assignment drops the old guard exactly once, crediting
    /// `old_cap * 44` bytes at precisely that point (no double-release). The
    /// CALLER must re-probe its pending key with the NEW `self.mask`
    /// afterwards (never reuse the old slot index).
    fn grow_double(&mut self) -> Result<()> {
        let old_cap = self.keys.len();
        let new_cap = old_cap
            .checked_mul(2)
            .context("ResourceLimit: exact table capacity overflow")?;
        ensure!(
            new_cap <= self.max_cap && new_cap.is_power_of_two(),
            "ResourceLimit: exact table cannot grow beyond bounded max_cap {}",
            self.max_cap
        );
        let budget = Arc::clone(
            &self
                .reservation
                .as_ref()
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "internal error: bounded exact table grow without a budget reservation"
                    )
                })?
                .budget,
        );
        // Acquire the doubled reservation BEFORE allocating; on budget
        // exhaustion the table (and its live reservation) is untouched.
        let new_res = BudgetReservation::try_acquire(&budget, new_cap.saturating_mul(44))?;
        // Allocate the doubled arrays with the budget already accounted;
        // if the physical allocation fails, `new_res` drops automatically
        // here and credits the bytes back before the error propagates.
        let mut new_keys: Vec<PackedKey> = Vec::new();
        let mut new_counts: Vec<u32> = Vec::new();
        let allocated = (|| -> Result<()> {
            new_keys.try_reserve_exact(new_cap).map_err(|e| {
                anyhow::anyhow!("ResourceLimit: exact key table allocation failed: {e}")
            })?;
            new_keys.resize(new_cap, PackedKey::zero());
            new_counts.try_reserve_exact(new_cap).map_err(|e| {
                anyhow::anyhow!("ResourceLimit: exact count table allocation failed: {e}")
            })?;
            new_counts.resize(new_cap, 0);
            Ok(())
        })();
        if let Err(e) = allocated {
            return Err(e);
        }
        // Rehash occupied entries verbatim: the raw u32 word (packed
        // `(rev << 16) | fwd` for transition tables) is copied unchanged.
        let new_mask = new_cap - 1;
        for slot in 0..old_cap {
            let raw = self.counts[slot];
            if raw != 0 {
                let key = self.keys[slot];
                let mut idx = (hash_packed_key(&key, self.salt) as usize) & new_mask;
                while new_counts[idx] != 0 {
                    idx = (idx + 1) & new_mask;
                }
                new_keys[idx] = key;
                new_counts[idx] = raw;
            }
        }
        // Swap the doubled arrays in and drop the old ones immediately so
        // the transient (old + new) footprint ends right here.
        let old_keys = std::mem::replace(&mut self.keys, new_keys);
        let old_counts = std::mem::replace(&mut self.counts, new_counts);
        self.mask = new_mask;
        self.rehash_count = self.rehash_count.wrapping_add(1);
        drop(old_keys);
        drop(old_counts);
        // Swap the reservation guards: the assignment drops the OLD guard
        // exactly once, crediting `old_cap * 44` bytes; the new guard stays
        // live with the table until its own `Drop`.
        self.reservation = Some(new_res);
        Ok(())
    }

    #[inline]
    pub(super) fn capacity(&self) -> usize {
        self.keys.len()
    }

    #[inline]
    pub(super) fn len(&self) -> usize {
        self.len
    }

    /// Total support count at `slot`. For strand-packed tables this is the
    /// sum of both packed u16 halves (identical to the unpacked total).
    #[inline]
    pub(super) fn count_at(&self, slot: usize) -> u32 {
        let raw = self.counts[slot];
        if self.strand_packed {
            (raw & 0xFFFF) + (raw >> 16)
        } else {
            raw
        }
    }

    /// Per-strand `(fwd_cnt, rev_cnt)` split at `slot` (packed tables only).
    #[inline]
    pub(super) fn strand_counts_at(&self, slot: usize) -> (u16, u16) {
        debug_assert!(self.strand_packed);
        let raw = self.counts[slot];
        ((raw & 0xFFFF) as u16, (raw >> 16) as u16)
    }

    #[inline]
    pub(super) fn key_at(&self, slot: usize) -> PackedKey {
        self.keys[slot]
    }

    pub(super) fn find(&self, key: &PackedKey) -> Option<usize> {
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                return None;
            }
            if self.keys[idx] == *key {
                return Some(idx);
            }
            idx = (idx + 1) & self.mask;
        }
    }

    pub(super) fn increment(&mut self, key: &PackedKey) -> Result<()> {
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                if (self.len + 1) * 100 > self.keys.len() * 85 {
                    // P0_HIGHK_FIX_SPEC §1: bounded grow instead of a hard
                    // bail when the table still has doubling headroom.
                    if self.max_cap > self.keys.len() {
                        self.grow_double()?;
                        // Re-probe the pending key with the NEW mask (the
                        // old slot index is meaningless after the rehash).
                        idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
                        continue;
                    }
                    bail!(
                        "ResourceLimit: exact high-k table occupancy {}/{} exceeds 85% admission ceiling",
                        self.len + 1,
                        self.keys.len()
                    );
                }
                self.keys[idx] = *key;
                self.counts[idx] = 1;
                self.len += 1;
                return Ok(());
            }
            if self.keys[idx] == *key {
                let next = c
                    .checked_add(1)
                    .context("ResourceLimit: exact u32 k-mer support count overflow")?;
                self.counts[idx] = next;
                return Ok(());
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Strand-aware increment for packed transition tables: attributes the
    /// observation to the forward (`is_rev == false`) or reverse
    /// (`is_rev == true`) u16 half with `u16::saturating_add`, never mutating
    /// a packed slot through a plain whole-word `+= 1`.
    pub(super) fn increment_strand(&mut self, key: &PackedKey, is_rev: bool) -> Result<()> {
        debug_assert!(self.strand_packed);
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                if (self.len + 1) * 100 > self.keys.len() * 85 {
                    // P0_HIGHK_FIX_SPEC §1: bounded grow instead of a hard
                    // bail when the table still has doubling headroom.
                    if self.max_cap > self.keys.len() {
                        self.grow_double()?;
                        // Re-probe the pending key with the NEW mask (the
                        // old slot index is meaningless after the rehash).
                        idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
                        continue;
                    }
                    bail!(
                        "ResourceLimit: exact high-k table occupancy {}/{} exceeds 85% admission ceiling",
                        self.len + 1,
                        self.keys.len()
                    );
                }
                self.keys[idx] = *key;
                self.counts[idx] = if is_rev { 1u32 << 16 } else { 1u32 };
                self.len += 1;
                return Ok(());
            }
            if self.keys[idx] == *key {
                let (fwd, rev) = ((c & 0xFFFF) as u16, (c >> 16) as u16);
                let (nf, nr) = if is_rev {
                    (fwd, rev.saturating_add(1))
                } else {
                    (fwd.saturating_add(1), rev)
                };
                self.counts[idx] = (nf as u32) | ((nr as u32) << 16);
                return Ok(());
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Inserts a pre-aggregated `(key, raw_count)` pair in deterministic
    /// sorted-key order. Used to rebuild the canonical exact table after
    /// parallel sharded counting; the raw word is copied verbatim so packed
    /// `(fwd << 16) | rev` strand pairs survive the shard merge unchanged.
    pub(super) fn insert_known_raw(&mut self, key: &PackedKey, raw: u32) -> Result<()> {
        ensure!(raw > 0, "exact table insert_known_raw rejects zero count");
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                if (self.len + 1) * 100 > self.keys.len() * 85 {
                    bail!(
                        "ResourceLimit: exact high-k table occupancy {}/{} exceeds 85% admission ceiling",
                        self.len + 1,
                        self.keys.len()
                    );
                }
                self.keys[idx] = *key;
                self.counts[idx] = raw;
                self.len += 1;
                return Ok(());
            }
            if self.keys[idx] == *key {
                bail!("internal error: duplicate key during deterministic exact-table rebuild");
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Deterministic fixed exact-table capacity (power of two up to the configured
/// resident cap). Using a fixed capacity independent of scheduling makes the
/// final canonical table layout and all downstream graph traversal order
/// 100% bit-reproducible across 4t vs 8t runs.
pub(super) fn deterministic_exact_capacity(max_slots: usize) -> Result<usize> {
    ensure!(
        max_slots >= 1024,
        "ResourceLimit: max_exact_slots_per_kind {} below 1024-slot minimum",
        max_slots
    );
    if max_slots.is_power_of_two() {
        Ok(max_slots)
    } else {
        Ok(1usize << (usize::BITS - 1 - max_slots.leading_zeros()))
    }
}

pub(super) fn choose_shard_bits() -> u32 {
    let threads = rayon::current_num_threads().max(1).min(8);
    usize::BITS - 1 - (threads as usize).leading_zeros()
}

#[inline]
pub(super) fn shard_index(key: &PackedKey, shard_bits: u32) -> usize {
    if shard_bits == 0 {
        return 0;
    }
    let mut x = key.w[0]
        ^ key.w[1].rotate_left(17)
        ^ key.w[2].rotate_left(34)
        ^ key.w[3].rotate_left(51)
        ^ key.w[4].rotate_left(23);
    x = splitmix64(x);
    (x >> (64 - shard_bits)) as usize
}

/// Byte footprint of one drained `(PackedKey, u32)` merge entry (48 B).
const MERGE_ENTRY_BYTES: usize = std::mem::size_of::<(PackedKey, u32)>();

/// `[RT-ON-1]` settlement arithmetic for one packed `(rev << 16) | fwd`
/// strand word (`T2_SPEC` §1.2): merge `ambig_n` strand-ambiguous votes by
/// filling the forward u16 half up to saturation first and spilling the
/// remainder into the reverse half. Order-independent and 100% RC-symmetric:
/// the resulting `count_at` equals `min(sat16(F) + sat16(R) + ambig_n,
/// 131_070)` no matter when the ambiguous votes arrived.
#[inline]
pub(super) fn settle_raw_ambig(raw: u32, ambig_n: u32) -> u32 {
    let (mut fwd, mut rev) = ((raw & 0xFFFF) as u32, (raw >> 16) as u32);
    let take_fwd = ambig_n.min((u16::MAX as u32) - fwd);
    fwd += take_fwd;
    let rem = ambig_n - take_fwd;
    let take_rev = rem.min((u16::MAX as u32) - rev);
    rev += take_rev;
    fwd | (rev << 16)
}

/// Deterministic canonical shard merge (`T2_SPEC` §1.1/§1.2). Drains every
/// shard into one entry list (dropping each shard immediately after its
/// drain, which releases its RAII reservation), unifies the optional
/// strand-ambiguous vote counts into the same entry list, sizes the merged
/// capacity from the complete union, sorts the union ONCE in canonical key
/// order, and rebuilds the merged table via `insert_known_raw` in that
/// order. `budget` is the per-`k`-round [`ExactTableBudget`] shared with
/// Pass 2; its ceiling must already have been widened to
/// [`MERGE_EXACT_BUDGET_BYTES`] (the Bloom filter is dropped before this
/// runs). The merge buffer holds its own [`BudgetReservation`] until the
/// merged table is built, and the merged table carries its own reservation
/// afterwards.
pub(super) fn build_exact_from_shards(
    shards: Vec<ExactCountTable>,
    total_cap: usize,
    salt: u64,
    ambig_counts: Option<&FxHashMap<PackedKey, u32>>,
    budget: &Arc<ExactTableBudget>,
) -> Result<ExactCountTable> {
    // Preserve the strand-packing mode of the input shards so packed
    // `(fwd << 16) | rev` transition counts stay packed after the merge.
    let strand_packed = shards.first().map(|t| t.strand_packed).unwrap_or(false);
    debug_assert!(
        ambig_counts.is_none() || strand_packed,
        "ambiguous vote settlement applies to strand-packed transition tables only"
    );
    // Upper bound of the merged union BEFORE draining: shard ownership is
    // disjoint so every shard entry is unique, and at most all ambiguous
    // keys are pure (absent from the shards). Reserving this bound up front
    // guarantees the entries buffer never grows implicitly (no unbilled
    // reallocation) and fails cleanly on insufficiency.
    let shard_entries: usize = shards.iter().map(|t| t.len()).sum();
    let ambig_bound = ambig_counts.map(|m| m.len()).unwrap_or(0);
    let union_bound = shard_entries.saturating_add(ambig_bound);
    // RAII merge-buffer reservation (`T2_SPEC` §1.1): acquired BEFORE the
    // physical allocation and held until the merged table is built; a failed
    // `try_reserve_exact` drops the live guard automatically on the early
    // return, crediting the bytes back.
    let entries_res =
        BudgetReservation::try_acquire(budget, union_bound.saturating_mul(MERGE_ENTRY_BYTES))?;
    let mut entries: Vec<(PackedKey, u32)> = Vec::new();
    entries
        .try_reserve_exact(union_bound)
        .map_err(|e| anyhow::anyhow!("ResourceLimit: exact merge allocation failed: {e}"))?;
    for table in shards.into_iter() {
        for slot in 0..table.capacity() {
            let c = table.counts[slot];
            if c > 0 {
                entries.push((table.keys[slot], c));
            }
        }
        // Drop each shard immediately after draining: the shard's RAII
        // reservation is released right here, before the merged table is
        // allocated.
        drop(table);
    }
    // `T2_SPEC` §1.2: unify the strand-ambiguous votes into the drained
    // entries BEFORE sizing the merged capacity. One O(n) pass resolves the
    // (tiny) ambiguous key set against the entries; keys found are settled
    // in place, keys absent are pure-ambiguous and appended with their
    // settled word. Keys with a zero ambiguous count are no-ops.
    if let Some(ambig) = ambig_counts {
        let mut hit_idx: FxHashMap<PackedKey, usize> = FxHashMap::default();
        for (i, e) in entries.iter().enumerate() {
            if ambig.contains_key(&e.0) {
                hit_idx.insert(e.0, i);
            }
        }
        for (key, ambig_n) in ambig.iter() {
            if *ambig_n == 0 {
                continue;
            }
            match hit_idx.get(key) {
                Some(&i) => entries[i].1 = settle_raw_ambig(entries[i].1, *ambig_n),
                None => entries.push((*key, settle_raw_ambig(0, *ambig_n))),
            }
        }
    }
    // `T2_SPEC` §1.2: the complete union — including pure-ambiguous keys! —
    // sizes the merged capacity. Canonical `merged_cap`, a pure function of
    // `(total_cap, total_entries)` and therefore independent of the shard
    // count (4t vs 8t) and scheduling: start at `total_cap` and take exactly
    // one doubling step iff the union would exceed the 85% admission ceiling
    // of the base capacity. Because every shard holds at most 85% of its own
    // (bounded, at most doubled) capacity, the merged table after one
    // doubling step always admits every entry.
    let total_entries = entries.len();
    let mut merged_cap = total_cap;
    if total_entries * 100 > total_cap * 85 {
        merged_cap = total_cap * 2;
    }
    // Deterministic canonical merge order independent of shard count and
    // schedule: ONE sort over the complete union (shard entries + pure
    // ambiguous keys). This is the `[RT-P0-1]` Blocker-B collision zero-drift
    // fix: colliding keys always enter the merged table in sorted-key order,
    // so slot assignment can no longer swap between runs or drift from the
    // sorted `insert_known_raw` baseline.
    entries.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    // The merged table (44 B/slot) is budget-reserved via the shared
    // `ExactTableBudget` before allocation and built at strict fixed
    // `merged_cap` capacity (`max_cap == merged_cap`: the 85% admission
    // ceiling is final), returning `ResourceLimit` cleanly when
    // insufficient.
    let mut table = ExactCountTable::try_new_bounded_with_budget(
        merged_cap,
        merged_cap,
        salt,
        strand_packed,
        budget,
    )?;
    for (key, raw) in entries.into_iter() {
        table.insert_known_raw(&key, raw)?;
    }
    // `T2_SPEC` §1.1: release the merge-buffer reservation now that the
    // merged table is built.
    drop(entries_res);
    Ok(table)
}

// ---------------------------------------------------------------------------
