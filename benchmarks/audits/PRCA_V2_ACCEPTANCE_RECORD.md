# PRCA-v2 Formal Acceptance Record

- **Verdict**: `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (per `POLICY.md` §4, authorized by `FINAL_AUTHORIZATION_AUTHORITY` on 2026-12-15)
- **Independent Audit**: Codex `gpt-6.2-sol HIGH` (`AMEND_REQUIRED`, 0 P0 / 2 P1 / 2 P2, supporting `TARGETED_M6B4_NEEDED`)
- **Deterministic Validation**: `opencode-go/gpt-6-luna` (`PASS`)

## Authorized Limitations & Qualifications
1. **`ERR351267` (Heterologous Reference) Unfiltered Coverage**: Unfiltered alignment coverage actually increased to `92.851%`; the prior wording claiming "unfiltered coverage decreased" is formally retracted.
2. **`SRR2812570` `contig_167` (8,486 bp) & `SRR1501128` `contig_95` Attribution**: Exact causal attribution is transferred to `M6B-4-Forensics` for complete closure.
3. **`Unicycler` Scope**: `Unicycler` comparisons are strictly limited to the historical B4 (n=13) panel.
4. **Compute Accounting Distinction**: Newly incurred compute in PRCA-v2 (`10.7931 CPU-hours`) is explicitly distinguished from the cumulative figure including reused M6B-3 runs (`19.2533 CPU-hours`).

## Standing Frozen Redlines
- Zero Rust source modifications and zero recompilation; `main` (`23e60aaf`), `src/resolve/exspander.rs` (`310e0c08...`), and `src/mapping/mapper.rs` (`f93e6c9b...`) remain untouched.
- `M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`, `F23_ALGORITHM_CONTRACT_BLOCKED`, `C0-02R NOT ACCEPTED`, and `--read-correction off` default policy remain unchanged.
- 16-strain / 32-group `M5` held-out blind test set remains 100% locked (`0 / 32`).
