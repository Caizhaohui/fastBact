# M6B-4-Causal Acceptance & F23 Path B Governance Record

- **Verdict**: `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (authorized by `FINAL_AUTHORIZATION_AUTHORITY` on 2026-12-15)
- **Independent Audit**: Codex `gpt-6.2-sol HIGH` (`AMEND_REQUIRED`, 0 P0 / 4 P1 / 3 P2)
- **Deterministic Validation**: `opencode-go/gpt-6-luna`

## Authorized Limitations (No Document Rework)
1. **E1 Decision Point**: `754156c` (`src/graph/build.rs`) is confirmed as the sole production code diff; finer attribution between Stage-5 resolver and post-simplification is not further subdivided.
2. **E1 `Right_B` Flank Phasing**: Geometric phasing on the true `Right_B` flank is `5 B vs 0 A` (`4 B vs 0 A` at MAPQ/BQ >= 20).
3. **E2 Local Junctions**: `14` inverted-D vs `5` reference D->Q unique QNAMEs (BQ >= 20) establish local junction coexistence only, not population allele frequency.
4. **E2 Errata**: 5 disjoint-target E2 errata rows are marked `N/A`.
5. **Luna Accounting**: 4 preflight/script retry jobs (`FAILED 1:0`) are recorded alongside 8 `COMPLETED 0:0` jobs (`0.968889 CPU-hours <= 3.0`).

## Release Candidate (RC) Freeze
- **Branch / HEAD**: `feature/m6b3-stage4-outer-rde` at `768a6c2dba4c56bd73ea29b8a635e56fd99eea9e`
- **Release Binary SHA-256**: `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c`
- **Code Freeze**: No `M6B-4` code iteration for `SRR1501128` E1 (disclosed transparently as a known single-strain case). `main` (`23e60aaf`) remains untouched (no `merge`, `push`, or `tag`).

## F23 Governance Ruling: Path B
- **Adopted Path**: **Path B** (Release frozen baseline with explicit authorized limitations per `PRE_RELEASE_COMPETITIVENESS_REPORT.md` §4.1).
- **Mandatory Disclosures**: `F23_ALGORITHM_CONTRACT_BLOCKED`, `C0-02R NOT ACCEPTED`, `M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED` (2026-12-10), `--read-correction off` default policy, and `SRR1501128` E1 single-strain event on `POOLED26`.
