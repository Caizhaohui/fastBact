# M7-B Mandatory F23 Path B Disclosures (Standing + Additional)

- **Record**: `M7_BLIND_PATH_B_DISCLOSURES`
- **Source**: verbatim from `benchmarks/audits/M7_BLIND_EVALUATION_PROTOCOL.md` v1.1 §7 (SHA-256 `68cd5c5de5757c59db94a5504cd4488b2f280ad37883657c613a5449e0765348`, unchanged).
- **Scope**: Protocol §7 requires these mandatory disclosures to appear verbatim in every release/acceptance/M7 artifact; this companion file is referenced by the M7 TSVs and the G2 adjudication.

## 1. Standing F23 / C0-02R disclosure

> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

## 2. Additional Path B required disclosures

- **`F23_ALGORITHM_CONTRACT_BLOCKED`**: standing release blocker; unchanged by this protocol or M7 results.
- **`C0-02R NOT ACCEPTED`**: unchanged.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10; `FINAL_AUTHORIZATION_AUTHORITY` `CLOSED (NO-GO)`): M5 line terminal; no production integration; real-data recoverability unknown; real-data witness feasibility untested; `0` validated production admissions. M7 evaluates only the frozen release candidate and does not reopen, repair, waive, or accept M5.
- **Default policy `--read-correction off`**: frozen default; `FastBact` release-gate primary arm is `off`; `auto` is optional/secondary and never silently substituted.
- **`SRR1501128` E1 single-strain case**: known single-strain structural event on POOLED26 under M6B-3 (`edaab15e`), disclosed transparently; M6B-4 code freeze — no code iteration for `SRR1501128` E1. The M6B-4-Causal record is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (authorized 2026-12-15); E1 Attribution/Flank Phasing and E2 local-junction limits remain authorized limitations. M7 contains 16 new untouched strains disjoint from `SRR1501128` and POOLED27; results do not modify that disclosure.
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the M7 16-strain panel.
