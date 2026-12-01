# WEFT-Chimera

**Two-Locus Breakpoint Loom, The Algebraic Non-B DNA Periodic Table & Polθ Interrupted Microhomology**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem. Initialized 2026-12-01 under the cross-model adversarial auditing Meta-Plan (`docs/META_PLAN.md`).*

---

## Overview
- **Portfolio Blueprint Score:** `9.0 / 10` (see [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md))
- **Stage-1 Engine (`CP0`–`CP1`):** Frozen `WEFT v1.0.0` binary (`L=64` split `32 || 32`) + thin Python wrappers (ZERO Rust forks in Stage 1)
- **Stage-2 Engine (`CP2+`, gated on `CP1` survival):** Shared `~/code/weft-core` crate + 4-subspace Non-B algebraic projector & cross-junction bridge Order-3
- **Primary Public Datasets:** S1-END-seq (`GSE204808`), PCAWG Consensus SVs (`syn7596712`) & Indels (already cached in `~/code/WEFT/data/pcawg/`), CircleBase V2 (7.4M eccDNAs), Long-read Nanopore/PacBio CReSIL junctions
- **Compute Policy:** Stage 1: Local (`<= 12T / 1h`, PCAWG already cached!). Stage 2 full 7.4M CircleBase V2 + CReSIL extraction: AWS EC2 CPU/RAM spot if `> 12T × 1h` or `> 15 GB` raw data.

## Governance & Live State
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md)
- **Master Roadmap & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **3-Way Locked Splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Implementer & Auditor Charters:** [`AGENTS.md`](AGENTS.md) (Neon) · [`CLAUDE.md`](CLAUDE.md) (Fable)
- **Running Audit Log:** [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md)

## Target End-State (If Surviving `CP1`–`CP4`)
1. Technical Report (`paper/weft_chimera_technical_report.pdf`)
2. Development & Process Report (`paper/weft_chimera_process_report.pdf`)
3. Interactive GitHub Pages Showcase Site (`explainer/index.html`, linked from the master WEFT Hub)

*(If falsified at `CP1`, closes cleanly with an honest 1-page `KILL_REPORT.md`.)*

## License
MIT (see [`LICENSE`](LICENSE)).
