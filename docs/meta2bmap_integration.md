# Meta2bMap confidence integration

## Scope

This branch integrates Meta2bMap v0.2.0 as the confidence/reference layer of
Fast2bRAD-M. The primary Fast2bRAD-M abundance workflow is unchanged unless
`--confidence yes` is requested. The layer adds nearest-reference identity,
coverage-adjusted estimated ANI, taxonomic/sequence abundance, shared-tag counts,
effective coverage, tag-site breadth, and a simple confidence class.

## Design

- The dependency is pinned to upstream `Meta2bMap` tag `v0.2.0` and recorded in
  `Cargo.lock`.
- `fast2bRAD-M confidence` is a direct user-facing command.
- The pipeline launches the confidence command as two internal child stages
  (`extract`, then `profile`) to avoid conflicting global Rayon thread pools.
- Inputs are normalized from Fast-style lists to Meta2bMap's current v0.2.0
  contracts.
- Output is `confidence.tsv`, one row per sample/reference call.
- Confidence classes are:
  - `pass`: estimated ANI >= `--warning-ani`
  - `reduced_ani`: `< warning ANI` and `>= 95`
  - `low_ani`: `< 95`

## Tests executed

| Test | Result |
|---|---|
| `cargo test --workspace` | 12 passed, 0 failed |
| parser and classification unit tests | 4 passed |
| synthetic two-genome E2E parent test | PASS; ANI 98.74, breadth 0.850 |
| Tier 0 75-sample run | PASS; 100 calls; all 75 samples covered; 0 breadth mismatches versus prior per-sample baseline on 87 shared keys |
| optional `pipeline --confidence yes` run | PASS; 20 calls for five Panel A samples |
| release build | PASS |
| `clippy -p f2brad-m --bin fast2bRAD-M` with project-lint allowances | PASS |
| Tier 1 real MSA1002 low-biomass run | PASS; 4 unique input concentrations, 70 calls; 1 ng and 0.1 ng recover 20/20, 0.01 ng 19/20, 0.001 ng 11/20 |
| Tier 1 real MSA1005 paired-end R1 run | PASS; 6/6 expected organisms; precision 1.0; BC 0.0403; mean ANI 99.99 |

The Tier 0 comparison is a regression check, not a claim of byte identity. The
remaining ANI differences are expected winner-take-all/reference-tie differences
when all synthetic references are present together.

## Production notes

- Keep the large-panel defaults (`--min-shared-tags 100`,
  `--min-tags-genome 50`, `--gscore 10`) unless working with a deliberately
  small panel.
- Meta2bMap warnings are evidence, not absent calls; retain no-call/unresolved
  semantics in downstream scoring.
- Current v0.2.0 extraction does not preserve a caller-provided two-column
  genome ID, so reference IDs are derived from the FASTA stem. The bridge keeps
  this behavior explicit rather than silently renaming records.
- Meta2bMap v0.2.0 derives sample source from the first dot-delimited component
  of the input filename. When an alias or filename contains dots, users should
  supply underscore-safe symlink names or use unique file stems; the integration
  test run uses this convention.
- The Tier 1 paired run intentionally profiles R1 only, matching the original
  P2.1 native-2bRAD convention. A paired-mode bridge test is still required
  before claiming R1/R2 overlap deduplication through the integrated path.
