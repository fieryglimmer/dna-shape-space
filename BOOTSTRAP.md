# Bootstrap Guide

## Repo Boundary
- Root: `C:\Users\fiery\dna-shape-space` (`fieryglimmer/dna-shape-space`)
- Keep this repo standalone with zero dependencies on sibling folders.

## Modules
- `src/lib.rs`: 6-channel biophysical tensor, `5mC` (`M`) support, `genome:<32-hex>` fingerprints
- `src/grammar_correlator.rs`: 5-mer context engine, 2-mer vs 5-mer correlation, `--grammar-scan`
- `src/topology.rs`: Linking-number supercoiling (`Lk = Tw + Wr`) and plectoneme buckling
- `src/geometry3d.rs`: 3D Angstrom centerline coordinates and `.pdb` export
- `src/catalog.rs`: 5 canonical 1D-vs-3D failure cases (`CAT-001`..`CAT-005`)
- `src/math_model.rs``: Circuit compression, Boolean fragility, and epigenetic phase-transition analyzer (`--analyze-circuit`)
- `src/opcodes.rs``: Check-spot opcode & Boolean gate decoder (``gram:<16-hex>``, ``--opcodes``)
- src/scanner.rs`: Sliding-window genomic hotspot scanner (`--batch-scan`)
- `src/provenance.rs`: ES256 manifest signing and offline verification
- `viewer.html`: Browser 3D trajectory viewer with `.attest.json` and `.pdb` loader

## Resume Verification
```powershell
Set-Location C:\Users\fiery\dna-shape-space
git status -s
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test -- --nocapture
```
