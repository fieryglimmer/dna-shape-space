# dna-shape-space

**3D DNA Shape-Space Biophysical Tensor Engine, Supercoiling Topology Simulator (`Lk = Tw + Wr`), and ES256 Dataset Provenance Attestor**

`dna-shape-space` moves genomic modeling beyond 1D `ATCG` letter-matching by projecting DNA sequences (including epigenetic 5-methylcytosine `5mC` / `M`) into a **6-channel continuous 3D biophysical shape-space**:
1. **Minor Groove Width (`MGW`, Å)**
2. **Propeller Twist (`ProT`, deg)**
3. **Dinucleotide Roll (`Roll`, deg)**
4. **Helical Twist (`HelT`, deg)**
5. **Minor-Groove Electrostatic Potential (`EP`, \(kT/e\))**
6. **Mechanical Bending/Twisting Stiffness (`[0, 1]`)**

## Architecture
- `src/lib.rs` & `src/provenance.rs`: 6-channel biophysical tensor computation (`compute_shape_tensor`), `genome:<32-hex>` structural fingerprinting, `diagnose_letter_fallacy`, and standalone ES256 provenance attestation (`attest_shape_tensor_es256`).
- `src/topology.rs`: Linking-number partitioning ($\Delta Lk = \Delta Tw + \Delta Wr$), superhelical density ($\sigma$), torsional stress ($\text{pN}\cdot\text{nm}$), and plectoneme buckling threshold analysis.
- `src/geometry3d.rs`: 3D Cartesian centerline reconstruction (`x, y, z` Ångströms) and `.pdb` backbone export (`export_pdb_backbone`).
- `src/catalog.rs`: Canonical **Catalog of 1D Sequence-Only Failures** (`CAT-001` through `CAT-005`).
- `src/grammar_correlator.rs`: Dual-system correlator comparing local 2-mer mechanics against 5-mer flanking syntax (`correlate_2mer_vs_5mer`) to test where functional sequence grammar overrides local stacking.
- `src/math_model.rs``: Circuit compression, Boolean fragility, and epigenetic phase-transition analyzer (`--analyze-circuit`)
- `src/opcodes.rs``: Check-spot opcode & Boolean gate decoder (``gram:<16-hex>``, ``--opcodes``)
- src/scanner.rs`: Sliding-window genomic hotspot scanner (`scan_genomic_windows`).

## CLI Quickstart
```bash
cargo test
cargo run -- --catalog
cargo run -- --correlate-models data/human_hbb_promoter_grch38.fa
cargo run -- --grammar-scan data/human_hbb_promoter_grch38.fa 0.35
cargo run -- --compare AAAAAAAA AAACGAAA
cargo run -- --topology ATATATATATATATATATATATATATATAT -0.22
cargo run -- --batch-scan data/human_hbb_promoter_grch38.fa 30 15 -0.22
cargo run -- --export-pdb data/human_hbb_promoter_grch38.fa data/hbb_promoter.pdb -0.85
cargo run -- --export-attestation data/human_hbb_promoter_grch38.fa data/hbb_promoter.attest.json
cargo run -- --verify-attestation data/hbb_promoter.attest.json
```

## Interactive 3D Viewer
Open `viewer.html` in any browser to rotate 3D DNA trajectories, adjust superhelical linking number (`Delta_Lk`), or load/drop exported `.attest.json` and `.pdb` files directly onto the canvas.

## Research Paper & Experimental Logs
- See [docs/FINDINGS_SUMMARY.md](docs/FINDINGS_SUMMARY.md) for a concise table of empirical findings across synthetic benchmarks and GRCh38 human promoters (*HBB*, *TP53*, *MYC*, *BRCA1*).
- See [docs/PAPER_GRAMMAR_VS_INCIDENTAL_SHAPE.md](docs/PAPER_GRAMMAR_VS_INCIDENTAL_SHAPE.md) for the formal hypothesis framework and methodology.
- Reproducible CLI run logs are archived under `logs/` locally and uploaded as workflow artifacts in GitHub Actions.
