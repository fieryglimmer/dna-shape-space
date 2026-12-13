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
- `src/lib.rs`: 6-channel biophysical tensor computation (`compute_shape_tensor`), `genome:<32-hex>` structural fingerprinting, `diagnose_letter_fallacy`, and ES256 C2PA manifest attestation (`attest_shape_tensor_c2pa`).
- `src/topology.rs`: Linking-number partitioning ($\Delta Lk = \Delta Tw + \Delta Wr$), superhelical density ($\sigma$), torsional stress ($\text{pN}\cdot\text{nm}$), and plectoneme buckling threshold analysis.
- `src/geometry3d.rs`: 3D Cartesian centerline reconstruction (`x, y, z` Ångströms) and `.pdb` backbone export (`export_pdb_backbone`).
- `src/catalog.rs`: Canonical **Catalog of 1D Sequence-Only Failures** (`CAT-001` through `CAT-005`).
- `src/scanner.rs`: Sliding-window genomic hotspot scanner (`scan_genomic_windows`).

## CLI Quickstart
```bash
cargo test
cargo run -- --catalog
cargo run -- --compare AAAAAAAA AAACGAAA
cargo run -- --topology ATATATATATATATATATATATATATATAT -0.22
cargo run -- --batch-scan data/human_hbb_promoter_grch38.fa 30 15 -0.22
cargo run -- --export-pdb data/human_hbb_promoter_grch38.fa data/hbb_promoter.pdb -0.85
cargo run -- --export-attestation data/human_hbb_promoter_grch38.fa data/hbb_promoter.attest.json
cargo run -- --verify-attestation data/hbb_promoter.attest.json
```
