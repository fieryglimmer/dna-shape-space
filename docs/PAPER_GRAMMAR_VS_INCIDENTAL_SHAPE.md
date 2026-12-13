# Functional Sequence Grammar vs. Incidental 3D Shape in DNA Readout

## Abstract
We present a dual-system biophysical framework in Rust (`dna-shape-space`) designed to test whether 3D DNA geometry acts as a primary causal determinant or as an incidental physical projection of syntactic sequence grammar. By contrasting a local dinucleotide (`2-mer`) physical model against a flanking-aware pentamer (`5-mer`) syntactic context model across human GRCh38 regulatory promoters (*HBB* and *TP53*), we quantify exact loci where non-local sequence rules override nearest-neighbor base-stacking mechanics.

## 1. Dual-System Methodology
1. **Local Base-Step Physics (`2-mer`):** Maps adjacent dinucleotides across six channels: Minor Groove Width (`MGW`), Propeller Twist (`ProT`), `Roll`, Helical Twist (`HelT`), Electrostatic Potential (`EP`), and Mechanical Stiffness, including 5-methylcytosine (`5mC` / `M`).
2. **Syntactic Flanking Context (`5-mer`):** Evaluates cooperative hydration spines and flanking GC/AT/5mC motifs across a 5-bp window (`compute_pentamer_shape_tensor`).
3. **Topological Supercoiling (`Lk = Tw + Wr`):** Partitions linking-number strain into twist, writhe, torsional torque (`pN*nm`), and plectoneme buckling regimes.

## 2. Empirical Promoter Findings (GRCh38)
- **Human *HBB* Promoter (`141 bp`):** High global concordance (`r = 0.945`, `RMSE = 0.234 A`), interrupted by localized `0.46 A` syntactic shifts at flanking regulatory junctions (`--grammar-scan`).
- **Beta-Thalassemia `-28 A>G` Variant:** Preserves `99.29%` 1D sequence identity while inducing a `39.91%` local step rupture inside the TATA-box motif.
- **Human *TP53* Promoter (`151 bp`):** Global concordance (`r = 0.961`, `RMSE = 0.216 A`) with discrete `0.46 A` syntactic override peaks.

## 3. Cryptographic Reproducibility
All computed biophysical tensors are bound to deterministic `genome:<32-hex>` structural fingerprints and ES256 provenance manifests (`--export-attestation` / `--verify-attestation`).
## 4. Operational Control Tape vs. Classical Epigenetics
Classical epigenetics characterizes persistent chemical annotations (`5mC`, histone marks) stored on chromatin. In contrast, our **Check-Spot Control Architecture (`src/opcodes.rs`)** models DNA as an active instruction tape where discrete syntactic check spots act as runtime opcodes (`SLEEP`, `WAKE`, `OPERATE`, `PAUSE`, `INTERRUPT`, `KILL`, `DIE`) wired by combinatorial Boolean gates (`AND`, `OR`, `NOT`, `XOR`):
- **Hardware vs. Flags:** Hardwired sequence check spots supply static opcodes (`OPERATE` hinges, `PAUSE` buffers, `KILL` roadblocks), `5mC` methylation acts as a mutable `SLEEP` (`NOT` gate) register flag, and superhelical torsion ($\Delta Lk$) supplies asynchronous `INTERRUPT` / `DIE` signaling.
- **Content-Addressed Grammar (`gram:<16-hex>`):** Regulatory circuits are indexed by their ordered opcode/gate topology rather than legacy gene nicknames (`TP53`) or incidental helical-turn spacing.
