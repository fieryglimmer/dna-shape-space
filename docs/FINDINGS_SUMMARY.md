# Empirical Findings Summary (`dna-shape-space`)

## 1. Decoupling of 1D Sequence Identity and 3D Biophysical Shape

| Benchmark / Genomic Locus | 1D Letter Identity | Mean 3D Similarity | Min Local Step Similarity | Biophysical & Functional Takeaway |
| :--- | :---: | :---: | :---: | :--- |
| **Poly-dA vs. Poly-dT (`CAT-001`, 12 bp)** | `0.0%` | `100.0%` | `100.0%` | Zero 1D letter overlap, yet identical narrow minor groove (`3.45 A`) and deep negative EP (`-12.8 kT/e`). |
| **A-Tract vs. Central `CG` (`CAT-002`, 8 bp)** | `75.0%` | `78.9%` | `23.1%` | High 1D letter identity masks a `76.9%` localized stiffness/electrostatic rupture at the `CG` hinge. |
| **Human *HBB* Wild-Type vs. Beta-Thalassemia `-28 A>G` (141 bp)** | `99.29%` | `99.42%` | `60.09%` | Single TATA-box point mutation (`CATAAAAG -> CATAGAAG`) triggers a `39.91%` local 3D rupture at the TBP binding site. |
| **Human *BRCA1* Promoter Unmethylated vs. `5mC` Silenced (151 bp)** | `92.05%` | `95.59%` | `61.14%` | CpG methylation (`C -> 5mC`) stiffens the duplex and narrows the minor groove (`38.86%` local step shift) without altering Watson-Crick pairing. |

## 2. Functional Sequence Grammar vs. Incidental 3D Shape (`2-mer` vs. `5-mer`)
- **Bulk Promoter Concordance:** Across human GRCh38 *HBB* (`r = 0.945`, `RMSE = 0.234 A`) and *TP53* (`r = 0.961`, `RMSE = 0.216 A`), local 2-mer stacking and 5-mer context track closely, indicating that background DNA shape is largely an incidental physical readout of local base steps.
- **Non-Local Syntactic Override Hotspots (`--grammar-scan`):** At specific flanking junctions (e.g., *HBB* step 9 `GGTTGGCCA` and *TP53* step 31 `GCCTCGCAG`), flanking sequence syntax shifts minor groove width by `0.46 A` beyond nearest-neighbor predictions.

## 3. Topological Supercoiling (`Lk = Tw + Wr`)
- At physiological superhelical density ($\Delta Lk = -0.85$, $\sigma \approx -0.060$ to $-0.064$), human *HBB* (`16.59 pN*nm` torque) and *TP53* (`15.48 pN*nm` torque) partition ~64% of torsional strain into 3D writhe ($\Delta Wr \approx -0.54$) and undergo plectoneme buckling.

## 4. Reproducible Artifacts & Provenance
- All FASTA inputs (`data/*.fa`), ES256-signed shape-space manifests (`data/*.attest.json`), 3D `.pdb` backbones (`data/*.pdb`), and run logs (`logs/*`) are versioned in `fieryglimmer/dna-shape-space` and verified on every push via GitHub Actions CI.
## 5. Multi-Promoter 2-mer vs. 5-mer Correlation Matrix (GRCh38)

| Human Promoter (GRCh38) | Length | MGW Pearson *r* | EP Pearson *r* | Stiffness *r* | MGW RMSE | Max Syntactic Shift |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| *HBB* (chr11) | 141 bp | 0.9446 | 0.9157 | 0.9808 | 0.2343 Å | Step 9 (0.46 Å) |
| *TP53* (chr17) | 151 bp | 0.9607 | 0.9426 | 0.9859 | 0.2163 Å | Step 31 (0.46 Å) |
| *MYC* (chr8) | 151 bp | 0.9460 | 0.9152 | 0.9816 | 0.2956 Å | Step 144 (0.46 Å) |
| *BRCA1* (chr17) | 151 bp | 0.9642 | 0.9491 | 0.9844 | 0.2490 Å | Step 14 (0.46 Å) |
## 6. Project Milestones & Operational Control Tape Decoding
- **M1 — 6-Channel Biophysical Tensor & Letter-Fallacy Catalog:** Quantified `0%` 1D vs `100%` 3D iso-physical permutations (`CAT-001`) and `99.29%` 1D vs `60.09%` local step rupture in beta-thalassemia `-28 A>G`.
- **M2 — Macroscopic Supercoiling (`Lk = Tw + Wr`) & 3D Backbone Export:** Modeled plectoneme buckling regimes and `.pdb` / HTML5 Canvas trajectories (`viewer.html`).
- **M3 — Dual-System `2-mer` vs `5-mer` Syntactic Correlator:** Demonstrated bulk promoter concordance (`r = 0.945–0.964`) interrupted by `0.46 A` non-local syntactic override check spots across *HBB*, *TP53*, *MYC*, and *BRCA1*.
- **M4 — Operational Opcodes & Boolean Gate Architecture (`--opcodes`):** Replaced legacy gene-name and helical-turn indexing with content-addressed `gram:<16-hex>` opcode chains (`SLEEP`, `WAKE`, `OPERATE`, `PAUSE`, `INTERRUPT`, `KILL`, `DIE`).
## 7. Decoded Check-Spot Opcode & Boolean Gate Programs (`gram:<16-hex>`)

| Regulatory Locus / State | Grammar ID (`gram:<16-hex>`) | Check Spots | Decoded Opcodes | Active Boolean Gates | Functional Control Signature |
| :--- | :---: | :---: | :--- | :--- | :--- |
| ***HBB* (GRCh38)** | `gram:eaa93bd9aefae073` | `25` | `WAKE:21`, `OPERATE:1`, `KILL:2`, `INTERRUPT:1` | `AND`, `NAND`, `OR`, `XOR` | Classic TATA-box `OPERATE` (`AND`) promoter with redundant `WAKE` (`OR`) priming and torsional `INTERRUPT` (`XOR`). |
| ***TP53* (GRCh38)** | `gram:d375f08877987e15` | `18` | `WAKE:17`, `DIE:1` | `OR`, `XOR` | TATA-less, hair-trigger `WAKE` (`OR`) circuit armed with a terminal `DIE` (`XOR`) cascade checkpoint. |
| ***MYC* P2 (GRCh38)** | `gram:45a75b270a706a52` | `50` | `WAKE:47`, `OPERATE:1`, `KILL:1`, `INTERRUPT:1` | `AND`, `NAND`, `OR`, `XOR` | High-density `WAKE` (`47` syntactic priming spots) driving an `OPERATE` initiation gate. |
| ***BRCA1* Active (GRCh38)** | `gram:811a239bf610f632` | `31` | `WAKE:24`, `PAUSE:1`, `KILL:5`, `INTERRUPT:1` | `NAND`, `OR`, `XOR` | Unmethylated bidirectional repair promoter regulated by a promoter-proximal `PAUSE` queue and `WAKE` priming. |
| ***BRCA1* `5mC` Silenced** | `gram:a907112fec43dbe0` | `78` | `SLEEP:60`, `WAKE:13`, `KILL:4`, `INTERRUPT:1` | `NOT`, `NAND`, `OR`, `XOR` | Epigenetic methylation flips the circuit to `60` `SLEEP` (`NOT_GATE`) locks and erases the `PAUSE` state. |
## 8. Circuit Mathematics & Phase-Transition Metrics (--analyze-circuit)

| Regulatory Locus / State | Grammar ID | Compression | Fragility I_max(f) | Silencing Resilience (0.1^m) | Critical 5mC Threshold (rho_c) | Dynamical / Burst Regime |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| ***HBB* (GRCh38)** | `gram:eaa93bd9aefae073` | `97.04%` | `1.0` | `1.00E-021` | `1.0` | `BASAL_GATED (Standard initiation)` |
| ***TP53* (GRCh38)** | `gram:d375f08877987e15` | `98.01%` | `0.0588` | `1.00E-017` | `0.2833` | `BASAL_GATED (Standard initiation)` |
| ***MYC* P2 (GRCh38)** | `gram:45a75b270a706a52` | `94.48%` | `1.0` | `1.00E-047` | `0.2238` | `HIGH_GAIN_BURSTING (Dense WAKE array, unbuffered)` |
| ***BRCA1* Active (GRCh38)** | `gram:811a239bf610f632` | `96.58%` | `1.0` | `1.00E-024` | `0.1333` | `SYNCHRONIZED_QUEUE (Pol II PAUSE buffer present)` |
| ***BRCA1* 5mC Silenced** | `gram:a907112fec43dbe0` | `91.39%` | `0.0769` | `1.00E-013` | `0.0722` | `BASAL_GATED (Standard initiation)` |
### Planned Next Milestones (`M6`–`M10`)
- **M6 — Manuscript Consolidation (`docs/PAPER_GRAMMAR_VS_INCIDENTAL_SHAPE.md`):** Restructure Sections 1–6 into a cohesive, publication-ready manuscript draft with unified notation and empirical tables.
- **M7 — Multi-Kilobase Loci & 3D Gate Visualization (`viewer.html`):** Extend `--opcodes` and `--analyze-circuit` across full enhancer–promoter–terminator circuits and render decoded check-spot Boolean gates directly onto the 3D DNA trajectory in `viewer.html`.
- **M8 — Falsification Benchmark 1 & 2 (`--falsify-benchmark`):** Implement automated Iso-Physical Spacer Swap invariance tests (preserving `gram:<16-hex>` while distorting spacer 3D geometry) and ClinVar pathogenic vs. benign variant enrichment scoring against high-fragility ($I_i(f) = 1.0$) check spots.
- **M9 — Falsification Benchmark 3 (scRNA-seq Burst Noise vs. `PAUSE` Queue):** Validate $M/G/1$ queueing predictions by testing whether `PAUSE`-gated promoters (`SYNCHRONIZED_QUEUE`) exhibit lower single-cell Fano factor variance than unbuffered `HIGH_GAIN_BURSTING` loci.
- **M10 — Falsification Benchmark 4 (`5mC` Percolation Titration $\rho_c$):** Test step-function transcriptional collapse at $\rho_M \approx \rho_c$ against linear methylation decay across partial-methylation tumor/bisulfite datasets (*BRCA1* $\rho_c = 0.1333$ vs. *TP53* $\rho_c = 0.2833$ vs. *HBB* $\rho_c = 1.0$).
