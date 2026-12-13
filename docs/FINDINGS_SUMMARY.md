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
