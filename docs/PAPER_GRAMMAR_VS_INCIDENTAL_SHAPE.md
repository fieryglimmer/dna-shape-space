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
## 5. Mathematical Formalization: Sparse State-Tape Algebra & Phase Transitions
Projecting a dense $6 \times N$ biophysical tensor $\mathbf{T} \in \mathbb{R}^{6 \times N}$ onto an ordered sequence of $k \ll N$ check-spot opcodes $\mathcal{P} = \Pi(\mathbf{T}) = \big((o_1, g_1), \dots, (o_k, g_k)\big)$ establishes four predictive invariants (`src/math_model.rs` / `--analyze-circuit`):
1. **Dimensional Compression ($1 - k / 6N$):** Compresses continuous sequence-shape trajectories by $>90\%$ into scale-invariant equivalence classes (`gram:<16-hex>`).
2. **Finite-State Automaton & Queueing Dynamics:** `DIE` acts as an absorbing state ($P(\text{DIE} \to \text{DIE}) = 1$), `PAUSE` (`+20..+65 bp`) acts as an $M/G/1$ release queue for low-noise synchronized firing, and unbuffered high-$m$ `WAKE` arrays drive high-gain transcriptional bursting.
3. **Boolean Sensitivity & Silencing Resilience:** Single-point `AND` hinges exhibit maximal Boolean influence $I_i(f) = 1$ (explaining catastrophic `-28 A>G` single-base rupture), whereas $m$-fold redundant `WAKE` (`OR`) arrays resist random point silencing as $P(\text{silencing}) \approx p^m$.
4. **Epigenetic Percolation Threshold ($\rho_c$):** Silencing occurs via a sharp phase transition when `5mC` methylation density crosses $\rho_c \approx N_{\text{WAKE}} / N_{\text{CpG}}$, flipping the locus from a conducting `OR`-primed state to an insulating `NOT`-locked state.
## 6. Detailed Mathematical Extrapolation & Literature Positioning

Moving genomic modeling from dense Euclidean vector spaces ($\mathbb{R}^{6 \times N}$) to sparse, finite-state operational algebras over directed graphs allows us to extrapolate the dynamical behavior of any regulatory locus using four mathematical structures:

### 6.1 Compression Ratio & Scale-Invariant Equivalence Classes
Instead of representing a locus of length $N$ base pairs as a dense $6 \times N$ real-valued tensor $\mathbf{T} \in \mathbb{R}^{6 \times N}$, the check-spot extractor projects $\mathbf{T}$ via a sparse operator $\Pi$ onto an ordered tuple of $k$ control events ($k \ll N$):
$$\mathcal{P} = \Pi(\mathbf{T}) = \big((o_1, g_1), (o_2, g_2), \dots, (o_k, g_k)\big), \quad o_i \in \Sigma_{\text{op}}, \; g_i \in \Sigma_{\text{gate}}$$
* **Empirical Compression:** *TP53* ($N = 151\text{ bp}$) compresses from $906$ continuous floats down to $k = 18$ discrete opcodes ($98.01\%$ reduction across two unique gate classes: `OR`, `XOR`). *HBB* ($N = 141\text{ bp}$) compresses from $846$ floats down to $k = 25$ discrete opcodes ($97.04\%$ reduction).
* **Scale Invariance:** Because neutral spacer regions between check spots are quotiented out ($\text{spacer} \sim \varepsilon$), a $10\text{ kb}$ enhancer–promoter–terminator circuit and a $150\text{ bp}$ minimal synthetic promoter with the same ordered opcode chain map to the exact same content-addressed equivalence class (`gram:<16-hex>`).

### 6.2 Finite-State Automaton (FSA) & Queueing Dynamics
Each locus defines a 7-state finite automaton $S = \{\text{SLEEP}, \text{WAKE}, \text{PAUSE}, \text{OPERATE}, \text{INTERRUPT}, \text{KILL}, \text{DIE}\}$ driven by a cellular input vector $\mathbf{u}(t) = (\text{TF}_{\text{pioneer}}, \text{TF}_{\text{core}}, \text{P-TEFb}, \text{5mC}, \Delta Lk)$:
$$P(S_{t+1} \mid S_t, \mathbf{u}_t) = \mathbf{M}(\mathbf{u}_t)$$
* **Absorbing vs. Recurrent Gated States:** `DIE` is an absorbing state ($P(\text{DIE} \to \text{DIE}) = 1$): once *TP53*'s `DIE` (`XOR`) checkpoint triggers terminal senescence or apoptosis, no physiological input vector returns the circuit to `WAKE`. Conversely, `SLEEP` (`5mC`) and `PAUSE` (`+20..+65 bp`) are recurrent gated states: `SLEEP` requires a `WAKE` (`OR`) pioneer/demethylation operator to unlock the `NOT` gate, whereas `PAUSE` is a single-step hair-trigger transition into `OPERATE`.
* **Transcriptional Bursting via Queueing Theory ($M/G/1$):** Promoters containing a `PAUSE` check spot (*BRCA1* active) function as an $M/G/1$ release queue, yielding low-variance, synchronized transcriptional firing upon signal arrival. `PAUSE`-free circuits with dense `WAKE` arrays (*MYC* P2, $m = 47$ `WAKE` gates feeding $1$ `OPERATE` gate) extrapolate to high-gain, noisy transcriptional bursts.

### 6.3 Boolean Sensitivity & Fragility Calculus
For a promoter's Boolean circuit $f(x_1, \dots, x_k) \in \{0, 1\}$ over $k$ check spots, the discrete partial derivative (Boolean influence / fragility) of check spot $i$ is:
$$I_i(f) = \Pr_{x}\big[f(x) \neq f(x^{\oplus i})\big]$$
* **Single-Point Fragility (`AND` / `OPERATE`):** At an `AND` hinge (such as *HBB*'s TATA box), $I_{\text{TATA}}(f) = 1.0$ when co-factors are present—meaning a single base edit out of $141\text{ bp}$ (`-28 A>G`, $0.71\%$ sequence change) collapses $f: 1 \to 0$.
* **Redundant Fault Tolerance (`OR` / `WAKE`):** Across $m$ redundant `WAKE` (`OR`) check spots (such as *MYC*'s $m = 47$), random point silencing scales exponentially as $P(\text{silencing}) \approx p^m$. At per-spot mutation probability $p = 0.1$, $0.1^{47} = 10^{-47}$, explaining mathematically why oncogenic drivers pack dozens of `WAKE` check spots to become mutation-proof while *HBB* relies on a fragile single-point `AND` hinge.

### 6.4 Epigenetic Percolation & Phase Transition ($\rho_c$)
Comparing unmethylated *BRCA1* (`gram:811a239bf610f632`: `WAKE:24`, `SLEEP:0`, `PAUSE:1`) against `5mC`-hypermethylated *BRCA1* (`gram:a907112fec43dbe0`: `SLEEP:60`, `WAKE:13`, `PAUSE:0`) reveals a sharp percolation phase transition as `5mC` density $\rho_M$ crosses a critical threshold $\rho_c$:
$$\rho_c \approx \frac{N_{\text{WAKE}}}{w_{\text{MBD}} \cdot N_{\text{CpG}}}$$
where $w_{\text{MBD}} \approx 15\text{ bp}$ models the cooperative nucleosome / methyl-binding domain spreading footprint per methylated `CpG` dinucleotide. Below $\rho_c$, the locus operates in a conducting `OR`-primed phase; above $\rho_c$, `NOT` locks overwhelm `WAKE` priming and the promoter transitions into an insulating silenced phase ($\rho_c = 0.1333$ for *BRCA1* vs. $1.0000$ for CpG-poor *HBB*).
### 6.5 Synthesis Across Prior Literature
Prior research developed adjacent pieces in isolation without unifying them into a content-addressed operational control algebra (`gram:<16-hex>`) that treats bulk 3D DNA shape as diagnostic exhaust:

| Prior Tradition | Key Pioneers | Core Contribution | Unbridged Gap Addressed Here |
| :--- | :--- | :--- | :--- |
| **Boolean Gene Networks** | Stuart Kauffman (1969), René Thomas (1973) | Modeled gene regulation as logical `AND`/`OR`/`NOT` state machines with dynamical attractors. | Treated **whole genes** as single binary nodes (`ON`/`OFF`), omitting sub-gene check-spot opcodes (`PAUSE`, `INTERRUPT`, `KILL`, `DIE`) inside individual promoters. |
| **Biophysical DNA Shape Readout** | Remo Rohs, Tamar Schlick, Richard Mann | Demonstrated that `MGW`, `ProT`, `Roll`, `HelT`, and electrostatic potential (`EP`) guide protein readout beyond 1D letters. | Treated dense 3D shape across *every* base pair as primary causal signal, drowning sparse syntactic check spots in smooth stacking exhaust ($r > 0.94$). |
| **Synthetic Genetic Circuits** | Christopher Voigt, Drew Endy, Michael Elowitz | Engineered synthetic `AND`/`NAND`/`NOR` gates and toggle switches using recombinases and CRISPRi. | Treated logic gates as artificial engineered parts bolted onto DNA rather than decoding native human promoters (*HBB*, *TP53*, *MYC*, *BRCA1*) as natural finite-state opcode tapes. |
| **Epigenomics & Chromatin States** | Adrian Bird, Bradley Bernstein (ChromHMM) | Mapped `5mC` methylation and combinatorial chromatin states genome-wide. | Treated epigenetic marks as static annotation tracks rather than mutable `SLEEP` (`NOT`) registers inside a unified runtime instruction set. |
