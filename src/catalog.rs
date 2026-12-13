use crate::{compute_shape_tensor, diagnose_letter_fallacy, SequenceVsShapeComparison};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FailureBenchmarkCase {
    pub id: String,
    pub category: String,
    pub biological_context: String,
    pub reference_source: String,
    pub seq_a: String,
    pub seq_b: String,
    pub comparison: SequenceVsShapeComparison,
    pub mean_mgw_a: f64,
    pub mean_mgw_b: f64,
    pub mean_ep_a: f64,
    pub mean_ep_b: f64,
}

fn summarize_means(seq: &str) -> Result<(f64, f64), String> {
    let t = compute_shape_tensor(seq)?;
    let n = t.steps.len() as f64;
    let mgw = t.steps.iter().map(|s| s.mgw_angstrom).sum::<f64>() / n;
    let ep = t.steps.iter().map(|s| s.ep_kte).sum::<f64>() / n;
    Ok((mgw, ep))
}

pub fn run_catalog_benchmarks() -> Result<Vec<FailureBenchmarkCase>, String> {
    let specs = vec![
        ("CAT-001", "ISO_PHYSICAL_PERMUTATION", "Poly-dA vs Poly-dT A-tract: 0% 1D identity yet identical narrow MGW (~3.5 A) and deep negative EP (~-12.6 kT/e).", "RCSB PDB 1D65 / Rohs et al. Nature 2009", "AAAAAAAAAAAA", "TTTTTTTTTTTT"),
        ("CAT-002", "CRYPTIC_BIOPHYSICAL_COLLAPSE", "Central CG insertion in A-tract: 75% 1D identity preserved, local stiffness & EP rupture at CG hinge.", "JASPAR MA0077.1 / DNAshape benchmark", "AAAAAAAA", "AAACGAAA"),
        ("CAT-003", "TATA_BOX_HINGE_ANOMALY", "Canonical TATA-box (TATAAAAG) vs GC variant (TGCAAAAG): TA step provides low stiffness (0.25) for TBP 80-deg kink.", "RCSB PDB 1TGH / JASPAR MA0108.3", "TATAAAAG", "TGCAAAAG"),
        ("CAT-004", "A_TRACT_PHASING_CURVATURE", "10.5-bp phased A-tracts vs out-of-phase A-tracts: identical base composition, opposite macroscopic bending.", "Koo, Wu & Crothers Nature 1986", "AAAAACCCCCAAAAACCCCC", "AAAAACCCCAAAAACCCCCC"),
        ("CAT-005", "CPG_METHYLATION_STIFFENING", "Unmethylated CpG (AAACGAAA) vs 5-methylcytosine (AAAMGAAA): identical Watson-Crick pairing, yet 5mC stiffens duplex (0.32->0.78) and narrows MGW.", "Lazarovici et al. PNAS 2013 / DeepDNAshape", "AAACGAAA", "AAAMGAAA"),
    ];
    let mut out = Vec::with_capacity(specs.len());
    for (id, cat, ctx, src, sa, sb) in specs {
        let cmp = diagnose_letter_fallacy(sa, sb)?;
        let (mgw_a, ep_a) = summarize_means(sa)?;
        let (mgw_b, ep_b) = summarize_means(sb)?;
        out.push(FailureBenchmarkCase {
            id: id.into(),
            category: cat.into(),
            biological_context: ctx.into(),
            reference_source: src.into(),
            seq_a: sa.into(),
            seq_b: sb.into(),
            comparison: cmp,
            mean_mgw_a: mgw_a,
            mean_mgw_b: mgw_b,
            mean_ep_a: ep_a,
            mean_ep_b: ep_b,
        });
    }
    Ok(out)
}
