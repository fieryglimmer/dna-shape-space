pub mod catalog;
pub mod geometry3d;
pub mod grammar_correlator;
pub mod math_model;
pub mod opcodes;
pub mod provenance;
pub mod scanner;
pub mod topology;
pub mod wasm;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DnaShapeStep {
    pub position: usize,
    pub mgw_angstrom: f64,
    pub prot_deg: f64,
    pub roll_deg: f64,
    pub helt_deg: f64,
    pub ep_kte: f64,
    pub stiffness: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DnaShapeTensor {
    pub length_bp: usize,
    pub steps: Vec<DnaShapeStep>,
    pub shape_fingerprint: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SequenceVsShapeComparison {
    pub length_bp: usize,
    pub sequence_identity: f64,
    pub shape_similarity: f64,
    pub min_step_similarity: f64,
    pub failure_mode: String,
}

fn canonical_base(b: u8) -> Result<u8, String> {
    match b.to_ascii_uppercase() {
        b'A' => Ok(b'A'),
        b'C' => Ok(b'C'),
        b'G' => Ok(b'G'),
        b'T' | b'U' => Ok(b'T'),
        b'M' => Ok(b'M'),
        other => Err(format!("Invalid nucleotide byte: 0x{other:02x}")),
    }
}

fn step_biophysics(d1: u8, d2: u8, a_tract_neighbor: bool) -> (f64, f64, f64, f64, f64, f64) {
    match (d1, d2) {
        (b'A', b'A') | (b'T', b'T') => {
            let mgw = if a_tract_neighbor { 3.45 } else { 3.85 };
            let ep = if a_tract_neighbor { -12.8 } else { -11.4 };
            (mgw, -15.2, 0.6, 35.6, ep, 0.92)
        }
        (b'A', b'T') => (3.90, -14.0, -0.8, 33.4, -11.0, 0.85),
        (b'T', b'A') => (5.35, -10.5, 4.8, 36.2, -7.8, 0.25),
        (b'C', b'G') => (5.85, -6.8, 5.4, 34.8, -6.6, 0.22),
        (b'M', b'G') => (4.65, -7.2, 2.1, 34.6, -9.8, 0.78),
        (b'A', b'M') => (4.55, -8.8, 1.4, 34.4, -10.4, 0.62),
        (b'M', b'A') => (4.85, -6.5, 3.0, 34.2, -9.4, 0.56),
        (b'C', b'M') => (4.70, -6.8, 2.4, 34.5, -9.6, 0.72),
        (b'G', b'C') => (5.40, -8.2, 0.4, 34.4, -7.4, 0.68),
        (b'C', b'A') | (b'T', b'G') => (5.60, -9.2, 5.1, 35.2, -7.1, 0.28),
        (b'A', b'C') | (b'G', b'T') => (4.95, -11.6, 1.2, 34.1, -8.6, 0.64),
        (b'G', b'G') | (b'C', b'C') => (5.75, -7.5, 3.2, 33.6, -6.9, 0.74),
        (b'G', b'A') | (b'T', b'C') => (4.65, -12.4, 2.1, 35.8, -9.3, 0.62),
        (b'A', b'G') | (b'C', b'T') => (4.80, -11.8, 2.8, 34.2, -8.9, 0.58),
        _ => (5.00, -10.0, 2.0, 34.5, -8.5, 0.50),
    }
}

pub fn compute_shape_tensor(raw_seq: &str) -> Result<DnaShapeTensor, String> {
    let cleaned: Vec<u8> = raw_seq
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(canonical_base)
        .collect::<Result<Vec<_>, _>>()?;
    if cleaned.is_empty() || cleaned.len() == 1 {
        return Err("DNA sequence must contain at least 2 nucleotides".into());
    }

    let mut steps = Vec::with_capacity(cleaned.len() - 1);
    let mut quant_hasher = Sha256::new();
    quant_hasher.update(b"SUITEMARK_DNA_SHAPE_V1:");

    for i in 0..(cleaned.len() - 1) {
        let left_a = i > 0 && (cleaned[i - 1] == b'A' || cleaned[i - 1] == b'T');
        let right_a = cleaned.len() > i + 2 && (cleaned[i + 2] == b'A' || cleaned[i + 2] == b'T');
        let (mgw, prot, roll, helt, ep, stiff) =
            step_biophysics(cleaned[i], cleaned[i + 1], left_a || right_a);

        quant_hasher.update(((mgw * 10.0).round() as i32).to_le_bytes());
        quant_hasher.update(((ep * 10.0).round() as i32).to_le_bytes());
        quant_hasher.update(((stiff * 10.0).round() as i32).to_le_bytes());

        steps.push(DnaShapeStep {
            position: i,
            mgw_angstrom: mgw,
            prot_deg: prot,
            roll_deg: roll,
            helt_deg: helt,
            ep_kte: ep,
            stiffness: stiff,
        });
    }

    let digest = hex::encode(quant_hasher.finalize());
    Ok(DnaShapeTensor {
        length_bp: cleaned.len(),
        steps,
        shape_fingerprint: format!("genome:{}", &digest[..32]),
    })
}

pub fn diagnose_letter_fallacy(
    seq_a: &str,
    seq_b: &str,
) -> Result<SequenceVsShapeComparison, String> {
    let a: Vec<u8> = seq_a
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(canonical_base)
        .collect::<Result<_, _>>()?;
    let b: Vec<u8> = seq_b
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(canonical_base)
        .collect::<Result<_, _>>()?;
    if a.len() != b.len() || a.is_empty() || a.len() == 1 {
        return Err(
            "Sequences must have equal length >= 2 bp for aligned shape-space comparison".into(),
        );
    }

    let matches = a.iter().zip(b.iter()).filter(|(x, y)| x == y).count();
    let seq_id = (matches as f64) / (a.len() as f64);

    let ta = compute_shape_tensor(seq_a)?;
    let tb = compute_shape_tensor(seq_b)?;
    let mut total_err = 0.0;
    let mut min_step_sim = 1.0_f64;
    for (sa, sb) in ta.steps.iter().zip(tb.steps.iter()) {
        let e_mgw = (sa.mgw_angstrom - sb.mgw_angstrom).abs() / 2.5;
        let e_prot = (sa.prot_deg - sb.prot_deg).abs() / 12.0;
        let e_roll = (sa.roll_deg - sb.roll_deg).abs() / 8.0;
        let e_ep = (sa.ep_kte - sb.ep_kte).abs() / 7.0;
        let e_stiff = (sa.stiffness - sb.stiffness).abs();
        let step_err = ((e_mgw + e_prot + e_roll + e_ep + e_stiff) / 5.0).min(1.0);
        let step_sim = 1.0 - step_err;
        if min_step_sim > step_sim {
            min_step_sim = step_sim;
        }
        total_err += step_err;
    }
    let shape_sim = 1.0 - (total_err / (ta.steps.len() as f64));

    let failure_mode = if 0.35 >= seq_id && shape_sim >= 0.85 {
        "ISO_PHYSICAL_PERMUTATION (0-35% ATCG letter match, >=85% identical 3D MGW/EP/stiffness)"
            .into()
    } else if seq_id >= 0.75 && (0.70 >= shape_sim || 0.45 >= min_step_sim) {
        "CRYPTIC_BIOPHYSICAL_COLLAPSE (>=75% ATCG letter match, severe local 3D hinge/MGW/EP rupture)".into()
    } else {
        "CONCORDANT_OR_INTERMEDIATE".into()
    };

    Ok(SequenceVsShapeComparison {
        length_bp: a.len(),
        sequence_identity: seq_id,
        shape_similarity: shape_sim,
        min_step_similarity: min_step_sim,
        failure_mode,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_catalog_of_failures_iso_physical_permutation() {
        let cmp = diagnose_letter_fallacy("AAAAAAAA", "TTTTTTTT").unwrap();
        assert_eq!(cmp.sequence_identity, 0.0);
        assert!(cmp.shape_similarity > 0.99);
        assert!(cmp.failure_mode.starts_with("ISO_PHYSICAL_PERMUTATION"));
    }

    #[test]
    fn test_catalog_of_failures_cryptic_biophysical_collapse() {
        let cmp = diagnose_letter_fallacy("AAAAAAAA", "AAACGAAA").unwrap();
        assert_eq!(cmp.sequence_identity, 0.75);
        assert!(0.45 >= cmp.min_step_similarity);
        assert!(cmp.failure_mode.starts_with("CRYPTIC_BIOPHYSICAL_COLLAPSE"));
    }

    #[test]
    fn test_es256_provenance_attestation_roundtrip() {
        let tensor = compute_shape_tensor("AAAAAAAA").unwrap();
        let sk_hex = "0102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f20";
        let (manifest, pk_sec1) = provenance::attest_shape_tensor_es256(
            &tensor,
            "did:web:dna-shape-space.org:research",
            "study-1",
            sk_hex,
        )
        .unwrap();
        assert!(provenance::verify_shape_manifest(&manifest, &pk_sec1));
    }

    #[test]
    fn test_supercoiling_plectoneme_buckling() {
        let relaxed =
            topology::analyze_sequence_supercoiling("ATATATATATATATATATATATATATATAT", 0.0).unwrap();
        assert!(!relaxed.plectoneme_buckled);
        let buckled =
            topology::analyze_sequence_supercoiling("ATATATATATATATATATATATATATATAT", -0.22)
                .unwrap();
        assert!(buckled.plectoneme_buckled);
    }

    #[test]
    fn test_expanded_catalog_benchmarks() {
        assert_eq!(catalog::run_catalog_benchmarks().unwrap().len(), 5);
    }

    #[test]
    fn test_3d_centerline_and_5mc_epigenetics() {
        let cmp = diagnose_letter_fallacy("AAACGAAA", "AAAMGAAA").unwrap();
        assert_eq!(cmp.sequence_identity, 0.875);
        assert!(0.65 >= cmp.min_step_similarity);
        let pdb = geometry3d::export_pdb_backbone("ATATATATATATATATATATATATATATAT", -0.22).unwrap();
        assert!(pdb.starts_with("HEADER") && pdb.trim_end().ends_with("END"));
    }

    #[test]
    fn test_sliding_window_genomic_scanner() {
        let seq = "ATATATATATATATATATATATATATATATGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG";
        let wins = scanner::scan_genomic_windows(seq, 24, 12, -0.22).unwrap();
        assert_eq!(wins.len(), 4);
        assert!(wins[0].plectoneme_buckled);
    }

    #[test]
    fn test_dual_2mer_vs_5mer_grammar_correlation() {
        let corr = grammar_correlator::correlate_2mer_vs_5mer("GGGGCGAAAATTTTCCCC").unwrap();
        assert!(corr.mgw_rmse_angstrom > 0.15);
        assert!(corr.fingerprint_2mer.starts_with("genome:"));
        assert!(corr.fingerprint_5mer.starts_with("genome5m:"));
        let spots = grammar_correlator::scan_grammar_hotspots("GGGGCGAAAATTTTCCCC", 0.35).unwrap();
        assert!(!spots.is_empty());
    }

    #[test]
    fn test_opcode_and_boolean_gate_decoder() {
        let prog = opcodes::decode_control_tape("GGCTGGGCATAAAAGTCAGGGCAGAGCCATCTATTGCTTACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACCAT", -0.85).unwrap();
        assert!(prog.grammar_id.starts_with("gram:"));
        assert!(prog.check_spots.iter().any(|s| s.opcode == "OPERATE"));
        assert!(prog.check_spots.iter().any(|s| s.opcode == "INTERRUPT"));
        let asleep = opcodes::decode_control_tape("AAAMGAAAAAAMGAAA", 0.0).unwrap();
        assert!(asleep
            .check_spots
            .iter()
            .any(|s| s.opcode == "SLEEP" && s.boolean_gate == "NOT_GATE"));
    }

    #[test]
    fn test_circuit_math_extrapolation() {
        let m = math_model::analyze_circuit_math("GGCTGGGCATAAAAGTCAGGGCAGAGCCATCTATTGCTTACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACCAT", -0.85).unwrap();
        assert!(m.compression_ratio > 0.90);
        assert_eq!(m.max_single_point_fragility, 1.0);
    }
}
