use crate::opcodes::decode_control_tape;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CircuitMathMetrics {
    pub grammar_id: String,
    pub length_bp: usize,
    pub dense_tensor_floats: usize,
    pub sparse_check_spots: usize,
    pub compression_ratio: f64,
    pub wake_redundancy_m: usize,
    pub silencing_resilience_p10: f64,
    pub max_single_point_fragility: f64,
    pub critical_5mc_threshold_rho_c: f64,
    pub phase_state: String,
    pub burst_regime: String,
}

pub fn analyze_circuit_math(
    raw_seq: &str,
    imposed_delta_lk: f64,
) -> Result<CircuitMathMetrics, String> {
    let prog = decode_control_tape(raw_seq, imposed_delta_lk)?;
    let dense_floats = prog.length_bp * 6;
    let k = prog.check_spots.len();
    let compression = if dense_floats > 0 {
        1.0 - (k as f64 / dense_floats as f64)
    } else {
        0.0
    };

    let wake_m = prog
        .check_spots
        .iter()
        .filter(|s| s.opcode == "WAKE")
        .count();
    let sleep_n = prog
        .check_spots
        .iter()
        .filter(|s| s.opcode == "SLEEP")
        .count();
    let has_and = prog
        .check_spots
        .iter()
        .any(|s| s.boolean_gate == "AND_GATE");
    let has_pause = prog.check_spots.iter().any(|s| s.opcode == "PAUSE");

    let resilience = 0.1_f64.powi(wake_m.min(300) as i32);
    let fragility = if has_and {
        1.0
    } else if wake_m > 0 {
        1.0 / (wake_m as f64)
    } else {
        0.0
    };

    let cpg_sites = raw_seq
        .to_ascii_uppercase()
        .as_bytes()
        .windows(2)
        .filter(|w| w == b"CG" || w == b"MG")
        .count()
        .max(1);
    let rho_c = ((wake_m as f64) / ((cpg_sites as f64) * 15.0)).clamp(0.0, 1.0);

    let phase = if sleep_n > wake_m {
        "INSULATING_PHASE (SLEEP / NOT_GATE dominant)".to_string()
    } else {
        "CONDUCTING_PHASE (WAKE / OR_GATE active)".to_string()
    };

    let burst = if has_pause {
        "SYNCHRONIZED_QUEUE (Pol II PAUSE buffer present)".to_string()
    } else if wake_m >= 30 {
        "HIGH_GAIN_BURSTING (Dense WAKE array, unbuffered)".to_string()
    } else {
        "BASAL_GATED (Standard initiation)".to_string()
    };

    Ok(CircuitMathMetrics {
        grammar_id: prog.grammar_id,
        length_bp: prog.length_bp,
        dense_tensor_floats: dense_floats,
        sparse_check_spots: k,
        compression_ratio: (compression * 10000.0).round() / 10000.0,
        wake_redundancy_m: wake_m,
        silencing_resilience_p10: resilience,
        max_single_point_fragility: (fragility * 10000.0).round() / 10000.0,
        critical_5mc_threshold_rho_c: (rho_c * 10000.0).round() / 10000.0,
        phase_state: phase,
        burst_regime: burst,
    })
}
