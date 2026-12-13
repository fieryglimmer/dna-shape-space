use crate::{
    compute_shape_tensor, grammar_correlator::scan_grammar_hotspots, topology::analyze_supercoiling,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CheckSpotOpcode {
    pub step_index: usize,
    pub motif_window: String,
    pub opcode: String,
    pub boolean_gate: String,
    pub trigger_rule: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ControlTapeProgram {
    pub grammar_id: String,
    pub length_bp: usize,
    pub check_spots: Vec<CheckSpotOpcode>,
    pub active_gates: Vec<String>,
    pub execution_summary: String,
}

pub fn decode_control_tape(
    raw_seq: &str,
    imposed_delta_lk: f64,
) -> Result<ControlTapeProgram, String> {
    let tensor = compute_shape_tensor(raw_seq)?;
    let topo = analyze_supercoiling(&tensor, imposed_delta_lk);
    let overrides = scan_grammar_hotspots(raw_seq, 0.35)?;
    let cleaned: String = raw_seq
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect();

    let mut spots = Vec::new();
    let mut gates = Vec::new();

    for (i, step) in tensor.steps.iter().enumerate() {
        let win_end = (i + 6).min(cleaned.len());
        let win = &cleaned[i..win_end];

        if win.contains('M') {
            spots.push(CheckSpotOpcode {
                step_index: i,
                motif_window: win.to_string(),
                opcode: "SLEEP".into(),
                boolean_gate: "NOT_GATE".into(),
                trigger_rule: "5mC epigenetic flag locks locus; blocks activator recruitment"
                    .into(),
            });
            if !gates.contains(&"NOT_GATE".to_string()) {
                gates.push("NOT_GATE".into());
            }
        } else if win.starts_with("TATA") || win.starts_with("CATA") {
            spots.push(CheckSpotOpcode {
                step_index: i,
                motif_window: win.to_string(),
                opcode: "OPERATE".into(),
                boolean_gate: "AND_GATE".into(),
                trigger_rule: "Core TBP/TFIID initiation hinge; requires co-factor coincidence"
                    .into(),
            });
            if !gates.contains(&"AND_GATE".to_string()) {
                gates.push("AND_GATE".into());
            }
        } else if 0.26 >= step.stiffness
            && i > 0
            && i + 2 < tensor.steps.len()
            && tensor.steps[i - 1].stiffness >= 0.85
        {
            spots.push(CheckSpotOpcode {
                step_index: i,
                motif_window: win.to_string(),
                opcode: "KILL".into(),
                boolean_gate: "NAND_GATE".into(),
                trigger_rule:
                    "Abrupt flexible hinge rupture inside rigid tract aborts read-through".into(),
            });
            if !gates.contains(&"NAND_GATE".to_string()) {
                gates.push("NAND_GATE".into());
            }
        } else if i >= 20
            && 65 >= i
            && (win.starts_with("GCGC") || win.starts_with("CCGG") || win.starts_with("GGCC"))
        {
            spots.push(CheckSpotOpcode {
                step_index: i,
                motif_window: win.to_string(),
                opcode: "PAUSE".into(),
                boolean_gate: "AND_GATE".into(),
                trigger_rule:
                    "Promoter-proximal Pol II buffer (+20..+65 bp); awaits P-TEFb release".into(),
            });
        }
    }

    for ov in overrides {
        spots.push(CheckSpotOpcode {
            step_index: ov.step_index,
            motif_window: ov.pentamer_window,
            opcode: "WAKE".into(),
            boolean_gate: "OR_GATE".into(),
            trigger_rule: "Non-local flanking grammar override primes chromatin competence".into(),
        });
        if !gates.contains(&"OR_GATE".to_string()) {
            gates.push("OR_GATE".into());
        }
    }

    if topo.plectoneme_buckled {
        let mid = tensor.steps.len() / 2;
        let win = &cleaned[mid..(mid + 6).min(cleaned.len())];
        let is_death_cascade = cleaned.contains("GGCGCTAAAAG") || cleaned.contains("AGACATGCCT");
        spots.push(CheckSpotOpcode {
            step_index: mid,
            motif_window: win.to_string(),
            opcode: if is_death_cascade {
                "DIE".into()
            } else {
                "INTERRUPT".into()
            },
            boolean_gate: "XOR_GATE".into(),
            trigger_rule: if is_death_cascade {
                "Terminal stress-response checkpoint (TP53 apoptosis/senescence cascade)".into()
            } else {
                "Superhelical plectoneme circuit-breaker trips under torsional stress".into()
            },
        });
        if !gates.contains(&"XOR_GATE".to_string()) {
            gates.push("XOR_GATE".into());
        }
    }

    spots.sort_by_key(|s| s.step_index);

    // Content-addressed grammar hash over ordered opcodes & Boolean gates (ignoring incidental spacer geometry)
    let mut hasher = Sha256::new();
    hasher.update(b"DNA_CONTROL_GRAMMAR_V1:");
    for s in &spots {
        hasher.update(s.opcode.as_bytes());
        hasher.update(b":");
        hasher.update(s.boolean_gate.as_bytes());
        hasher.update(b";");
    }
    let gram_id = format!("gram:{}", &hex::encode(hasher.finalize())[..16]);
    let summary = format!(
        "{} check spots decoded ({} active Boolean gate types) -> {}",
        spots.len(),
        gates.len(),
        gram_id
    );

    Ok(ControlTapeProgram {
        grammar_id: gram_id,
        length_bp: tensor.length_bp,
        check_spots: spots,
        active_gates: gates,
        execution_summary: summary,
    })
}
