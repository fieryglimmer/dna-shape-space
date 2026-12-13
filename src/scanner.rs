use crate::{compute_shape_tensor, topology::analyze_supercoiling};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WindowHotspot {
    pub start_bp: usize,
    pub end_bp: usize,
    pub shape_fingerprint: String,
    pub mean_mgw_angstrom: f64,
    pub mean_ep_kte: f64,
    pub mean_stiffness: f64,
    pub torsional_stress_pn_nm: f64,
    pub plectoneme_buckled: bool,
    pub hotspot_flag: String,
}

pub fn scan_genomic_windows(
    raw_seq: &str,
    window_bp: usize,
    step_bp: usize,
    imposed_delta_lk: f64,
) -> Result<Vec<WindowHotspot>, String> {
    let cleaned: String = raw_seq.chars().filter(|c| !c.is_whitespace()).collect();
    if window_bp < 4 || step_bp == 0 || window_bp > cleaned.len() {
        return Err("Invalid sliding window parameters for sequence length".into());
    }

    let mut out = Vec::new();
    let mut start = 0;
    while cleaned.len() >= start + window_bp {
        let sub = &cleaned[start..(start + window_bp)];
        let tensor = compute_shape_tensor(sub)?;
        let topo = analyze_supercoiling(&tensor, imposed_delta_lk);
        let n = tensor.steps.len() as f64;
        let mean_mgw = tensor.steps.iter().map(|s| s.mgw_angstrom).sum::<f64>() / n;
        let mean_ep = tensor.steps.iter().map(|s| s.ep_kte).sum::<f64>() / n;
        let mean_stiff = tensor.steps.iter().map(|s| s.stiffness).sum::<f64>() / n;

        let flag = if topo.plectoneme_buckled && -10.5 >= mean_ep {
            "PLECTONEME_AND_ELECTROSTATIC_CLAMP_HOTSPOT".into()
        } else if topo.plectoneme_buckled {
            "PLECTONEME_BUCKLING_HOTSPOT".into()
        } else if 3.80 >= mean_mgw && -11.0 >= mean_ep {
            "NARROW_MINOR_GROOVE_ELECTROSTATIC_TRAP".into()
        } else {
            "BASELINE_B_DNA".into()
        };

        out.push(WindowHotspot {
            start_bp: start,
            end_bp: start + window_bp,
            shape_fingerprint: tensor.shape_fingerprint,
            mean_mgw_angstrom: mean_mgw,
            mean_ep_kte: mean_ep,
            mean_stiffness: mean_stiff,
            torsional_stress_pn_nm: topo.torsional_stress_pn_nm,
            plectoneme_buckled: topo.plectoneme_buckled,
            hotspot_flag: flag,
        });
        start += step_bp;
    }
    Ok(out)
}
