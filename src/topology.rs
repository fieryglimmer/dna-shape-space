use crate::{compute_shape_tensor, DnaShapeTensor};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SupercoilingState {
    pub length_bp: usize,
    pub relaxed_twist_turns: f64,
    pub sequence_twist_turns: f64,
    pub delta_lk: f64,
    pub delta_tw: f64,
    pub delta_wr: f64,
    pub superhelical_density_sigma: f64,
    pub torsional_stress_pn_nm: f64,
    pub plectoneme_buckled: bool,
    pub regime: String,
}

pub fn analyze_supercoiling(tensor: &DnaShapeTensor, imposed_delta_lk: f64) -> SupercoilingState {
    let n_steps = tensor.steps.len() as f64;
    let relaxed_tw = n_steps / 10.5;
    let seq_tw = tensor.steps.iter().map(|s| s.helt_deg).sum::<f64>() / 360.0;
    let mean_stiffness = tensor.steps.iter().map(|s| s.stiffness).sum::<f64>() / n_steps;
    let max_roll_deg = tensor
        .steps
        .iter()
        .map(|s| s.roll_deg.abs())
        .fold(0.0_f64, f64::max);

    let twist_fraction = (0.38 - 0.14 * (mean_stiffness - 0.5)).clamp(0.18, 0.45);
    let delta_tw = imposed_delta_lk * twist_fraction;
    let delta_wr = imposed_delta_lk - delta_tw;
    let sigma = if relaxed_tw > 0.0 {
        imposed_delta_lk / relaxed_tw
    } else {
        0.0
    };

    let c_eff = 320.0 + 140.0 * mean_stiffness;
    let contour_nm = (n_steps * 0.34).max(0.34);
    let torque_pn_nm = c_eff * (2.0 * std::f64::consts::PI * delta_tw.abs()) / contour_nm;

    let buckling_thresh = (0.055 - 0.002 * (max_roll_deg - 3.0).max(0.0)).clamp(0.032, 0.060);
    let buckled = sigma.abs() >= buckling_thresh && tensor.length_bp >= 20;

    let regime = if buckled && 0.0 > sigma {
        "NEGATIVE_PLECTONEME_BUCKLED (Underwound supercoil; strand-separation & cruciform/Z-DNA prone)".into()
    } else if buckled && sigma > 0.0 {
        "POSITIVE_PLECTONEME_BUCKLED (Overwound ahead of polymerase; nucleosome eviction pressure)"
            .into()
    } else if 0.0 > sigma {
        "UNDERWOUND_PRE_BUCKLING (Torsional stress stored in Tw + Wr without plectoneme collapse)"
            .into()
    } else if sigma > 0.0 {
        "OVERWOUND_PRE_BUCKLING (Positive torsional strain)".into()
    } else {
        "RELAXED_B_DNA (Delta_Lk = 0)".into()
    };

    SupercoilingState {
        length_bp: tensor.length_bp,
        relaxed_twist_turns: relaxed_tw,
        sequence_twist_turns: seq_tw,
        delta_lk: imposed_delta_lk,
        delta_tw,
        delta_wr,
        superhelical_density_sigma: sigma,
        torsional_stress_pn_nm: torque_pn_nm,
        plectoneme_buckled: buckled,
        regime,
    }
}

pub fn analyze_sequence_supercoiling(
    raw_seq: &str,
    imposed_delta_lk: f64,
) -> Result<SupercoilingState, String> {
    let tensor = compute_shape_tensor(raw_seq)?;
    Ok(analyze_supercoiling(&tensor, imposed_delta_lk))
}
