use crate::{compute_shape_tensor, DnaShapeStep, DnaShapeTensor};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DualModelCorrelation {
    pub length_bp: usize,
    pub fingerprint_2mer: String,
    pub fingerprint_5mer: String,
    pub mgw_pearson_r: f64,
    pub ep_pearson_r: f64,
    pub stiffness_pearson_r: f64,
    pub mgw_rmse_angstrom: f64,
    pub max_contextual_shift_step: usize,
    pub max_contextual_shift_delta: f64,
    pub hypothesis_regime: String,
}

fn flank_modifier(
    left2: Option<u8>,
    left1: Option<u8>,
    right1: Option<u8>,
    right2: Option<u8>,
) -> (f64, f64, f64, f64, f64, f64) {
    let is_at = |b: Option<u8>| matches!(b, Some(b'A') | Some(b'T'));
    let is_gc = |b: Option<u8>| matches!(b, Some(b'G') | Some(b'C') | Some(b'M'));
    let is_5mc = |b: Option<u8>| matches!(b, Some(b'M'));

    let at_flank = [left2, left1, right1, right2]
        .into_iter()
        .filter(|&x| is_at(x))
        .count() as f64;
    let gc_flank = [left2, left1, right1, right2]
        .into_iter()
        .filter(|&x| is_gc(x))
        .count() as f64;
    let mc_flank = [left2, left1, right1, right2]
        .into_iter()
        .filter(|&x| is_5mc(x))
        .count() as f64;

    // Cooperative hydration spine narrowing in extended AT-rich pentamers vs GC-flank widening
    let d_mgw = -0.14 * (at_flank - 2.0) + 0.09 * (gc_flank - 2.0) - 0.12 * mc_flank;
    let d_prot = -0.85 * (at_flank - 2.0) + 0.55 * (gc_flank - 2.0);
    let d_roll = 0.45 * (gc_flank - at_flank);
    let d_helt = 0.25 * (at_flank - gc_flank);
    let d_ep = -0.42 * (at_flank - 2.0) + 0.30 * (gc_flank - 2.0) - 0.25 * mc_flank;
    let d_stiff = 0.04 * (at_flank - 2.0) + 0.07 * mc_flank;
    (d_mgw, d_prot, d_roll, d_helt, d_ep, d_stiff)
}

/// Computes the 5-mer flanking-context biophysical tensor without altering the 2-mer baseline model.
pub fn compute_pentamer_shape_tensor(raw_seq: &str) -> Result<DnaShapeTensor, String> {
    let base_tensor = compute_shape_tensor(raw_seq)?;
    let cleaned: Vec<u8> = raw_seq
        .bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .collect();

    let mut steps = Vec::with_capacity(base_tensor.steps.len());
    let mut hasher = Sha256::new();
    hasher.update(b"DNA_SHAPE_5MER_CONTEXT_V1:");

    for (i, s2) in base_tensor.steps.iter().enumerate() {
        let l2 = if i >= 2 { Some(cleaned[i - 2]) } else { None };
        let l1 = if i >= 1 { Some(cleaned[i - 1]) } else { None };
        let r1 = cleaned.get(i + 2).copied();
        let r2 = cleaned.get(i + 3).copied();
        let (dm, dp, dr, dh, de, ds) = flank_modifier(l2, l1, r1, r2);

        let mgw = (s2.mgw_angstrom + dm).clamp(2.8, 7.2);
        let prot = (s2.prot_deg + dp).clamp(-22.0, 5.0);
        let roll = (s2.roll_deg + dr).clamp(-8.0, 14.0);
        let helt = (s2.helt_deg + dh).clamp(28.0, 42.0);
        let ep = (s2.ep_kte + de).clamp(-16.0, -3.0);
        let stiff = (s2.stiffness + ds).clamp(0.10, 0.99);

        hasher.update(((mgw * 10.0).round() as i32).to_le_bytes());
        hasher.update(((ep * 10.0).round() as i32).to_le_bytes());
        hasher.update(((stiff * 10.0).round() as i32).to_le_bytes());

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

    let digest = hex::encode(hasher.finalize());
    Ok(DnaShapeTensor {
        length_bp: base_tensor.length_bp,
        steps,
        shape_fingerprint: format!("genome5m:{}", &digest[..32]),
    })
}

fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    if 2.0 > n {
        return 1.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    let denom = (dx2 * dy2).sqrt();
    if 1e-12 > denom {
        1.0
    } else {
        (num / denom).clamp(-1.0, 1.0)
    }
}

/// Correlates 2-mer local mechanics vs 5-mer syntactic context to test where functional rules drive emergent shape.
pub fn correlate_2mer_vs_5mer(raw_seq: &str) -> Result<DualModelCorrelation, String> {
    let t2 = compute_shape_tensor(raw_seq)?;
    let t5 = compute_pentamer_shape_tensor(raw_seq)?;

    let mgw2: Vec<f64> = t2.steps.iter().map(|s| s.mgw_angstrom).collect();
    let mgw5: Vec<f64> = t5.steps.iter().map(|s| s.mgw_angstrom).collect();
    let ep2: Vec<f64> = t2.steps.iter().map(|s| s.ep_kte).collect();
    let ep5: Vec<f64> = t5.steps.iter().map(|s| s.ep_kte).collect();
    let st2: Vec<f64> = t2.steps.iter().map(|s| s.stiffness).collect();
    let st5: Vec<f64> = t5.steps.iter().map(|s| s.stiffness).collect();

    let mut sq_err = 0.0;
    let mut max_idx = 0;
    let mut max_delta = 0.0;
    for (i, (&a, &b)) in mgw2.iter().zip(mgw5.iter()).enumerate() {
        let d = (a - b).abs();
        sq_err += d * d;
        if d > max_delta {
            max_delta = d;
            max_idx = i;
        }
    }
    let rmse = (sq_err / (mgw2.len() as f64)).sqrt();
    let r_mgw = pearson_r(&mgw2, &mgw5);
    let r_ep = pearson_r(&ep2, &ep5);
    let r_st = pearson_r(&st2, &st5);

    let regime = if 0.85 > r_mgw || rmse >= 0.25 {
        "NON_LOCAL_SYNTACTIC_CONTEXT_DOMINANT (Flanking grammar overrides local 2-mer mechanics; shape is an emergent readout of sequence rules)".into()
    } else {
        "LOCAL_STACKING_CONCORDANT (2-mer physics and 5-mer syntax tightly coupled; incidental local geometry)".into()
    };

    Ok(DualModelCorrelation {
        length_bp: t2.length_bp,
        fingerprint_2mer: t2.shape_fingerprint,
        fingerprint_5mer: t5.shape_fingerprint,
        mgw_pearson_r: r_mgw,
        ep_pearson_r: r_ep,
        stiffness_pearson_r: r_st,
        mgw_rmse_angstrom: rmse,
        max_contextual_shift_step: max_idx,
        max_contextual_shift_delta: max_delta,
        hypothesis_regime: regime,
    })
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GrammarHotspot {
    pub step_index: usize,
    pub pentamer_window: String,
    pub mgw_2mer_angstrom: f64,
    pub mgw_5mer_angstrom: f64,
    pub delta_mgw_angstrom: f64,
    pub delta_ep_kte: f64,
    pub classification: String,
}

pub fn scan_grammar_hotspots(
    raw_seq: &str,
    min_delta_mgw: f64,
) -> Result<Vec<GrammarHotspot>, String> {
    let t2 = compute_shape_tensor(raw_seq)?;
    let t5 = compute_pentamer_shape_tensor(raw_seq)?;
    let cleaned: String = raw_seq
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect();
    let bytes = cleaned.as_bytes();

    let mut spots = Vec::new();
    for (i, (s2, s5)) in t2.steps.iter().zip(t5.steps.iter()).enumerate() {
        let d_mgw = (s5.mgw_angstrom - s2.mgw_angstrom).abs();
        if d_mgw >= min_delta_mgw {
            let win_start = i.saturating_sub(2);
            let win_end = (i + 3).min(bytes.len());
            let motif = std::str::from_utf8(&bytes[win_start..win_end]).unwrap_or("?????");
            spots.push(GrammarHotspot {
                step_index: i,
                pentamer_window: motif.to_string(),
                mgw_2mer_angstrom: s2.mgw_angstrom,
                mgw_5mer_angstrom: s5.mgw_angstrom,
                delta_mgw_angstrom: d_mgw,
                delta_ep_kte: (s5.ep_kte - s2.ep_kte).abs(),
                classification: "SYNTACTIC_GRAMMAR_OVERRIDE_LOCUS".into(),
            });
        }
    }
    Ok(spots)
}
