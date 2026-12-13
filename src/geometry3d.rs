use crate::{compute_shape_tensor, topology::analyze_supercoiling};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Point3D {
    pub step_index: usize,
    pub x_angstrom: f64,
    pub y_angstrom: f64,
    pub z_angstrom: f64,
    pub mgw_angstrom: f64,
    pub ep_kte: f64,
}

/// Reconstructs 3D Cartesian centerline coordinates (Angstroms) integrating step Roll, HelT, and superhelical writhe.
pub fn reconstruct_3d_centerline(
    raw_seq: &str,
    imposed_delta_lk: f64,
) -> Result<Vec<Point3D>, String> {
    let tensor = compute_shape_tensor(raw_seq)?;
    let topo = analyze_supercoiling(&tensor, imposed_delta_lk);

    let mut pts = Vec::with_capacity(tensor.steps.len() + 1);
    let (mut x, mut y, mut z) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut yaw, mut pitch, mut roll_accum) = (0.0_f64, 0.0_f64, 0.0_f64);

    let n = tensor.steps.len() as f64;
    let writhe_radius = if topo.plectoneme_buckled {
        18.0 * topo.delta_wr.abs().min(2.5)
    } else {
        3.5 * topo.delta_wr.abs()
    };

    pts.push(Point3D {
        step_index: 0,
        x_angstrom: x,
        y_angstrom: y,
        z_angstrom: z,
        mgw_angstrom: tensor.steps[0].mgw_angstrom,
        ep_kte: tensor.steps[0].ep_kte,
    });

    for (idx, step) in tensor.steps.iter().enumerate() {
        let helt_rad = step.helt_deg.to_radians();
        let bend_rad = step.roll_deg.to_radians() * 0.45;
        roll_accum += helt_rad;
        pitch += bend_rad * roll_accum.cos();
        yaw += bend_rad * roll_accum.sin();

        let rise = 3.38;
        let phase = 2.0 * std::f64::consts::PI * (idx as f64) / n.max(1.0);
        x += rise * pitch.sin() * yaw.cos() - writhe_radius * phase.sin() / n.max(1.0);
        y += rise * pitch.sin() * yaw.sin() + writhe_radius * phase.cos() / n.max(1.0);
        z += rise * pitch.cos();

        pts.push(Point3D {
            step_index: idx + 1,
            x_angstrom: x,
            y_angstrom: y,
            z_angstrom: z,
            mgw_angstrom: step.mgw_angstrom,
            ep_kte: step.ep_kte,
        });
    }

    Ok(pts)
}

pub fn export_pdb_backbone(raw_seq: &str, imposed_delta_lk: f64) -> Result<String, String> {
    let pts = reconstruct_3d_centerline(raw_seq, imposed_delta_lk)?;
    let bases: Vec<char> = raw_seq
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect();
    let mut out = String::from("HEADER    DNA SHAPE-SPACE 3D BIOPHYSICAL CENTERLINE\n");
    for (i, p) in pts.iter().enumerate() {
        let base = bases.get(i).copied().unwrap_or('N');
        let res = match base {
            'A' => "DA ",
            'T' => "DT ",
            'C' => "DC ",
            'G' => "DG ",
            'M' => "5CM",
            _ => "DN ",
        };
        out.push_str(&format!(
            "ATOM  {:>5}  P   {} A{:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00{:>6.2}           P\n",
            i + 1,
            res,
            i + 1,
            p.x_angstrom,
            p.y_angstrom,
            p.z_angstrom,
            p.mgw_angstrom
        ));
    }
    out.push_str("END\n");
    Ok(out)
}
