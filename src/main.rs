use dna_shape_space::{
    catalog::run_catalog_benchmarks, compute_shape_tensor, diagnose_letter_fallacy,
    topology::analyze_sequence_supercoiling,
};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("--compare") => {
            let seq_a = args.get(2).map(String::as_str).unwrap_or("AAAAAAAA");
            let seq_b = args.get(3).map(String::as_str).unwrap_or("AAACGAAA");
            let cmp = diagnose_letter_fallacy(seq_a, seq_b).expect("valid sequences");
            let ta = compute_shape_tensor(seq_a).expect("valid seq_a");
            let tb = compute_shape_tensor(seq_b).expect("valid seq_b");

            println!("=== 1D Sequence vs 3D Biophysical Shape-Space ===");
            println!("Seq A: {} ({})", seq_a, ta.shape_fingerprint);
            println!("Seq B: {} ({})", seq_b, tb.shape_fingerprint);
            println!(
                "1D Identity: {:.1}% | Mean 3D Similarity: {:.1}% | Min Step Similarity: {:.1}%",
                cmp.sequence_identity * 100.0,
                cmp.shape_similarity * 100.0,
                cmp.min_step_similarity * 100.0
            );
            println!("Diagnosis: {}\n", cmp.failure_mode);
            println!("Step | Dinuc A->B | MGW (A)     | EP (kT/e)     | Stiffness");
            println!("-----+------------+-------------+---------------+--------------");
            let (ba, bb) = (seq_a.as_bytes(), seq_b.as_bytes());
            for (sa, sb) in ta.steps.iter().zip(tb.steps.iter()) {
                let i = sa.position;
                let da = std::str::from_utf8(&ba[i..=i + 1]).unwrap_or("??");
                let db = std::str::from_utf8(&bb[i..=i + 1]).unwrap_or("??");
                println!(
                    "{:>4} | {} -> {}   | {:>4.2}->{:>4.2} | {:>5.1}->{:>5.1} | {:>4.2}->{:>4.2}",
                    i,
                    da,
                    db,
                    sa.mgw_angstrom,
                    sb.mgw_angstrom,
                    sa.ep_kte,
                    sb.ep_kte,
                    sa.stiffness,
                    sb.stiffness
                );
            }
        }
        Some("--topology") => {
            let seq = args
                .get(2)
                .map(String::as_str)
                .unwrap_or("ATATATATATATATATATATATATATATAT");
            let dlk = args
                .get(3)
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(-0.22);
            let state = analyze_sequence_supercoiling(seq, dlk).expect("valid sequence");
            println!("{}", serde_json::to_string_pretty(&state).unwrap());
        }
        Some("--catalog") => {
            for c in run_catalog_benchmarks().expect("catalog benchmarks") {
                println!(
                    "[{}] {} | 1D={:.0}% vs 3D={:.1}% (min_step={:.1}%) | MGW {:.2}->{:.2} A | EP {:.1}->{:.1} kT/e",
                    c.id, c.category, c.comparison.sequence_identity * 100.0, c.comparison.shape_similarity * 100.0,
                    c.comparison.min_step_similarity * 100.0, c.mean_mgw_a, c.mean_mgw_b, c.mean_ep_a, c.mean_ep_b
                );
                println!("   Ref: {} | {}", c.reference_source, c.biological_context);
            }
        }
        _ => {
            println!(
                "Usage: cargo run -- [--compare SEQ_A SEQ_B | --topology SEQ DELTA_LK | --catalog]"
            );
        }
    }
}
