use dna_shape_space::{
    attest_shape_tensor_c2pa, catalog::run_catalog_benchmarks, compute_shape_tensor,
    diagnose_letter_fallacy, topology::analyze_sequence_supercoiling,
};

fn read_fasta_seq(path: &str) -> String {
    let raw = std::fs::read_to_string(path).expect("failed to read FASTA file");
    raw.lines()
        .filter(|l| !l.trim_start().starts_with('>'))
        .collect::<Vec<_>>()
        .join("")
}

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
        Some("--fasta") => {
            let path = args.get(2).expect("missing FASTA path");
            let dlk = args
                .get(3)
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(-0.85);
            let seq = read_fasta_seq(path);
            let tensor = compute_shape_tensor(&seq).expect("valid FASTA sequence");
            let topo = analyze_sequence_supercoiling(&seq, dlk).expect("valid sequence");
            println!(
                "FASTA: {} | Length: {} bp | Fingerprint: {}",
                path, tensor.length_bp, tensor.shape_fingerprint
            );
            println!("{}", serde_json::to_string_pretty(&topo).unwrap());
        }
        Some("--export-c2pa") => {
            let fasta_path = args.get(2).expect("missing FASTA path");
            let out_path = args.get(3).expect("missing output JSON path");
            let seq = read_fasta_seq(fasta_path);
            let tensor = compute_shape_tensor(&seq).expect("valid FASTA sequence");
            let sk_hex = "0102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f20";
            let (manifest, pk_sec1) = attest_shape_tensor_c2pa(
                &tensor,
                "did:web:suitemark.org:research",
                "grch38-promoter-shape-space",
                sk_hex,
            )
            .expect("signing succeeded");
            assert!(c2pa_project_core::c2pa::verify_signature(
                &manifest, &pk_sec1
            ));
            let bundle = serde_json::json!({
                "shape_fingerprint": tensor.shape_fingerprint,
                "length_bp": tensor.length_bp,
                "public_key_sec1_hex": hex::encode(pk_sec1),
                "c2pa_manifest": manifest,
                "steps": tensor.steps,
            });
            std::fs::write(out_path, serde_json::to_string_pretty(&bundle).unwrap())
                .expect("write JSON");
            println!("Exported verified C2PA shape-space dataset to {}", out_path);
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
            println!("Usage: cargo run -- [--compare A B | --topology SEQ DLK | --fasta PATH DLK | --export-c2pa FASTA OUT_JSON | --catalog]");
        }
    }
}
