use dna_shape_space::{
    attest_shape_tensor_c2pa, catalog::run_catalog_benchmarks, compute_shape_tensor,
    diagnose_letter_fallacy, geometry3d::export_pdb_backbone,
    topology::analyze_sequence_supercoiling,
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
        Some("--export-pdb") => {
            let fasta_path = args.get(2).expect("missing FASTA path");
            let out_pdb = args.get(3).expect("missing output .pdb path");
            let dlk = args
                .get(4)
                .and_then(|v| v.parse::<f64>().ok())
                .unwrap_or(-0.85);
            let seq = read_fasta_seq(fasta_path);
            let pdb = export_pdb_backbone(&seq, dlk).expect("valid FASTA sequence");
            std::fs::write(out_pdb, pdb).expect("write PDB");
            println!("Exported 3D Angstrom DNA centerline PDB to {}", out_pdb);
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
        Some("--verify-c2pa") => {
            let bundle_path = args.get(2).expect("missing bundle JSON path");
            let raw = std::fs::read_to_string(bundle_path).expect("read bundle JSON");
            let val: serde_json::Value = serde_json::from_str(&raw).expect("parse bundle JSON");
            let pk_hex = val["public_key_sec1_hex"]
                .as_str()
                .expect("missing public_key_sec1_hex");
            let pk_sec1 = hex::decode(pk_hex).expect("valid hex public key");
            let manifest: c2pa_project_core::c2pa::C2paManifest =
                serde_json::from_value(val["c2pa_manifest"].clone()).expect("valid C2paManifest");
            let sig_ok = c2pa_project_core::c2pa::verify_signature(&manifest, &pk_sec1);
            let fp_match =
                val["shape_fingerprint"].as_str() == Some(manifest.assertion.commit_sha.as_str());
            assert!(sig_ok && fp_match, "C2PA verification failed!");
            println!(
                "VERIFIED C2PA Bundle: {} | Fingerprint: {} | ES256 Signature: VALID",
                bundle_path, manifest.assertion.commit_sha
            );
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
            println!("Usage: cargo run -- [--compare A B | --topology SEQ DLK | --export-pdb FASTA OUT_PDB DLK | --export-c2pa FASTA OUT_JSON | --verify-c2pa BUNDLE_JSON | --catalog]");
        }
    }
}
