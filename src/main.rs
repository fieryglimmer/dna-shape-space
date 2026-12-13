use dna_shape_space::{
    attest_shape_tensor_c2pa, catalog::run_catalog_benchmarks, compute_shape_tensor,
    diagnose_letter_fallacy, geometry3d::export_pdb_backbone, scanner::scan_genomic_windows,
    topology::analyze_sequence_supercoiling,
};

fn read_fasta_seq(path: &str) -> String {
    std::fs::read_to_string(path)
        .expect("failed to read FASTA file")
        .lines()
        .filter(|l| !l.trim_start().starts_with('>'))
        .collect::<Vec<_>>()
        .join("")
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("--compare") => {
            let (a, b) = (args.get(2).map(String::as_str).unwrap_or("AAAAAAAA"), args.get(3).map(String::as_str).unwrap_or("AAACGAAA"));
            let cmp = diagnose_letter_fallacy(a, b).expect("valid sequences");
            println!("1D={:.1}% | 3D={:.1}% | MinStep={:.1}% | {}", cmp.sequence_identity * 100.0, cmp.shape_similarity * 100.0, cmp.min_step_similarity * 100.0, cmp.failure_mode);
        }
        Some("--topology") => {
            let seq = args.get(2).map(String::as_str).unwrap_or("ATATATATATATATATATATATATATATAT");
            let dlk = args.get(3).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.22);
            println!("{}", serde_json::to_string_pretty(&analyze_sequence_supercoiling(seq, dlk).unwrap()).unwrap());
        }
Some("--export-pdb") => {
            let seq = read_fasta_seq(args.get(2).expect("FASTA path"));
            let out = args.get(3).expect("PDB path");
            let dlk = args.get(4).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.85);
            std::fs::write(out, export_pdb_backbone(&seq, dlk).unwrap()).unwrap();
            println!("Exported 3D Angstrom DNA centerline PDB to {}", out);
        }
        Some("--export-c2pa") => {
            let seq = read_fasta_seq(args.get(2).expect("FASTA path"));
            let out = args.get(3).expect("JSON path");
            let tensor = compute_shape_tensor(&seq).unwrap();
            let sk = "0102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f20";
            let (manifest, pk) = attest_shape_tensor_c2pa(&tensor, "did:web:suitemark.org:research", "grch38-promoter", sk).unwrap();
            let bundle = serde_json::json!({"shape_fingerprint": tensor.shape_fingerprint, "length_bp": tensor.length_bp, "public_key_sec1_hex": hex::encode(pk), "c2pa_manifest": manifest, "steps": tensor.steps});
            std::fs::write(out, serde_json::to_string_pretty(&bundle).unwrap()).unwrap();
            println!("Exported verified C2PA dataset to {}", out);
        }
        Some("--verify-c2pa") => {
            let path = args.get(2).expect("bundle path");
            let val: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
            let pk = hex::decode(val["public_key_sec1_hex"].as_str().unwrap()).unwrap();
            let m: c2pa_project_core::c2pa::C2paManifest = serde_json::from_value(val["c2pa_manifest"].clone()).unwrap();
            assert!(c2pa_project_core::c2pa::verify_signature(&m, &pk));
            println!("VERIFIED C2PA Bundle: {} | Fingerprint: {} | ES256: VALID", path, m.assertion.commit_sha);
        }
Some("--batch-scan") => {
            let seq = read_fasta_seq(args.get(2).expect("FASTA path"));
            let win = args.get(3).and_then(|v| v.parse::<usize>().ok()).unwrap_or(30);
            let step = args.get(4).and_then(|v| v.parse::<usize>().ok()).unwrap_or(15);
            let dlk = args.get(5).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.22);
            for w in scan_genomic_windows(&seq, win, step, dlk).unwrap() {
                println!(
                    "[{:>4}..{:>4}] MGW={:.2}A EP={:.1}kT/e Stiff={:.2} Torque={:.1}pN*nm | {}",
                    w.start_bp, w.end_bp, w.mean_mgw_angstrom, w.mean_ep_kte, w.mean_stiffness, w.torsional_stress_pn_nm, w.hotspot_flag
                );
            }
        }
        Some("--catalog") => {
            for c in run_catalog_benchmarks().unwrap() {
                println!("[{}] {} | 1D={:.0}% vs 3D={:.1}% (min_step={:.1}%) | MGW {:.2}->{:.2} A | EP {:.1}->{:.1} kT/e", c.id, c.category, c.comparison.sequence_identity * 100.0, c.comparison.shape_similarity * 100.0, c.comparison.min_step_similarity * 100.0, c.mean_mgw_a, c.mean_mgw_b, c.mean_ep_a, c.mean_ep_b);
            }
        }
        _ => println!("Usage: cargo run -- [--compare A B | --topology SEQ DLK | --export-pdb FASTA PDB DLK | --export-c2pa FASTA JSON | --verify-c2pa JSON | --catalog]"),
    }
}
