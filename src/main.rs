use dna_shape_space::{
    catalog::run_catalog_benchmarks,
    compute_shape_tensor, diagnose_letter_fallacy,
    geometry3d::export_pdb_backbone,
    grammar_correlator::{correlate_2mer_vs_5mer, scan_grammar_hotspots},
    math_model::analyze_circuit_math,
    opcodes::decode_control_tape,
    provenance::{attest_shape_tensor_es256, verify_shape_manifest, ShapeProvenanceManifest},
    scanner::scan_genomic_windows,
    topology::analyze_sequence_supercoiling,
};

fn read_fasta_seq(path: &str) -> String {
    std::fs::read_to_string(path)
        .expect("FASTA file")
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
            let cmp = diagnose_letter_fallacy(a, b).unwrap();
            println!("1D={:.1}% | 3D={:.1}% | MinStep={:.1}% | {}", cmp.sequence_identity * 100.0, cmp.shape_similarity * 100.0, cmp.min_step_similarity * 100.0, cmp.failure_mode);
        }
        Some("--compare-fasta") => {
            let (fa, fb) = (read_fasta_seq(args.get(2).expect("FASTA A")), read_fasta_seq(args.get(3).expect("FASTA B")));
            let cmp = diagnose_letter_fallacy(&fa, &fb).unwrap();
            println!("Aligned FASTA Comparison ({} bp): 1D={:.2}% | Mean3D={:.2}% | MinStep3D={:.2}% | {}", cmp.length_bp, cmp.sequence_identity * 100.0, cmp.shape_similarity * 100.0, cmp.min_step_similarity * 100.0, cmp.failure_mode);
        }
        Some("--topology") => {
            let seq = args.get(2).map(String::as_str).unwrap_or("ATATATATATATATATATATATATATATAT");
            let dlk = args.get(3).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.22);
            println!("{}", serde_json::to_string_pretty(&analyze_sequence_supercoiling(seq, dlk).unwrap()).unwrap());
        }
        Some("--batch-scan") => {
            let seq = read_fasta_seq(args.get(2).expect("FASTA path"));
            let win = args.get(3).and_then(|v| v.parse::<usize>().ok()).unwrap_or(30);
            let step = args.get(4).and_then(|v| v.parse::<usize>().ok()).unwrap_or(15);
            let dlk = args.get(5).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.22);
            for w in scan_genomic_windows(&seq, win, step, dlk).unwrap() {
                println!("[{:>4}..{:>4}] MGW={:.2}A EP={:.1}kT/e Stiff={:.2} Torque={:.1}pN*nm | {}", w.start_bp, w.end_bp, w.mean_mgw_angstrom, w.mean_ep_kte, w.mean_stiffness, w.torsional_stress_pn_nm, w.hotspot_flag);
            }
        }
        Some("--export-pdb") => {
            let seq = read_fasta_seq(args.get(2).expect("FASTA path"));
            let out = args.get(3).expect("PDB path");
            let dlk = args.get(4).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.85);
            std::fs::write(out, export_pdb_backbone(&seq, dlk).unwrap()).unwrap();
            println!("Exported 3D Angstrom DNA centerline PDB to {}", out);
        }
        Some("--export-attestation") => {
            let seq = read_fasta_seq(args.get(2).expect("FASTA path"));
            let out = args.get(3).expect("JSON path");
            let tensor = compute_shape_tensor(&seq).unwrap();
            let sk = "0102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f20";
            let (manifest, pk) = attest_shape_tensor_es256(&tensor, "did:web:dna-shape-space.org:research", "grch38-promoter", sk).unwrap();
            let bundle = serde_json::json!({"shape_fingerprint": tensor.shape_fingerprint, "length_bp": tensor.length_bp, "public_key_sec1_hex": hex::encode(pk), "provenance_manifest": manifest, "steps": tensor.steps});
            std::fs::write(out, serde_json::to_string_pretty(&bundle).unwrap()).unwrap();
            println!("Exported verified ES256 shape-space bundle to {}", out);
        }
        Some("--verify-attestation") => {
            let path = args.get(2).expect("bundle path");
            let val: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
            let pk = hex::decode(val["public_key_sec1_hex"].as_str().unwrap()).unwrap();
            let m: ShapeProvenanceManifest = serde_json::from_value(val["provenance_manifest"].clone()).unwrap();
            assert!(verify_shape_manifest(&m, &pk));
            println!("VERIFIED Provenance Bundle: {} | Fingerprint: {} | ES256: VALID", path, m.assertion.shape_fingerprint);
        }
Some("--correlate-models") => {
            let arg = args.get(2).expect("FASTA path or DNA sequence");
            let seq = if std::path::Path::new(arg).exists() { read_fasta_seq(arg) } else { arg.clone() };
            let corr = correlate_2mer_vs_5mer(&seq).expect("valid sequence");
            println!("{}", serde_json::to_string_pretty(&corr).unwrap());
        }
Some("--grammar-scan") => {
            let arg = args.get(2).expect("FASTA path or DNA sequence");
            let thresh = args.get(3).and_then(|v| v.parse::<f64>().ok()).unwrap_or(0.35);
            let seq = if std::path::Path::new(arg).exists() { read_fasta_seq(arg) } else { arg.clone() };
            for g in scan_grammar_hotspots(&seq, thresh).expect("valid sequence") {
                println!(
                    "Step {:>3} [{}] | 2-mer MGW={:.2}A -> 5-mer MGW={:.2}A (|dMGW|={:.2}A, |dEP|={:.2}kT/e) | {}",
                    g.step_index, g.pentamer_window, g.mgw_2mer_angstrom, g.mgw_5mer_angstrom, g.delta_mgw_angstrom, g.delta_ep_kte, g.classification
                );
            }
        }
Some("--analyze-circuit") => {
            let arg = args.get(2).expect("FASTA path or DNA sequence");
            let dlk = args.get(3).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.85);
            let seq = if std::path::Path::new(arg).exists() { read_fasta_seq(arg) } else { arg.clone() };
            println!("{}", serde_json::to_string_pretty(&analyze_circuit_math(&seq, dlk).expect("valid sequence")).unwrap());
        }
        Some("--opcodes") => {
            let arg = args.get(2).expect("FASTA path or DNA sequence");
            let dlk = args.get(3).and_then(|v| v.parse::<f64>().ok()).unwrap_or(-0.85);
            let seq = if std::path::Path::new(arg).exists() { read_fasta_seq(arg) } else { arg.clone() };
            let prog = decode_control_tape(&seq, dlk).expect("valid sequence");
            println!("{}", serde_json::to_string_pretty(&prog).unwrap());
        }
        Some("--catalog") => {
            for c in run_catalog_benchmarks().unwrap() {
                println!("[{}] {} | 1D={:.0}% vs 3D={:.1}% (min_step={:.1}%) | MGW {:.2}->{:.2} A | EP {:.1}->{:.1} kT/e", c.id, c.category, c.comparison.sequence_identity * 100.0, c.comparison.shape_similarity * 100.0, c.comparison.min_step_similarity * 100.0, c.mean_mgw_a, c.mean_mgw_b, c.mean_ep_a, c.mean_ep_b);
            }
        }
        _ => println!("Usage: cargo run -- [--compare A B | --compare-fasta FA FB | --topology SEQ DLK | --batch-scan FA W S DLK | --export-pdb FA PDB DLK | --export-attestation FA JSON | --verify-attestation JSON | --catalog]"),
    }
}
