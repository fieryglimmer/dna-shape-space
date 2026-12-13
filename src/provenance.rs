use crate::DnaShapeTensor;
use base64::{engine::general_purpose::STANDARD as B64, Engine};
use p256::ecdsa::{
    signature::{Signer, Verifier},
    Signature, SigningKey, VerifyingKey,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShapeProvenanceAssertion {
    pub study_id: String,
    pub shape_fingerprint: String,
    pub researcher_did: String,
    pub generator: String,
    pub timestamp_utc: String,
    pub length_bp: u32,
    pub training_mining_policy: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShapeSignatureBlock {
    pub alg: String,
    pub key_id: String,
    pub value: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShapeProvenanceManifest {
    pub standard: String,
    pub assertion: ShapeProvenanceAssertion,
    pub signature: ShapeSignatureBlock,
}

impl ShapeProvenanceManifest {
    pub fn claim_bytes(&self) -> Vec<u8> {
        serde_json::to_vec(&self.assertion).expect("canonical JSON serialization")
    }

    pub fn claim_sha256_hex(&self) -> String {
        hex::encode(Sha256::digest(self.claim_bytes()))
    }
}

pub fn attest_shape_tensor_es256(
    tensor: &DnaShapeTensor,
    researcher_did: &str,
    study_id: &str,
    secret_key_hex: &str,
) -> Result<(ShapeProvenanceManifest, Vec<u8>), String> {
    let sk_bytes =
        hex::decode(secret_key_hex.trim()).map_err(|e| format!("Invalid hex key: {e}"))?;
    let signing_key =
        SigningKey::from_slice(&sk_bytes).map_err(|e| format!("Invalid P-256 key: {e}"))?;
    let public_key_sec1 = signing_key
        .verifying_key()
        .to_encoded_point(false)
        .as_bytes()
        .to_vec();

    let assertion = ShapeProvenanceAssertion {
        study_id: study_id.to_string(),
        shape_fingerprint: tensor.shape_fingerprint.clone(),
        researcher_did: researcher_did.to_string(),
        generator: "dna-shape-space/0.1.0".to_string(),
        timestamp_utc: "2026-12-12T00:00:00Z".to_string(),
        length_bp: tensor.length_bp as u32,
        training_mining_policy: "notAllowed".to_string(),
    };

    let claim_bytes = serde_json::to_vec(&assertion).map_err(|e| e.to_string())?;
    let sig: Signature = signing_key.sign(&claim_bytes);

    Ok((
        ShapeProvenanceManifest {
            standard: "org.dna-shape-space.provenance/v1.0".to_string(),
            assertion,
            signature: ShapeSignatureBlock {
                alg: "ES256".to_string(),
                key_id: "dna-shape-key-1".to_string(),
                value: B64.encode(sig.to_bytes()),
            },
        },
        public_key_sec1,
    ))
}

pub fn verify_shape_manifest(manifest: &ShapeProvenanceManifest, public_key_sec1: &[u8]) -> bool {
    if manifest.signature.alg != "ES256" {
        return false;
    }
    let Ok(vk) = VerifyingKey::from_sec1_bytes(public_key_sec1) else {
        return false;
    };
    let Ok(sig_bytes) = B64.decode(manifest.signature.value.trim()) else {
        return false;
    };
    let Ok(sig) = Signature::from_slice(&sig_bytes) else {
        return false;
    };
    vk.verify(&manifest.claim_bytes(), &sig).is_ok()
}
