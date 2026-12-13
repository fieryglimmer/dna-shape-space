#[cfg(feature = "wasm")]
use wasm_bindgen::prelude::*;

#[cfg(feature = "wasm")]
#[wasm_bindgen]
pub fn wasm_compute_shape_tensor(raw_seq: &str) -> Result<String, JsValue> {
    let tensor = crate::compute_shape_tensor(raw_seq).map_err(|e| JsValue::from_str(&e))?;
    serde_json::to_string(&tensor).map_err(|e| JsValue::from_str(&e.to_string()))
}

#[cfg(feature = "wasm")]
#[wasm_bindgen]
pub fn wasm_diagnose_letter_fallacy(seq_a: &str, seq_b: &str) -> Result<String, JsValue> {
    let cmp = crate::diagnose_letter_fallacy(seq_a, seq_b).map_err(|e| JsValue::from_str(&e))?;
    serde_json::to_string(&cmp).map_err(|e| JsValue::from_str(&e.to_string()))
}

#[cfg(feature = "wasm")]
#[wasm_bindgen]
pub fn wasm_analyze_supercoiling(raw_seq: &str, delta_lk: f64) -> Result<String, JsValue> {
    let topo = crate::topology::analyze_sequence_supercoiling(raw_seq, delta_lk)
        .map_err(|e| JsValue::from_str(&e))?;
    serde_json::to_string(&topo).map_err(|e| JsValue::from_str(&e.to_string()))
}
