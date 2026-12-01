//! Browser (WebAssembly) interface to ska.
//!
//! The handles are [`SkaData`] (`ska map`) and [`AlignData`] (alignment, distances, trees and
//! transmission clustering), with [`extract_alignment_sample`], [`pair_input_files`] and
//! [`ska_cluster::ska_cluster`]. JS names come from Rust item names, not module paths.
//! Modules without browser types are also built for native unit tests.

#[cfg(target_family = "wasm")]
pub mod align_data;
pub(crate) mod alignment_import;
pub(crate) mod alignment_matrix;
pub(crate) mod distance_csv;
pub mod fastx_wasm;
pub(crate) mod input_files;
#[cfg(target_family = "wasm")]
pub(crate) mod logging;
#[cfg(target_family = "wasm")]
pub mod ska_align;
#[cfg(target_family = "wasm")]
pub mod ska_cluster;
#[cfg(target_family = "wasm")]
pub mod ska_data;
#[cfg(target_family = "wasm")]
pub mod ska_map;
pub(crate) mod vcf;

#[cfg(target_family = "wasm")]
pub use align_data::{extract_alignment_sample, AlignData};
#[cfg(target_family = "wasm")]
pub use input_files::pair_input_files;
#[cfg(target_family = "wasm")]
pub use ska_data::{reconstruct_sequence, SkaData};

#[cfg(target_family = "wasm")]
use crate::QualFilter;
#[cfg(target_family = "wasm")]
use wasm_bindgen::prelude::*;

/// Installs `console_error_panic_hook`, so Rust panics show their message in the browser console
/// (<https://github.com/rustwasm/console_error_panic_hook>).
#[cfg(target_family = "wasm")]
#[wasm_bindgen]
pub fn init_panic_hook() {
    console_error_panic_hook::set_once();
}

/// Posts `{alignmentProgress: {runId, stage, sampleIndex, sampleTotal, sampleName}}` to the
/// worker's main thread; absent values are sent as `null`.
#[cfg(target_family = "wasm")]
pub(crate) fn post_alignment_progress(
    run_id: u32,
    stage: &str,
    sample_index: Option<usize>,
    sample_total: Option<usize>,
    sample_name: Option<&str>,
) {
    let progress = js_sys::Object::new();
    let _ = js_sys::Reflect::set(
        &progress,
        &"runId".into(),
        &JsValue::from_f64(run_id as f64),
    );
    let _ = js_sys::Reflect::set(&progress, &"stage".into(), &JsValue::from_str(stage));
    let _ = js_sys::Reflect::set(
        &progress,
        &"sampleIndex".into(),
        &sample_index.map_or(JsValue::NULL, |index| JsValue::from_f64(index as f64)),
    );
    let _ = js_sys::Reflect::set(
        &progress,
        &"sampleTotal".into(),
        &sample_total.map_or(JsValue::NULL, |total| JsValue::from_f64(total as f64)),
    );
    let _ = js_sys::Reflect::set(
        &progress,
        &"sampleName".into(),
        &sample_name.map_or(JsValue::NULL, JsValue::from_str),
    );

    let message = js_sys::Object::new();
    let _ = js_sys::Reflect::set(&message, &"alignmentProgress".into(), &progress);
    post_message(&message.into());
}

/// Maps the JS quality-filter code to a [`QualFilter`]: 0 none, 1 middle base, anything else strict.
#[cfg(target_family = "wasm")]
pub(crate) fn qual_filter_from_code(code: u8) -> QualFilter {
    match code {
        0 => QualFilter::NoFilter,
        1 => QualFilter::Middle,
        _ => QualFilter::Strict,
    }
}

#[cfg(target_family = "wasm")]
#[wasm_bindgen]
extern "C" {
    /// The worker's `postMessage`.
    #[wasm_bindgen(js_name = postMessage)]
    fn post_message(data: &JsValue);
}
