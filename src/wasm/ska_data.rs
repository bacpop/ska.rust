//! Browser handle for `ska map`: index a reference once, then map samples to it one at a time.

use wasm_bindgen::prelude::*;
use wasm_bindgen_file_reader::WebSysFile;

use super::ska_map::SkaMap;
use super::vcf::write_vcf_text;
use super::{init_panic_hook, logging, qual_filter_from_code};
use crate::ska_dict::bit_encoding::UInt;
use crate::ska_ref::RefSka;
use crate::QualOpts;

/// Mapping state shared with JS: the indexed reference and every sample mapped to it so far.
#[wasm_bindgen]
pub struct SkaData {
    /// Split-k-mer length; below 32 uses the 64-bit reference.
    k: usize,
    /// Whether reverse complements are matched.
    rc: bool,
    /// Indexed reference for k < 32.
    reference64: Option<RefSka<u64>>,
    /// Indexed reference for 32 ≤ k < 64.
    reference128: Option<RefSka<u128>>,
    /// Reference sequence, one string per chromosome.
    reference_string: Vec<String>,
    /// Pseudoalignment of each mapped sample, all chromosomes concatenated.
    aligned_rows: Vec<Vec<u8>>,
    /// Names of the mapped samples, in mapping order.
    sample_names: Vec<String>,
}

#[wasm_bindgen]
impl SkaData {
    /// Indexes the reference for split k-mers of length `k` (odd, below 64); `ambig_mask` and
    /// `repeat_mask` mask ambiguous and repeated bases with N.
    pub fn new(
        ref_file: web_sys::File,
        k: u32,
        rc: bool,
        ambig_mask: bool,
        repeat_mask: bool,
    ) -> Self {
        let k = k as usize;

        if cfg!(debug_assertions) {
            init_panic_hook();
        }
        logging::init();

        let mut wf = WebSysFile::new(ref_file);
        if k < 32 {
            let reference = RefSka::<u64>::new(k, &mut wf, rc, ambig_mask, repeat_mask);
            log::info!("Indexed reference: {} split k-mers", reference.ksize());
            let reference_string = reconstruct_sequence(&reference);

            Self {
                k,
                rc,
                reference64: Some(reference),
                reference128: None,
                reference_string,
                aligned_rows: Vec::new(),
                sample_names: Vec::new(),
            }
        } else if k < 64 {
            let reference = RefSka::<u128>::new(k, &mut wf, rc, ambig_mask, repeat_mask);
            log::info!("Indexed reference: {} split k-mers", reference.ksize());
            let reference_string = reconstruct_sequence(&reference);

            Self {
                k,
                rc,
                reference64: None,
                reference128: Some(reference),
                reference_string,
                aligned_rows: Vec::new(),
                sample_names: Vec::new(),
            }
        } else {
            panic!("k values larger than 64 not supported");
        }
    }

    /// Maps one sample (FASTA, or FASTQ with an optional mate file) to the reference. Returns JSON
    /// `{"Mapped sequences": one string per chromosome, "Number of variants": mapped split k-mers,
    /// "Coverage": fraction of positions with a call, "VCF": every sample mapped so far}`.
    /// `qual_filter` is 0 (none), 1 (middle base) or 2 (whole k-mer).
    #[allow(clippy::too_many_arguments)] // positional arguments of the JS API
    pub fn map(
        &mut self,
        input_file: web_sys::File,
        rev_reads: Option<web_sys::File>,
        proportion_reads: Option<f64>,
        min_count: u16,
        min_qual: u8,
        qual_filter: u8,
        sample_name: String,
    ) -> Result<String, JsValue> {
        if rev_reads.is_some() {
            log::info!("Detected paired fastq input files");
        }
        log::info!("Mapping reads to reference");
        let qual = QualOpts {
            min_count,
            min_qual,
            qual_filter: qual_filter_from_code(qual_filter),
        };
        let files = (&input_file, rev_reads.as_ref());
        let (whole_mapping, mapped_count) = if self.k < 32 {
            map_sample(
                self.reference64.as_ref().unwrap(),
                files,
                proportion_reads,
                self.rc,
                &qual,
            )
        } else {
            map_sample(
                self.reference128.as_ref().unwrap(),
                files,
                proportion_reads,
                self.rc,
                &qual,
            )
        };
        log::info!("Reads mapped successfully!");

        let to_js = |error: json::Error| JsValue::from_str(&error.to_string());
        let mut results = json::JsonValue::new_object();
        results["Mapped sequences"] = json::JsonValue::new_array();
        let mut start = 0;
        for chromosome in &self.reference_string {
            let end = start + chromosome.len();
            results["Mapped sequences"]
                .push(&whole_mapping[start..end])
                .map_err(to_js)?;
            start = end;
        }
        results["Number of variants"] = mapped_count.into();
        let called = whole_mapping.bytes().filter(|&base| base != b'-').count();
        results["Coverage"] = (called as f64 / whole_mapping.len() as f64).into();

        self.aligned_rows.push(whole_mapping.into_bytes());
        self.sample_names.push(sample_name);
        results["VCF"] = self
            .current_vcf_text()
            .map_err(|error| JsValue::from_str(&error))?
            .into();
        log::info!("Results computed successfully!");
        Ok(results.dump())
    }

    /// Retrieves the reference sequence, one chromosome per line.
    pub fn get_reference(&self) -> String {
        self.reference_string.join("\n")
    }
}

impl SkaData {
    /// VCF text for every sample mapped so far, from their pseudoalignment rows.
    fn current_vcf_text(&self) -> Result<String, String> {
        let (chrom_names, sequence) = if self.k < 32 {
            let reference = self.reference64.as_ref().unwrap();
            (reference.get_chrom_names(), reference.get_seq())
        } else {
            let reference = self.reference128.as_ref().unwrap();
            (reference.get_chrom_names(), reference.get_seq())
        };
        write_vcf_text(
            chrom_names,
            sequence,
            &self.sample_names,
            &self.aligned_rows,
        )
    }
}

/// Maps one sample to `reference` and returns its pseudoalignment (chromosomes concatenated)
/// and its number of mapped split k-mers.
fn map_sample<IntT: for<'a> UInt<'a>>(
    reference: &RefSka<IntT>,
    files: (&web_sys::File, Option<&web_sys::File>),
    proportion_reads: Option<f64>,
    rc: bool,
    qual: &QualOpts,
) -> (String, usize) {
    let sample = SkaMap::<IntT>::new(reference, files.0, files.1, proportion_reads, rc, qual);
    let mapped = sample.get_mapped_bases();
    (
        reference.pseudoalignment(mapped).swap_remove(0),
        mapped.len(),
    )
}

/// Returns the reference sequence as one string per chromosome.
pub fn reconstruct_sequence<IntT: for<'a> UInt<'a>>(reference: &RefSka<IntT>) -> Vec<String> {
    let sequence_u8 = reference.get_seq();
    let mut sequence_string = Vec::new();

    for sequence in sequence_u8 {
        let mut current_seq = "".to_string();
        for base in sequence {
            if *base != 10 {
                current_seq.push(*base as char);
            }
        }
        sequence_string.push(current_seq);
    }

    sequence_string
}
