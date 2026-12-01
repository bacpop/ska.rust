//! Browser handle for `ska align` and transmission clustering: split-k-mer samples, or an
//! imported aligned FASTA file, become SNP distances, a neighbour-joining tree, and an alignment.

use petgraph::visit::EdgeRef;
use wasm_bindgen::prelude::*;
use wasm_bindgen_file_reader::WebSysFile;

use super::alignment_import::imported_alignment_distances;
use super::alignment_matrix::{entry_words, pack_entries, strict_triangle_index, MAX_SAMPLES};
use super::distance_csv::distances_csv_gzip;
use super::input_files::{group_input_samples, make_tree_tip_names};
use super::ska_align::SkaAlign;
use super::{init_panic_hook, logging, post_alignment_progress, qual_filter_from_code};
use crate::cluster::{checked_distance_cutoff, cluster_distances_flat};
use crate::ska_dict::SkaDict;
use crate::QualOpts;

/// Alignment state shared with JS: the samples added so far and their pairwise distances.
#[wasm_bindgen]
pub struct AlignData {
    /// Run ID echoed in progress messages, so the page can ignore a cancelled run's.
    run_id: u32,
    /// Split-k-mer length; below 32 uses `alignment64`, otherwise `alignment128`.
    k: usize,
    /// Alignment for k < 32.
    alignment64: Option<SkaAlign<u64>>,
    /// Alignment for 32 ≤ k < 64.
    alignment128: Option<SkaAlign<u128>>,
    /// Sample names, in the order the samples were added.
    file_names: Vec<String>,
    /// Samples planned by `plan_samples`, those already added included.
    sample_total: usize,
}

#[wasm_bindgen]
impl AlignData {
    /// Starts an empty alignment for split k-mers of length `k` (odd, below 64); `run_id` tags
    /// its progress messages.
    pub fn new(k: u32, run_id: u32) -> Self {
        init_panic_hook();
        logging::init();
        let k = k as usize;

        if k < 32 {
            Self {
                run_id,
                k,
                alignment64: Some(SkaAlign::<u64>::new()),
                alignment128: None,
                file_names: Vec::new(),
                sample_total: 0,
            }
        } else if k < 64 {
            Self {
                run_id,
                k,
                alignment64: None,
                alignment128: Some(SkaAlign::<u128>::new()),
                file_names: Vec::new(),
                sample_total: 0,
            }
        } else {
            panic!("k values larger than 64 are not supported.");
        }
    }

    /// Builds clustering-ready alignment data from an aligned FASTA file, plain or gzipped, such
    /// as the `alignment.aln.gz` this handle exports. The file is read in chunks.
    pub fn from_alignment_file(file: web_sys::File) -> Result<AlignData, JsValue> {
        logging::init();
        let (file_names, distances, distances_capped) =
            imported_alignment_distances(WebSysFile::new(file))
                .map_err(|error| JsValue::from_str(&error))?;
        let sample_total = file_names.len();
        let imported_alignment = SkaAlign::<u64>::from_imported_distances(
            file_names.clone(),
            distances,
            distances_capped,
        )
        .map_err(|error| JsValue::from_str(&error))?;

        Ok(Self {
            run_id: 0,
            k: 31,
            alignment64: Some(imported_alignment),
            alignment128: None,
            file_names,
            sample_total,
        })
    }

    /// Plan an initial batch or append, validating before modifying the dataset.
    pub fn plan_samples(
        &mut self,
        input_names: Vec<String>,
        run_id: u32,
    ) -> Result<String, JsValue> {
        post_alignment_progress(run_id, "preparing", None, None, None);
        let frozen = self
            .alignment64
            .as_ref()
            .map(|a| a.is_sealed())
            .or_else(|| self.alignment128.as_ref().map(|a| a.is_sealed()))
            .ok_or_else(|| JsValue::from_str("No extracted alignment dataset is available."))?;
        if frozen {
            return Err(JsValue::from_str("The alignment is closed to new samples."));
        }
        let samples = group_input_samples(&input_names);
        if samples.is_empty() {
            return Err(JsValue::from_str("No supported input samples were found."));
        }
        let total = self
            .file_names
            .len()
            .checked_add(samples.len())
            .filter(|total| *total <= MAX_SAMPLES)
            .ok_or_else(|| {
                JsValue::from_str(&format!(
                    "Sparse alignment supports at most {} samples.",
                    MAX_SAMPLES
                ))
            })?;
        let mut names: std::collections::HashSet<&str> =
            self.file_names.iter().map(String::as_str).collect();
        for sample in &samples {
            if !names.insert(&sample.name) {
                return Err(JsValue::from_str(&format!("Duplicate sample name: {}. Upload each sample only once; paired mates must arrive together.", sample.name)));
            }
        }
        let mut plan = json::JsonValue::new_array();
        for (offset, sample) in samples.iter().enumerate() {
            let mut item = json::JsonValue::new_object();
            item["sampleIndex"] = (self.file_names.len() + offset).into();
            item["name"] = sample.name.clone().into();
            item["firstFileIndex"] = sample.first_index.into();
            item["secondFileIndex"] = sample
                .second_index
                .map_or(json::JsonValue::Null, |index| index.into());
            let _ = plan.push(item);
        }
        if let Some(alignment) = self.alignment64.as_mut() {
            alignment
                .set_expected_samples(total)
                .map_err(|error| JsValue::from_str(&error))?;
        }
        if let Some(alignment) = self.alignment128.as_mut() {
            alignment
                .set_expected_samples(total)
                .map_err(|error| JsValue::from_str(&error))?;
        }
        self.run_id = run_id;
        self.sample_total = total;
        log::info!(
            "Prepared {} additional sample(s); {} samples in total",
            samples.len(),
            total
        );
        Ok(plan.dump())
    }

    /// Adds one sample's compact transferred split-kmer entries in sample order.
    pub fn add_sample_words(
        &mut self,
        sample_index: u32,
        sample_name: String,
        words: Vec<u32>,
    ) -> Result<(), JsValue> {
        let expected_index = self.file_names.len();
        if expected_index >= self.sample_total {
            return Err(JsValue::from_str(
                "The sample is outside the validated batch plan.",
            ));
        }
        if sample_index as usize != expected_index {
            return Err(JsValue::from_str(&format!(
                "Alignment sample order mismatch: received {}, expected {}.",
                sample_index, expected_index
            )));
        }

        let words_per_entry = if self.k < 32 {
            entry_words::<u64>()
        } else {
            entry_words::<u128>()
        };
        if !words.len().is_multiple_of(words_per_entry) {
            return Err(JsValue::from_str(&format!(
                "Packed sample {} has {} words; expected a multiple of {}.",
                sample_name,
                words.len(),
                words_per_entry
            )));
        }

        if words.len() / words_per_entry > u32::MAX as usize {
            return Err(JsValue::from_str(
                "Sample has too many split k-mers for u32 SNP distances.",
            ));
        }

        let progress_index = expected_index + 1;
        let on_stage = |stage: &str| {
            post_alignment_progress(
                self.run_id,
                stage,
                Some(progress_index),
                Some(self.sample_total),
                Some(&sample_name),
            );
        };

        log::info!(
            "Adding sample {} with {} split k-mers",
            sample_name,
            words.len() / words_per_entry
        );
        if self.k < 32 {
            self.alignment64
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No 64-bit alignment is available."))?
                .add_sample_words(&sample_name, words, &on_stage)
                .map_err(|error| JsValue::from_str(&error))?;
        } else {
            self.alignment128
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No 128-bit alignment is available."))?
                .add_sample_words(&sample_name, words, &on_stage)
                .map_err(|error| JsValue::from_str(&error))?;
        }
        self.file_names.push(sample_name);
        Ok(())
    }

    /// Finish this batch and rebuild its tree; alignment export remains lazy.
    pub fn finish_alignment(&mut self) -> Result<String, JsValue> {
        let can_export_alignment = if self.k < 32 {
            self.alignment64
                .as_ref()
                .is_some_and(SkaAlign::can_export_alignment)
        } else {
            self.alignment128
                .as_ref()
                .is_some_and(SkaAlign::can_export_alignment)
        };
        if !can_export_alignment {
            return Err(JsValue::from_str(
                "Batch finalisation requires an alignment built from split k-mers.",
            ));
        }
        if self.file_names.len() != self.sample_total {
            return Err(JsValue::from_str(
                "All planned samples must be aggregated before finalisation.",
            ));
        }
        let on_stage = |stage: &str| {
            post_alignment_progress(self.run_id, stage, None, Some(self.sample_total), None);
        };
        let mut results = self.tree_result(&on_stage)?;
        results["alignmentAvailable"] = (self.file_names.len() >= 3).into();
        post_alignment_progress(
            self.run_id,
            "exporting",
            None,
            Some(self.sample_total),
            None,
        );
        Ok(results.dump())
    }

    /// Build a tree from existing distances, including those of imported alignments.
    pub fn build_tree(&self) -> Result<String, JsValue> {
        self.tree_result(&|_| {}).map(|result| result.dump())
    }

    /// Whether an imported pairwise distance was capped at u32::MAX.
    pub fn distances_capped(&self) -> bool {
        self.alignment64
            .as_ref()
            .is_some_and(SkaAlign::distances_capped)
            || self
                .alignment128
                .as_ref()
                .is_some_and(SkaAlign::distances_capped)
    }

    /// Returns graph JSON for the given SNP threshold.
    ///
    /// Format: `{"nodes":[{"id":"sample","cluster":1},...],
    ///           "links":[{"source":"s1","target":"s2","snp_distance":3},...]}`.
    pub fn get_graph_json(&self, threshold: f64) -> Result<String, JsValue> {
        let cutoff =
            checked_distance_cutoff(threshold).map_err(|error| JsValue::from_str(&error))?;
        let distances = self.flat_distances()?;
        if distances.is_empty() {
            return Ok("{\"nodes\":[],\"links\":[]}".to_string());
        }
        let (cluster_map, graph) = cluster_distances_flat(&self.file_names, distances, cutoff)
            .map_err(|error| JsValue::from_str(&error))?;

        let mut nodes = json::JsonValue::new_array();
        for name in &self.file_names {
            let mut node = json::JsonValue::new_object();
            node["id"] = name.clone().into();
            node["cluster"] = cluster_map[name].into();
            let _ = nodes.push(node);
        }

        let mut links = json::JsonValue::new_array();
        for edge in graph.edge_references() {
            let si = edge.source().index();
            let ti = edge.target().index();
            let (row, column) = if si < ti { (ti, si) } else { (si, ti) };
            let flat_idx = strict_triangle_index(row, column)
                .ok_or_else(|| JsValue::from_str("Invalid strict-triangle distance index."))?;
            let dist = distances[flat_idx];
            let mut link = json::JsonValue::new_object();
            link["source"] = self.file_names[si].clone().into();
            link["target"] = self.file_names[ti].clone().into();
            link["snp_distance"] = dist.into();
            let _ = links.push(link);
        }

        let mut result = json::JsonValue::new_object();
        result["nodes"] = nodes;
        result["links"] = links;
        Ok(result.dump())
    }

    /// Returns pairwise SNP distances as a gzip-compressed square CSV matrix.
    pub fn get_distances_csv_gzip(&self) -> Result<Vec<u8>, JsValue> {
        let distances = self.flat_distances()?;
        distances_csv_gzip(&self.file_names, distances).map_err(|error| {
            JsValue::from_str(&format!("Could not gzip distance CSV output: {error}"))
        })
    }

    /// Start a resumable export, splitting gzip members at the requested sample count.
    pub fn begin_alignment_export(&mut self, samples_per_part: u32) -> Result<(), JsValue> {
        if self.file_names.len() < 3 || self.file_names.len() != self.sample_total {
            return Err(JsValue::from_str(
                "At least three completed samples are required for alignment export.",
            ));
        }
        if samples_per_part == 0 {
            return Err(JsValue::from_str(
                "Alignment export part size must be positive.",
            ));
        }
        log::info!("Obtaining alignment...");
        let result = if self.k < 32 {
            self.alignment64
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No extracted alignment is available."))?
                .begin_alignment_export(samples_per_part as usize)
        } else {
            self.alignment128
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No extracted alignment is available."))?
                .begin_alignment_export(samples_per_part as usize)
        };
        result.map_err(|error| JsValue::from_str(&error))?;
        post_alignment_progress(
            self.run_id,
            "obtaining-alignment",
            Some(0),
            Some(self.sample_total),
            None,
        );
        Ok(())
    }

    /// Return one compressed sample batch. Each returned byte vector is a gzip member.
    pub fn next_alignment_export_chunk(&mut self) -> Result<Vec<u8>, JsValue> {
        let run_id = self.run_id;
        let total = self.sample_total;
        let on_sample = |index| {
            post_alignment_progress(
                run_id,
                "obtaining-alignment",
                Some(index),
                Some(total),
                None,
            )
        };
        let (bytes, complete) = if self.k < 32 {
            let alignment = self
                .alignment64
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No extracted alignment is available."))?;
            let bytes = alignment
                .next_alignment_export_chunk(&on_sample)
                .map_err(|error| JsValue::from_str(&error))?;
            (bytes, alignment.alignment_export_complete())
        } else {
            let alignment = self
                .alignment128
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No extracted alignment is available."))?;
            let bytes = alignment
                .next_alignment_export_chunk(&on_sample)
                .map_err(|error| JsValue::from_str(&error))?;
            (bytes, alignment.alignment_export_complete())
        };
        if complete {
            log::info!("Alignment chunks generated; awaiting output confirmation");
        }
        Ok(bytes)
    }

    /// Samples written so far by the current or last export.
    pub fn alignment_export_samples_processed(&self) -> usize {
        if self.k < 32 {
            self.alignment64
                .as_ref()
                .map_or(0, SkaAlign::alignment_export_samples_processed)
        } else {
            self.alignment128
                .as_ref()
                .map_or(0, SkaAlign::alignment_export_samples_processed)
        }
    }

    /// Whether the last chunk ended an output part.
    pub fn alignment_export_part_complete(&self) -> bool {
        if self.k < 32 {
            self.alignment64
                .as_ref()
                .is_some_and(SkaAlign::alignment_export_part_complete)
        } else {
            self.alignment128
                .as_ref()
                .is_some_and(SkaAlign::alignment_export_part_complete)
        }
    }

    /// Whether the last chunk ended the export.
    pub fn alignment_export_complete(&self) -> bool {
        if self.k < 32 {
            self.alignment64
                .as_ref()
                .is_some_and(SkaAlign::alignment_export_complete)
        } else {
            self.alignment128
                .as_ref()
                .is_some_and(SkaAlign::alignment_export_complete)
        }
    }

    /// Release the sparse sites only after the final output was accepted by the caller.
    pub fn finish_alignment_export(&mut self) -> Result<(), JsValue> {
        let result = if self.k < 32 {
            self.alignment64
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No extracted alignment is available."))?
                .finish_alignment_export()
        } else {
            self.alignment128
                .as_mut()
                .ok_or_else(|| JsValue::from_str("No extracted alignment is available."))?
                .finish_alignment_export()
        };
        result.map_err(|error| JsValue::from_str(&error))?;
        log::info!("Alignment export accepted; sparse sites released");
        Ok(())
    }

    /// Cancel the current output and reset the sparse cursors for a fresh export.
    pub fn cancel_alignment_export(&mut self) {
        if self.k < 32 {
            if let Some(alignment) = self.alignment64.as_mut() {
                alignment.cancel_alignment_export();
            }
        } else if let Some(alignment) = self.alignment128.as_mut() {
            alignment.cancel_alignment_export();
        }
    }
}

impl AlignData {
    /// Builds `{newick, names, treeTipNames}`, with an empty Newick string for fewer than three
    /// samples.
    fn tree_result(&self, on_stage: &dyn Fn(&str)) -> Result<json::JsonValue, JsValue> {
        if self.file_names.len() != self.sample_total {
            return Err(JsValue::from_str(
                "Not all planned samples have been added.",
            ));
        }
        let size = if self.k < 32 {
            self.alignment64
                .as_ref()
                .ok_or_else(|| JsValue::from_str("No 64-bit alignment is available."))?
                .get_size()
        } else {
            self.alignment128
                .as_ref()
                .ok_or_else(|| JsValue::from_str("No 128-bit alignment is available."))?
                .get_size()
        };
        if size != self.file_names.len() {
            return Err(JsValue::from_str(
                "Distance sample count does not match the sample names.",
            ));
        }
        let tree_tip_names = if size >= 3 {
            make_tree_tip_names(&self.file_names)
        } else {
            Vec::new()
        };
        let newick = if size < 3 {
            String::new()
        } else {
            let result = if self.k < 32 {
                self.alignment64
                    .as_ref()
                    .ok_or_else(|| JsValue::from_str("No 64-bit alignment is available."))?
                    .build_tree(&tree_tip_names, on_stage)
            } else {
                self.alignment128
                    .as_ref()
                    .ok_or_else(|| JsValue::from_str("No 128-bit alignment is available."))?
                    .build_tree(&tree_tip_names, on_stage)
            };
            result.map_err(|error| JsValue::from_str(&error))?
        };
        let mut results = json::JsonValue::new_object();
        results["newick"] = newick.into();
        results["names"] = json::JsonValue::new_array();
        results["treeTipNames"] = json::JsonValue::new_array();
        for name in &self.file_names {
            results["names"]
                .push(name.clone())
                .map_err(|error| JsValue::from_str(&error.to_string()))?;
        }
        for name in tree_tip_names {
            results["treeTipNames"]
                .push(name)
                .map_err(|error| JsValue::from_str(&error.to_string()))?;
        }
        Ok(results)
    }

    /// Returns sample names (crate-internal, not exposed to JS).
    pub(crate) fn names(&self) -> &[String] {
        &self.file_names
    }

    /// Returns strict lower-triangle distances (crate-internal, not exposed to JS).
    pub(crate) fn flat_distances(&self) -> Result<&[u32], JsValue> {
        if let Some(alignment) = &self.alignment64 {
            Ok(alignment.get_flat_distances())
        } else if let Some(alignment) = &self.alignment128 {
            Ok(alignment.get_flat_distances())
        } else {
            Err(JsValue::from_str("No alignment distances are available."))
        }
    }
}

/// Extracts one sample's split-kmer dictionary into compact, transferable words.
#[wasm_bindgen]
#[allow(clippy::too_many_arguments)] // positional arguments of the JS API
pub fn extract_alignment_sample(
    file1: web_sys::File,
    file2: Option<web_sys::File>,
    k: u32,
    sample_index: u32,
    sample_name: String,
    rc: bool,
    proportion_reads: Option<f64>,
    min_count: u16,
    min_qual: u8,
    qual_filter: u8,
) -> Result<js_sys::Uint32Array, JsValue> {
    init_panic_hook();
    logging::init();
    let qual = QualOpts {
        min_count,
        min_qual,
        qual_filter: qual_filter_from_code(qual_filter),
    };

    log::info!("Extracting split k-mers for sample {}", sample_name);
    let words = if k < 32 {
        let dictionary = SkaDict::<u64>::new(
            k as usize,
            sample_index as usize,
            (&file1, file2.as_ref()),
            &sample_name,
            rc,
            &qual,
            proportion_reads,
        );
        pack_entries(dictionary.into_kmers().into_iter())
    } else {
        let dictionary = SkaDict::<u128>::new(
            k as usize,
            sample_index as usize,
            (&file1, file2.as_ref()),
            &sample_name,
            rc,
            &qual,
            proportion_reads,
        );
        pack_entries(dictionary.into_kmers().into_iter())
    }
    .map_err(|error| JsValue::from_str(&error))?;

    let words_per_entry = if k < 32 {
        entry_words::<u64>()
    } else {
        entry_words::<u128>()
    };
    log::info!(
        "Extracted {} split k-mers for sample {}",
        words.len() / words_per_entry,
        sample_name
    );
    Ok(js_sys::Uint32Array::from(words.as_slice()))
}
