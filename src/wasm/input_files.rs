//! Sequence-file names: FASTA/FASTQ recognition, FASTQ mate pairing, sample labels, and
//! Newick-safe tree tip names.

#[cfg(target_family = "wasm")]
use wasm_bindgen::prelude::*;

/// FASTA extensions accepted before an optional `.gz`, compared ignoring case.
const FASTA_EXTENSIONS: [&str; 4] = ["fa", "fna", "fasta", "fas"];
/// FASTQ extensions accepted before an optional `.gz`, compared ignoring case.
const FASTQ_EXTENSIONS: [&str; 3] = ["fq", "fnq", "fastq"];

/// Kind of sequence file, from its extension.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FastxKind {
    /// Assembled or reference sequences.
    Fasta,
    /// Reads with qualities.
    Fastq,
}

/// One sample: its name and the indices of its file and optional mate file (mate 1 first).
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct InputSample {
    /// Sample name, derived from its file name(s).
    pub(crate) name: String,
    /// Index of the sample's file, or of mate 1, in the input list.
    pub(crate) first_index: usize,
    /// Index of mate 2, for paired FASTQ.
    pub(crate) second_index: Option<usize>,
}

impl InputSample {
    /// A sample made of the single file `names[index]`, named after it.
    fn single(names: &[String], index: usize) -> Self {
        Self {
            name: names[index].clone(),
            first_index: index,
            second_index: None,
        }
    }
}

/// Mapping's sample plan as JSON: `[{label, firstFileIndex, secondFileIndex}]`.
#[cfg(target_family = "wasm")]
#[wasm_bindgen]
pub fn pair_input_files(input_names: Vec<String>) -> String {
    super::logging::init();
    let mut plan = json::JsonValue::new_array();
    for sample in mapping_samples(&input_names) {
        let mut item = json::JsonValue::new_object();
        item["label"] = sample.name.into();
        item["firstFileIndex"] = sample.first_index.into();
        item["secondFileIndex"] = sample
            .second_index
            .map_or(json::JsonValue::Null, |index| index.into());
        let _ = plan.push(item);
    }
    plan.dump()
}

/// The mapping plan: samples as `group_input_samples` makes them, labelled without extensions.
fn mapping_samples(names: &[String]) -> Vec<InputSample> {
    group_input_samples(names)
        .into_iter()
        .map(|sample| InputSample {
            name: sample_label(&sample.name).to_owned(),
            ..sample
        })
        .collect()
}

/// Groups input files into samples, in input order: each file alone, except FASTQ mates, which
/// are paired with mate 1 first and named after mate 1 without its mate marker.
pub(crate) fn group_input_samples(names: &[String]) -> Vec<InputSample> {
    let mates: Vec<Option<(String, u8, String)>> =
        names.iter().map(|name| fastq_pair_info(name)).collect();
    let mut used = vec![false; names.len()];
    let mut samples = Vec::with_capacity(names.len());
    for (index, info) in mates.iter().enumerate() {
        if used[index] {
            continue;
        }
        used[index] = true;
        let mate = info.as_ref().and_then(|(key, number, _)| {
            (index + 1..names.len()).find(|&other| {
                !used[other]
                    && mates[other]
                        .as_ref()
                        .is_some_and(|(other_key, other_number, _)| {
                            other_key == key && other_number != number
                        })
            })
        });
        let Some(other) = mate else {
            if info.is_some() {
                log::info!("No mate found for {}; using it alone.", names[index]);
            }
            samples.push(InputSample::single(names, index));
            continue;
        };
        used[other] = true;
        let (first, second) = match info {
            Some((_, 1, _)) => (index, other),
            _ => (other, index),
        };
        log::info!("Matched FASTQ pair: {} and {}", names[first], names[second]);
        let name = mates[first]
            .as_ref()
            .map_or_else(|| names[first].clone(), |(_, _, sample)| sample.clone());
        samples.push(InputSample {
            name,
            first_index: first,
            second_index: Some(second),
        });
    }
    samples
}

/// A file name without its FASTA/FASTQ extension and `.gz`, as mapping results show it.
fn sample_label(name: &str) -> &str {
    split_fastx_name(name).map_or(name, |(stem, _)| stem)
}

/// Return a normalised pair key, the mate number, and a sample name for a FASTQ file name with a
/// recognised mate marker: `_R1`/`_R2`, optionally followed by a chunk such as `_001`, or a
/// final `_1`/`_2`, `.1`/`.2` or `-1`/`-2`.
fn fastq_pair_info(filename: &str) -> Option<(String, u8, String)> {
    let (stem, FastxKind::Fastq) = split_fastx_name(filename)? else {
        return None;
    };
    let bytes = stem.as_bytes();
    let is_delimiter = |byte| matches!(byte, b'_' | b'.' | b'-');

    // Prefer the explicit R1/R2 marker, which may be followed by an Illumina
    // chunk suffix such as `_001`.
    let mut marker = None;
    for index in 1..bytes.len().saturating_sub(1) {
        if bytes[index] == b'R'
            && is_delimiter(bytes[index - 1])
            && matches!(bytes[index + 1], b'1' | b'2')
        {
            let suffix = &stem[index + 2..];
            let valid_suffix = suffix.is_empty()
                || suffix.strip_prefix('_').is_some_and(|digits| {
                    !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit())
                });
            if valid_suffix {
                marker = Some((index - 1, index + 1, index + 2, bytes[index + 1] - b'0'));
            }
        }
    }

    // Also accept the common terminal `_1` / `_2` and `.1` / `.2` forms.
    if marker.is_none() && bytes.len() >= 2 {
        let digit_index = bytes.len() - 1;
        if matches!(bytes[digit_index], b'1' | b'2') && is_delimiter(bytes[digit_index - 1]) {
            marker = Some((
                digit_index - 1,
                digit_index,
                digit_index + 1,
                bytes[digit_index] - b'0',
            ));
        }
    }

    let (marker_start, mate_index, marker_end, mate) = marker?;
    let mut key = bytes.to_vec();
    key[mate_index] = b'X';
    let pair_key = String::from_utf8(key).ok()?;
    let sample_stem = format!("{}{}", &stem[..marker_start], &stem[marker_end..]);
    let sample_name = format!("{sample_stem}{}", &filename[stem.len()..]);

    Some((pair_key, mate, sample_name))
}

/// Splits a FASTA or FASTQ file name, optionally gzipped, into its stem and kind, ignoring the
/// extension's case; `None` for any other name.
pub(crate) fn split_fastx_name(filename: &str) -> Option<(&str, FastxKind)> {
    let (stem, extension) = strip_gzip(filename).rsplit_once('.')?;
    let known = |list: &[&str]| {
        list.iter()
            .any(|known| extension.eq_ignore_ascii_case(known))
    };
    if known(&FASTA_EXTENSIONS) {
        Some((stem, FastxKind::Fasta))
    } else if known(&FASTQ_EXTENSIONS) {
        Some((stem, FastxKind::Fastq))
    } else {
        None
    }
}

/// `filename` without a final `.gz`, compared ignoring case.
fn strip_gzip(filename: &str) -> &str {
    let cut = filename.len().saturating_sub(3);
    match filename.get(cut..) {
        Some(tail) if tail.eq_ignore_ascii_case(".gz") => &filename[..cut],
        _ => filename,
    }
}

/// Produce Newick-safe, unique labels while preserving the original sample order.
pub(crate) fn make_tree_tip_names(names: &[String]) -> Vec<String> {
    use std::collections::{HashMap, HashSet};

    let stems: Vec<String> = names
        .iter()
        .map(|name| {
            let stem: String = sequence_stem(name)
                .chars()
                .map(|c| {
                    if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
                        c
                    } else {
                        '_'
                    }
                })
                .collect();
            if stem.is_empty() {
                "sample".to_string()
            } else {
                stem
            }
        })
        .collect();
    // Reserve natural stems so a duplicate "a" cannot take another sample's "a__2".
    let mut reserved: HashSet<String> = stems.iter().cloned().collect();
    let mut used = HashSet::new();
    let mut next_suffix: HashMap<String, usize> = HashMap::new();
    stems
        .into_iter()
        .map(|stem| {
            if used.insert(stem.clone()) {
                return stem;
            }
            let next = next_suffix.entry(stem.clone()).or_insert(2);
            loop {
                let candidate = format!("{stem}__{next}");
                *next += 1;
                if reserved.insert(candidate.clone()) {
                    return candidate;
                }
            }
        })
        .collect()
}

/// A file name without its FASTA, FASTQ or `.aln` extension (each optionally `.gz`, case
/// ignored); any other name is returned whole.
fn sequence_stem(name: &str) -> &str {
    if let Some((stem, _)) = split_fastx_name(name) {
        return stem;
    }
    match strip_gzip(name).rsplit_once('.') {
        Some((stem, extension)) if extension.eq_ignore_ascii_case("aln") => stem,
        _ => name,
    }
}

#[cfg(test)]
mod tests {
    use super::{
        fastq_pair_info, group_input_samples, make_tree_tip_names, mapping_samples, sample_label,
        split_fastx_name, FastxKind, InputSample,
    };

    /// Whether `group_input_samples` pairs the two files.
    fn paired(first: &str, second: &str) -> bool {
        group_input_samples(&[first.to_owned(), second.to_owned()]).len() == 1
    }

    #[test]
    fn pairs_only_when_the_read_mate_suffix_and_sample_match() {
        let mate_1 = fastq_pair_info("BARNARDS_Site_1_2017_ERR4920474_1.fastq.gz").unwrap();
        let mate_2 = fastq_pair_info("BARNARDS_Site_1_2017_ERR4920474_2.fastq.gz").unwrap();
        let different_sample =
            fastq_pair_info("BARNARDS_Site_7_2017_ERR4920592_2.fastq.gz").unwrap();

        assert_eq!(mate_1.0, mate_2.0);
        assert_eq!((mate_1.1, mate_2.1), (1, 2));
        assert_ne!(mate_1.0, different_sample.0);
        assert_eq!(mate_1.2, "BARNARDS_Site_1_2017_ERR4920474.fastq.gz");
        assert!(paired(
            "BARNARDS_Site_1_2017_ERR4920474_1.fastq.gz",
            "BARNARDS_Site_1_2017_ERR4920474_2.fastq.gz"
        ));
        assert!(!paired(
            "BARNARDS_Site_7_2017_ERR4920592_2.fastq.gz",
            "BARNARDS_Site_1_2017_ERR4920474_1.fastq.gz"
        ));
    }

    #[test]
    fn recognises_illumina_r_mates_with_chunk_suffixes() {
        let mate_1 = fastq_pair_info("sample_R1_001.fastq.gz").unwrap();
        let mate_2 = fastq_pair_info("sample_R2_001.fastq.gz").unwrap();

        assert_eq!(mate_1.0, mate_2.0);
        assert_eq!((mate_1.1, mate_2.1), (1, 2));
    }

    #[test]
    fn groups_inputs_in_input_order_with_mate_1_first() {
        let names = [
            "reads_R1.fastq.gz",
            "reference.fa",
            "BARNARDS_Site_1_2017_ERR4920474_1.fastq.gz",
            "BARNARDS_Site_1_2017_ERR4920474_2.fastq.gz",
            "BARNARDS_Site_7_2016_ERR4920603_1.fastq.gz",
            "BARNARDS_Site_7_2016_ERR4920603_2.fastq.gz",
            "BARNARDS_Site_7_2017_ERR4920592_1.fastq.gz",
            "BARNARDS_Site_7_2017_ERR4920592_2.fastq.gz",
        ]
        .map(str::to_owned);

        let samples = group_input_samples(&names);
        let plan: Vec<(&str, usize, Option<usize>)> = samples
            .iter()
            .map(|sample| {
                (
                    sample.name.as_str(),
                    sample.first_index,
                    sample.second_index,
                )
            })
            .collect();
        assert_eq!(
            plan,
            [
                ("reads_R1.fastq.gz", 0, None),
                ("reference.fa", 1, None),
                ("BARNARDS_Site_1_2017_ERR4920474.fastq.gz", 2, Some(3)),
                ("BARNARDS_Site_7_2016_ERR4920603.fastq.gz", 4, Some(5)),
                ("BARNARDS_Site_7_2017_ERR4920592.fastq.gz", 6, Some(7)),
            ]
        );
    }

    #[test]
    fn pairs_mates_anywhere_in_the_list_with_mate_1_first() {
        let names = [
            "b_2.fq",
            "a.fa",
            "b_1.fq",
            "c_R1_001.fastq.gz",
            "c_R2_001.fastq.gz",
        ]
        .map(str::to_owned);
        assert_eq!(
            group_input_samples(&names),
            [
                InputSample {
                    name: "b.fq".to_owned(),
                    first_index: 2,
                    second_index: Some(0),
                },
                InputSample {
                    name: "a.fa".to_owned(),
                    first_index: 1,
                    second_index: None,
                },
                InputSample {
                    name: "c_001.fastq.gz".to_owned(),
                    first_index: 3,
                    second_index: Some(4),
                },
            ]
        );
    }

    #[test]
    fn two_unmatched_fastqs_are_two_samples_in_input_order() {
        let names = ["sample_a_1.fastq", "sample_b_2.fastq"].map(str::to_owned);

        let samples = group_input_samples(&names);

        assert_eq!(samples.len(), 2);
        assert_eq!(samples[0].first_index, 0);
        assert_eq!(samples[1].first_index, 1);
        assert!(samples.iter().all(|sample| sample.second_index.is_none()));
    }

    #[test]
    fn two_mate_fastqs_count_as_one_sample() {
        let names = ["sample_1.fastq.gz", "sample_2.fastq.gz"].map(str::to_owned);

        assert_eq!(
            group_input_samples(&names),
            vec![InputSample {
                name: "sample.fastq.gz".to_owned(),
                first_index: 0,
                second_index: Some(1),
            }]
        );
    }

    #[test]
    fn one_or_several_unpaired_fastqs_stay_individual() {
        assert_eq!(
            group_input_samples(&["only.fq".to_owned()]),
            vec![InputSample {
                name: "only.fq".to_owned(),
                first_index: 0,
                second_index: None,
            }]
        );
        let three = group_input_samples(&["a.fq", "b.fq", "c.fq"].map(str::to_owned));
        assert_eq!(
            three
                .iter()
                .map(|sample| (sample.first_index, sample.second_index))
                .collect::<Vec<_>>(),
            [(0, None), (1, None), (2, None)]
        );
    }

    /// The mapping plan for `names` as `(label, first index, second index)` tuples.
    fn mapping_plan(names: &[&str]) -> Vec<(String, usize, Option<usize>)> {
        let names: Vec<String> = names.iter().map(|&name| name.to_owned()).collect();
        mapping_samples(&names)
            .into_iter()
            .map(|sample| (sample.name, sample.first_index, sample.second_index))
            .collect()
    }

    #[test]
    fn mapping_puts_mate_1_first_in_either_listing_order() {
        let want = vec![("x".to_owned(), 0, Some(1))];
        assert_eq!(mapping_plan(&["x_1.fastq.gz", "x_2.fastq.gz"]), want);
        assert_eq!(
            mapping_plan(&["x_2.fastq.gz", "x_1.fastq.gz"]),
            vec![("x".to_owned(), 1, Some(0))]
        );
    }

    #[test]
    fn mapping_labels_drop_the_extension_and_keep_unpaired_names() {
        assert_eq!(
            mapping_plan(&["a_1.fq", "b_2.fq"]),
            vec![("a_1".to_owned(), 0, None), ("b_2".to_owned(), 1, None)]
        );
        assert_eq!(mapping_plan(&["ref.fa"]), vec![("ref".to_owned(), 0, None)]);
        assert_eq!(
            mapping_plan(&["s_R1_001.fastq.gz", "s_R2_001.fastq.gz"]),
            vec![("s_001".to_owned(), 0, Some(1))]
        );
        assert_eq!(sample_label("notes.txt"), "notes.txt");
    }

    #[test]
    fn recognises_sequence_files_by_extension_in_any_case() {
        for name in ["a.fa", "a.FNA", "a.fasta.gz", "a.fas", "a.FA.GZ"] {
            assert_eq!(
                split_fastx_name(name),
                Some(("a", FastxKind::Fasta)),
                "{name}"
            );
        }
        for name in ["a.fq", "a.fnq.gz", "a.FASTQ.GZ"] {
            assert_eq!(
                split_fastx_name(name),
                Some(("a", FastxKind::Fastq)),
                "{name}"
            );
        }
        for name in ["a.txt", "a.gz", "fa", "a.fa.zip", "a.ä"] {
            assert_eq!(split_fastx_name(name), None, "{name}");
        }
    }

    #[test]
    fn pairs_dot_and_dash_mates_and_mixed_extensions() {
        assert!(paired("s.1.fq", "s.2.fq"));
        assert!(paired("s-1.fastq.gz", "s-2.fastq.gz"));
        assert!(paired("s_1.fastq.gz", "s_2.fq"));
        assert!(paired("s_R1.FASTQ.GZ", "s_R2.FASTQ.GZ"));
        assert!(!paired("s_r1.fastq", "s_r2.fastq"));
        assert!(!paired("s_1.fa", "s_2.fa"));
        assert!(!paired("s_1.fastq", "s_1.fastq"));
    }

    #[test]
    fn tree_tip_names_are_unique_newick_safe_stems() {
        let names = [
            "a.fa",
            "A.FASTA.GZ",
            "b c(1).fq.gz",
            "x.aln",
            "y.ALN.gz",
            ".fa",
            "a",
            "a",
            "a__2",
            "notes.txt",
        ]
        .map(str::to_owned);
        assert_eq!(
            make_tree_tip_names(&names),
            [
                "a",
                "A",
                "b_c_1_",
                "x",
                "y",
                "sample",
                "a__3",
                "a__4",
                "a__2",
                "notes.txt"
            ]
        );
    }
}
