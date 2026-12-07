//! Import of an already aligned FASTA file, plain or gzipped: parsing, bit-plane encoding, and
//! pairwise SNP distances in strict lower-triangle order.

use std::collections::HashSet;
use std::io::{BufRead, BufReader, Read};

use super::alignment_matrix::{concrete_base_code, strict_triangle_len};
use super::fastx_wasm::open_maybe_gzipped;

/// Reads an aligned FASTA file, plain or gzipped (any number of members), and returns its sample
/// names, strict lower-triangle SNP distances, and whether any distance saturated at `u32::MAX`.
pub(crate) fn imported_alignment_distances(
    mut input: impl Read,
) -> Result<(Vec<String>, Vec<u32>, bool), String> {
    let reader = open_maybe_gzipped(&mut input)
        .map_err(|error| format!("Could not read the alignment file: {error}"))?;
    let records = read_aligned_fasta(BufReader::new(reader))?;
    let encoded = records.encoded;
    let pair_count = strict_triangle_len(encoded.len())
        .ok_or_else(|| "Imported alignment has too many samples.".to_string())?;
    let mut distances = Vec::new();
    distances
        .try_reserve_exact(pair_count)
        .map_err(|error| format!("Could not allocate distances: {error}"))?;
    let mut capped = false;
    for row in 1..encoded.len() {
        for column in 0..row {
            let (distance, saturated) = encoded[row].snp_distance(&encoded[column]);
            distances.push(distance);
            capped |= saturated;
        }
    }
    Ok((records.names, distances, capped))
}

/// Parses aligned FASTA line by line, bit-packing each record as it ends, so neither the text nor
/// all raw sequences are held at once. Checks: a header first, present and unique sample IDs (the
/// header's first word), ASCII sequences, equal lengths, and at least two records.
fn read_aligned_fasta(mut reader: impl BufRead) -> Result<ImportedRecords, String> {
    let mut records = ImportedRecords::default();
    let mut seen_names = HashSet::new();
    let mut current_name: Option<String> = None;
    let mut sequence = Vec::new();
    let mut buffer = Vec::new();
    loop {
        buffer.clear();
        let read = reader
            .read_until(b'\n', &mut buffer)
            .map_err(|error| format!("Could not read the alignment file: {error}"))?;
        if read == 0 {
            break;
        }
        let line = buffer.trim_ascii();
        if line.is_empty() {
            continue;
        }
        if let Some(header) = line.strip_prefix(b">") {
            if let Some(name) = current_name.take() {
                records.push(name, &sequence)?;
                sequence.clear();
            }
            let header = std::str::from_utf8(header)
                .map_err(|_| "FASTA headers must be UTF-8 text.".to_string())?;
            let name = header
                .split_whitespace()
                .next()
                .ok_or_else(|| "FASTA headers must include a sample ID.".to_string())?
                .to_string();
            if !seen_names.insert(name.clone()) {
                return Err(format!("Duplicate sample ID in alignment: {name}."));
            }
            current_name = Some(name);
        } else {
            let Some(name) = current_name.as_deref() else {
                return Err(
                    "Alignment files must be FASTA-formatted and start with a '>' header."
                        .to_string(),
                );
            };
            for &base in line {
                if !base.is_ascii() {
                    return Err(format!(
                        "Alignment sequence for {name} contains non-ASCII characters."
                    ));
                }
                if !base.is_ascii_whitespace() {
                    sequence.push(base.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(name) = current_name.take() {
        records.push(name, &sequence)?;
    }
    if records.names.len() < 2 {
        return Err("Transmission clustering requires at least two aligned sequences.".to_string());
    }
    Ok(records)
}

/// Records read so far, bit-packed, with the length every record must share.
#[derive(Default)]
struct ImportedRecords {
    /// Sample IDs, in file order.
    names: Vec<String>,
    /// Bit-packed sequences, in file order.
    encoded: Vec<EncodedAlignmentSequence>,
    /// The first record's length.
    alignment_len: usize,
}

impl ImportedRecords {
    /// Checks and bit-packs one complete record; every sequence must have the first one's length.
    fn push(&mut self, name: String, sequence: &[u8]) -> Result<(), String> {
        if sequence.is_empty() {
            return Err(format!("Alignment record {name} has no sequence."));
        }
        if self.names.is_empty() {
            self.alignment_len = sequence.len();
        } else if sequence.len() != self.alignment_len {
            return Err(format!(
                "Alignment sequence {name} has length {}, expected {}.",
                sequence.len(),
                self.alignment_len
            ));
        }
        self.encoded.push(EncodedAlignmentSequence::new(
            sequence,
            self.alignment_len.div_ceil(64),
        ));
        self.names.push(name);
        Ok(())
    }
}

/// One aligned sequence as bit planes: `valid` marks concrete A, C, G or T calls, and `lo`/`hi`
/// hold the two bits of each call's code, so two calls differ when either plane differs.
struct EncodedAlignmentSequence {
    lo: Vec<u64>,
    hi: Vec<u64>,
    valid: Vec<u64>,
}

impl EncodedAlignmentSequence {
    /// Encodes `sequence` into `n_words` words per plane; IUPAC codes, N and gaps stay invalid.
    fn new(sequence: &[u8], n_words: usize) -> Self {
        let mut encoded = Self {
            lo: vec![0; n_words],
            hi: vec![0; n_words],
            valid: vec![0; n_words],
        };
        for (pos, &base) in sequence.iter().enumerate() {
            if let Some(code) = concrete_base_code(base) {
                let (word, mask) = (pos / 64, 1u64 << (pos % 64));
                encoded.valid[word] |= mask;
                if code & 1 != 0 {
                    encoded.lo[word] |= mask;
                }
                if code & 2 != 0 {
                    encoded.hi[word] |= mask;
                }
            }
        }
        encoded
    }

    /// Counts positions where both calls are concrete and differ; the flag reports saturation
    /// at `u32::MAX`.
    fn snp_distance(&self, other: &Self) -> (u32, bool) {
        let (mut distance, mut saturated) = (0u32, false);
        for word in 0..self.valid.len() {
            let differs = (self.lo[word] ^ other.lo[word]) | (self.hi[word] ^ other.hi[word]);
            let mismatches = (differs & self.valid[word] & other.valid[word]).count_ones();
            saturated |= distance.checked_add(mismatches).is_none();
            distance = distance.saturating_add(mismatches);
        }
        (distance, saturated)
    }
}

#[cfg(test)]
mod tests {
    use super::imported_alignment_distances;
    use crate::wasm::alignment_matrix::{pack_entry, AlignmentMatrix};
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    /// Imports plain alignment text.
    fn import(text: &str) -> Result<(Vec<String>, Vec<u32>, bool), String> {
        imported_alignment_distances(text.as_bytes())
    }

    /// The error message for `text`, which must fail to import.
    fn error(text: &str) -> String {
        import(text).unwrap_err()
    }

    /// `bytes` as one gzip member.
    fn gzip(bytes: &[u8]) -> Vec<u8> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(bytes).unwrap();
        encoder.finish().unwrap()
    }

    #[test]
    fn rejects_malformed_alignments() {
        assert!(error("ACGT\n").contains("start with a '>' header"));
        assert!(error(">\nACGT\n>b\nACGT\n").contains("sample ID"));
        assert!(error(">a\nACGT\n>a\nACGT\n").contains("Duplicate sample ID"));
        assert!(error(">a\n>b\nACGT\n").contains("has no sequence"));
        assert!(error(">a\nACGT\n>b\nACG\n").contains("expected 4"));
        assert!(error(">a\nACGT\n").contains("at least two"));
        assert!(error(">a\nACGÑ\n>b\nACGT\n").contains("non-ASCII"));
    }

    #[test]
    fn rejects_empty_unreadable_and_non_utf8_input() {
        assert!(import("").is_err());
        assert!(import(">").is_err());
        assert!(imported_alignment_distances(&[0x1F, 0x8B, 0x00, 0x01, 0x02][..]).is_err());
        assert!(imported_alignment_distances(&b">\xFF\nACGT\n>b\nACGT\n"[..]).is_err());
    }

    #[test]
    fn parses_crlf_blank_lines_whitespace_case_and_header_tokens() {
        let text = "\r\n>s1 first sample\r\nac gt\r\n\r\n>s2\r\nACGA\r\n>s3\nacga\n";
        let (names, distances, capped) = import(text).unwrap();
        assert_eq!(names, ["s1", "s2", "s3"]);
        // Pairs (s2, s1), (s3, s1), (s3, s2).
        assert_eq!(distances, [1, 1, 0]);
        assert!(!capped);
    }

    #[test]
    fn only_concrete_calls_count_and_u_equals_t() {
        let (_, distances, _) = import(">a\nACGTU-NRYA\n>b\nTCGTTAAANC\n").unwrap();
        assert_eq!(distances, [2]);
    }

    #[test]
    fn counts_differences_in_the_last_partial_word() {
        for len in [63, 64, 65, 129] {
            let a = "A".repeat(len);
            let b = format!("{}C", "A".repeat(len - 1));
            let (_, distances, _) = import(&format!(">a\n{a}\n>b\n{b}\n")).unwrap();
            assert_eq!(distances, [1], "length {len}");
        }
    }

    #[test]
    fn gzipped_alignments_import_like_plain_text() {
        let text = ">a\nACGTACGT\n>b\nACGAACGT\n>c\nTCGAACGA\n";
        assert_eq!(
            imported_alignment_distances(gzip(text.as_bytes()).as_slice()).unwrap(),
            import(text).unwrap()
        );
    }

    #[test]
    fn exported_alignment_imports_with_the_same_distances() {
        let calls: [&[u8]; 5] = [b"ACGTN", b"ACGAR", b"TC-TA", b"ACGTA", b"GGGG-"];
        let names: Vec<String> = (0..calls.len()).map(|i| format!("s{i}")).collect();
        let mut matrix = AlignmentMatrix::<u64>::default();
        matrix.set_expected_samples(calls.len()).unwrap();
        let mut expected = Vec::new();
        for (sample, bases) in calls.iter().enumerate() {
            let mut words = Vec::new();
            for (key, &base) in bases.iter().enumerate() {
                if base != b'-' {
                    pack_entry(key as u64, base, &mut words).unwrap();
                }
            }
            let mut row = vec![0; sample];
            matrix.add_sample_words(words, &mut row).unwrap();
            expected.extend(row);
        }

        // Two samples per part: three gzip members, imported as the downloaded file is.
        let mut session = matrix.begin_export(&names, 2).unwrap();
        let mut gzip = Vec::new();
        loop {
            let chunk = matrix
                .next_export_chunk(&names, &mut session, &|_| {})
                .unwrap();
            gzip.extend(chunk.bytes);
            if chunk.complete {
                break;
            }
        }

        let (imported_names, distances, _) = imported_alignment_distances(gzip.as_slice()).unwrap();
        assert_eq!(imported_names, names);
        assert_eq!(distances, expected);
    }
}
