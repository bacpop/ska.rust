//! VCF text for browser mapping, with the records of native `ska map -f vcf` (see `VcfSite`).

use crate::ska_ref::vcf_site::{vcf_base, VcfSite};

/// Writes mapped samples as VCF text from their pseudoalignment rows (chromosomes concatenated).
/// Records come from [`VcfSite`], as natively. The header adds `##source` and the GT `##FORMAT`
/// line, and tabs and line breaks in sample names become `_`.
pub(crate) fn write_vcf_text(
    chrom_names: &[String],
    reference: &[Vec<u8>],
    sample_names: &[String],
    rows: &[Vec<u8>],
) -> Result<String, String> {
    let total: usize = reference.iter().map(Vec::len).sum();
    if rows.len() != sample_names.len() || rows.iter().any(|row| row.len() != total) {
        return Err("Pseudoalignment rows do not match the reference and sample names.".into());
    }
    let mut vcf = String::from("##fileformat=VCFv4.3\n##source=ska.rust\n");
    for chrom_name in chrom_names {
        vcf.push_str(&format!("##contig=<ID={chrom_name}>\n"));
    }
    vcf.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    vcf.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for sample_name in sample_names {
        vcf.push('\t');
        vcf.push_str(&sanitise_sample_name(sample_name));
    }
    vcf.push('\n');

    let mut offset = 0;
    for (chrom, sequence) in reference.iter().enumerate() {
        let chrom_name = chrom_names.get(chrom).map_or("contig", String::as_str);
        for (pos, &ref_base) in sequence.iter().enumerate() {
            if let Some(site) = VcfSite::new(ref_base, rows.iter().map(|row| row[offset + pos])) {
                push_record(&mut vcf, chrom_name, pos, vcf_base(ref_base), &site);
            }
        }
        offset += sequence.len();
    }
    Ok(vcf)
}

/// Appends one record: CHROM, 1-based POS, REF, ALT (`.` when calls are only missing), and GT.
fn push_record(vcf: &mut String, chrom: &str, pos: usize, ref_base: u8, site: &VcfSite) {
    vcf.push_str(&format!(
        "{chrom}\t{}\t.\t{}\t",
        pos + 1,
        char::from(ref_base)
    ));
    if site.alt_bases.is_empty() {
        vcf.push('.');
    }
    for (index, &alt) in site.alt_bases.iter().enumerate() {
        if index > 0 {
            vcf.push(',');
        }
        vcf.push(char::from(alt));
    }
    vcf.push_str("\t.\t.\t.\tGT");
    for genotype in &site.genotypes {
        vcf.push('\t');
        match genotype {
            Some(index) => vcf.push_str(&index.to_string()),
            None => vcf.push('.'),
        }
    }
    vcf.push('\n');
}

/// Replaces tabs and line breaks, which would break the header line.
fn sanitise_sample_name(name: &str) -> String {
    name.chars()
        .map(|c| {
            if matches!(c, '\t' | '\r' | '\n') {
                '_'
            } else {
                c
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::write_vcf_text;
    use std::fs::read_to_string;

    /// Reads a file from ska's `tests/` folder.
    fn test_file(path: &str) -> String {
        read_to_string(format!("{}/tests/{path}", env!("CARGO_MANIFEST_DIR"))).unwrap()
    }

    /// Splits FASTA text into record names (first header token) and sequences.
    fn fasta_records(text: &str) -> (Vec<String>, Vec<Vec<u8>>) {
        let mut names = Vec::new();
        let mut sequences: Vec<Vec<u8>> = Vec::new();
        for line in text.lines() {
            if let Some(header) = line.strip_prefix('>') {
                names.push(header.split_whitespace().next().unwrap_or("").to_owned());
                sequences.push(Vec::new());
            } else if let Some(sequence) = sequences.last_mut() {
                sequence.extend(line.trim().bytes());
            }
        }
        (names, sequences)
    }

    /// The `#CHROM` line and records of a VCF, without the `##` header lines.
    fn body(text: &str) -> Vec<String> {
        text.lines()
            .filter(|line| !line.starts_with("##"))
            .map(str::to_owned)
            .collect()
    }

    #[test]
    fn records_match_native_ska_map_vcf() {
        for (reference, alignment, native_vcf) in [
            ("test_ref.fa", "map_aln.stdout", "map_vcf.stdout"),
            (
                "test_ref_two_chrom.fa",
                "map_aln_two_chrom.stdout",
                "map_vcf_two_chrom.stdout",
            ),
            (
                "test_ref.fa",
                "map_aln_k9.masked.stdout",
                "map_vcf_k9.masked.stdout",
            ),
            (
                "test_ref_two_chrom_repeats.fa",
                "map_aln_two_chrom.masked.stdout",
                "map_vcf_two_chrom.masked.stdout",
            ),
            (
                "test_ref.fa",
                "map_aln_indels.stdout",
                "map_vcf_indels.stdout",
            ),
        ] {
            let (chrom_names, sequence) =
                fasta_records(&test_file(&format!("test_files_in/{reference}")));
            let (sample_names, rows) =
                fasta_records(&test_file(&format!("test_results_correct/{alignment}")));
            let vcf = write_vcf_text(&chrom_names, &sequence, &sample_names, &rows).unwrap();
            let expected = test_file(&format!("test_results_correct/{native_vcf}"));
            assert_eq!(body(&vcf), body(&expected), "{native_vcf}");
        }
    }

    #[test]
    fn genotypes_number_alts_in_first_seen_order() {
        let vcf = write_vcf_text(
            &["c".to_owned()],
            &[b"ACGT".to_vec()],
            &["s\t1".to_owned(), "s2".to_owned(), "s3".to_owned()],
            &[b"AGGT".to_vec(), b"ATGa".to_vec(), b"A-GR".to_vec()],
        )
        .unwrap();
        assert_eq!(
            body(&vcf),
            [
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts_1\ts2\ts3",
                "c\t2\t.\tC\tG,T\t.\t.\t.\tGT\t1\t2\t.",
                "c\t4\t.\tT\tN\t.\t.\t.\tGT\t0\t1\t1",
            ]
        );
    }

    #[test]
    fn missing_only_sites_are_records_without_alts() {
        let vcf = write_vcf_text(
            &["c".to_owned()],
            &[b"AC".to_vec()],
            &["s".to_owned()],
            &[b"A-".to_vec()],
        )
        .unwrap();
        assert_eq!(body(&vcf)[1..], ["c\t2\t.\tC\t.\t.\t.\t.\tGT\t."]);
    }

    #[test]
    fn rows_must_match_the_reference_and_names() {
        let names = ["s".to_owned()];
        let reference = [b"ACGT".to_vec()];
        assert!(write_vcf_text(&[], &reference, &names, &[b"ACG".to_vec()]).is_err());
        assert!(write_vcf_text(&[], &reference, &names, &[]).is_err());
    }
}
