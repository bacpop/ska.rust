//! The VCF decision at one reference position, shared by native `RefSka::write_vcf` and the
//! browser's VCF text: whether it is a record, its ALT bases, and each sample's genotype.

/// The content of one VCF record.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct VcfSite {
    /// ALT bases in first-seen order, each A, C, G, T or N; empty when calls are only missing.
    pub(crate) alt_bases: Vec<u8>,
    /// Each sample's genotype: `Some(0)` the reference, `Some(i)` the i-th ALT, `None` missing.
    pub(crate) genotypes: Vec<Option<usize>>,
}

impl VcfSite {
    /// The record at a position whose reference base is `ref_base`, from the samples'
    /// pseudoalignment `calls`; `None` when every call equals the reference base.
    pub(crate) fn new(ref_base: u8, calls: impl IntoIterator<Item = u8>) -> Option<Self> {
        let mut alt_bases = Vec::new();
        let mut genotypes = Vec::new();
        let mut variant = false;
        for call in calls {
            let genotype = if call == ref_base {
                Some(0)
            } else if call == b'-' {
                variant = true;
                None
            } else {
                variant = true;
                let alt = vcf_base(call);
                let index = alt_bases
                    .iter()
                    .position(|&known| known == alt)
                    .unwrap_or_else(|| {
                        alt_bases.push(alt);
                        alt_bases.len() - 1
                    });
                Some(index + 1)
            };
            genotypes.push(genotype);
        }
        variant.then_some(Self {
            alt_bases,
            genotypes,
        })
    }
}

/// A base as a VCF allele: A, C, G or T as they are, anything else N, as native's `u8_to_base`.
pub(crate) fn vcf_base(base: u8) -> u8 {
    match base {
        b'A' | b'C' | b'G' | b'T' => base,
        _ => b'N',
    }
}
