//! Library that allows for parsing fasta and fastq files for working in a
//! WebAssembly environment.

use flate2::read::MultiGzDecoder;
#[cfg(target_family = "wasm")]
use seq_io::fasta::Reader as FastaReader;
#[cfg(target_family = "wasm")]
use seq_io::fastq::Reader as FastqReader;
use std::io::{self, Chain, Cursor, Read};

/// First two bytes of every gzip stream.
const GZ_MAGIC: [u8; 2] = [0x1F, 0x8B];

// TODO -- would be nice to improve this so the fasta/fastq is transparent
// like gzipped/not. See https://github.com/onecodex/needletail/blob/master/src/parser/mod.rs

/// Enum that differentiates between gz compressed files and plain ones
pub enum ReaderEnum<'a, F: Read + 'a> {
    /// Uncompressed file
    Plain(Chain<Cursor<[u8; 2]>, &'a mut F>),
    /// GZ compressed file
    Gzipped(MultiGzDecoder<Chain<Cursor<[u8; 2]>, &'a mut F>>),
}

impl<'a, F: Read + 'a> Read for ReaderEnum<'a, F> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            ReaderEnum::Plain(reader) => reader.read(buf),
            ReaderEnum::Gzipped(reader) => reader.read(buf),
        }
    }
}

/// Opens a FASTA reader over `file_in`, gunzipping it when it starts with the gzip magic number.
#[cfg(target_family = "wasm")]
pub fn open_fasta<'a, F: Read + 'a>(file_in: &'a mut F) -> FastaReader<ReaderEnum<'a, F>> {
    FastaReader::new(sniff_gzip(file_in))
}

/// Opens a FASTQ reader over `file_in`, gunzipping it when it starts with the gzip magic number.
#[cfg(target_family = "wasm")]
pub fn open_fastq<'a, F: Read + 'a>(file_in: &'a mut F) -> FastqReader<ReaderEnum<'a, F>> {
    FastqReader::new(sniff_gzip(file_in))
}

/// [`open_maybe_gzipped`] for sequence files, which must hold at least two bytes.
#[cfg(target_family = "wasm")]
fn sniff_gzip<'a, F: Read + 'a>(file_in: &'a mut F) -> ReaderEnum<'a, F> {
    open_maybe_gzipped(file_in).expect("Empty input file")
}

/// Reads the first two bytes and returns a reader over the whole stream, gunzipping every gzip
/// member when they are the gzip magic number; an error when there are fewer than two bytes.
pub(crate) fn open_maybe_gzipped<'a, F: Read + 'a>(
    file_in: &'a mut F,
) -> io::Result<ReaderEnum<'a, F>> {
    let mut first_two_bytes = [0; 2];
    file_in.read_exact(&mut first_two_bytes)?;
    let reader = Cursor::new(first_two_bytes).chain(file_in);
    Ok(match first_two_bytes {
        GZ_MAGIC => ReaderEnum::Gzipped(MultiGzDecoder::new(reader)),
        _ => ReaderEnum::Plain(reader),
    })
}
