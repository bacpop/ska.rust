//! Pairwise SNP distances as a gzip-compressed square CSV matrix.

use std::io::{Error, ErrorKind, Write};

use flate2::write::GzEncoder;
use flate2::Compression;

use super::alignment_matrix::{strict_triangle_index, strict_triangle_len};

/// Writes `names` and their strict lower-triangle `flat_distances` as a gzip-compressed square
/// CSV with a zero diagonal; fewer than three samples give empty output, as no tree is built.
pub(crate) fn distances_csv_gzip(
    names: &[String],
    flat_distances: &[u32],
) -> std::io::Result<Vec<u8>> {
    let n = names.len();
    let invalid = |message: &str| Error::new(ErrorKind::InvalidData, message.to_string());
    let expected = strict_triangle_len(n)
        .ok_or_else(|| invalid("Sample count exceeds the distance index range."))?;
    if flat_distances.len() != expected {
        return Err(invalid("Distance count does not match the sample count."));
    }
    if n < 3 {
        return Ok(Vec::new());
    }

    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    for name in names {
        encoder.write_all(b",")?;
        write_csv_field(&mut encoder, name)?;
    }
    encoder.write_all(b"\n")?;
    for (i, name) in names.iter().enumerate() {
        write_csv_field(&mut encoder, name)?;
        for j in 0..n {
            if i == j {
                encoder.write_all(b",0")?;
            } else {
                let index = strict_triangle_index(i.max(j), i.min(j))
                    .ok_or_else(|| invalid("Invalid strict-triangle distance index."))?;
                write!(encoder, ",{}", flat_distances[index])?;
            }
        }
        encoder.write_all(b"\n")?;
    }
    encoder.finish()
}

/// Writes one CSV field, quoted only when it holds a comma, quote or line break (RFC 4180).
fn write_csv_field(out: &mut impl Write, field: &str) -> std::io::Result<()> {
    if field.contains([',', '"', '\n', '\r']) {
        write!(out, "\"{}\"", field.replace('"', "\"\""))
    } else {
        out.write_all(field.as_bytes())
    }
}

#[cfg(test)]
mod tests {
    use super::distances_csv_gzip;
    use flate2::read::GzDecoder;
    use std::io::Read;

    /// The decompressed CSV for `names` and `distances`.
    fn decoded(names: &[String], distances: &[u32]) -> String {
        let compressed = distances_csv_gzip(names, distances).unwrap();
        let mut text = String::new();
        GzDecoder::new(compressed.as_slice())
            .read_to_string(&mut text)
            .unwrap();
        text
    }

    #[test]
    fn gzip_distance_csv_preserves_square_matrix_and_integer_values() {
        let names = ["sample-a", "sample-b", "sample-c", "sample-d"].map(str::to_owned);
        assert_eq!(
            decoded(&names, &[1, 2, 3, 4, 5, 6]),
            ",sample-a,sample-b,sample-c,sample-d\n\
sample-a,0,1,2,4\n\
sample-b,1,0,3,5\n\
sample-c,2,3,0,6\n\
sample-d,4,5,6,0\n"
        );
    }

    #[test]
    fn gzip_distance_csv_is_empty_when_alignment_is_too_small() {
        let names = ["one", "two"].map(str::to_owned);
        assert!(distances_csv_gzip(&names, &[5]).unwrap().is_empty());
        assert!(distances_csv_gzip(&names, &[]).is_err());
    }

    #[test]
    fn gzip_distance_csv_rejects_a_malformed_triangle() {
        let names = ["a", "b", "c", "d"].map(str::to_owned);
        assert!(distances_csv_gzip(&names, &[1, 2, 3]).is_err());
    }

    #[test]
    fn names_with_commas_or_quotes_are_quoted() {
        let names = ["plain", "a,b", "say \"hi\""].map(str::to_owned);
        assert_eq!(
            decoded(&names, &[1, 2, 3]),
            ",plain,\"a,b\",\"say \"\"hi\"\"\"\n\
plain,0,1,2\n\
\"a,b\",1,0,3\n\
\"say \"\"hi\"\"\",2,3,0\n"
        );
    }
}
