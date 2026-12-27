//! Check of a complete positional image against its resource limits.

use super::access::{LebSource, PositionalFile, check_zstd_window, limit};
use super::*;

/// Longest zstd frame header: magic, descriptors, dictionary and content size.
const ZSTD_HEADER_BYTES: u64 = 18;

/// Whether each read the evaluators can request from `file` fits its limits.
/// A directory too large to parse reports its own `ResourceLimit`.
pub(super) fn reads_fit(index: &FileIndex, file: &PositionalFile) -> Result<bool> {
    let source = LebSource::Positional(file);
    let (mut directories, mut largest_encoded) = (0_usize, 0_usize);
    for entry in &index.bodies {
        let fits = match index.header.format {
            LebFormat::Leb1 => row_fits(file, entry.degree, entry.components),
            LebFormat::Leb2V1 => frame_fits(
                source,
                file,
                entry.data_offset,
                entry.compressed_size().unwrap_or(0),
                entry.expected_uncompressed_size()?,
            )?,
            LebFormat::Leb2V2 => {
                let (_, chunks) =
                    decode::decode_chunk_index_source(source, entry.data_offset, entry.body_id)?;
                directories = directories
                    .saturating_add(chunks.capacity() * std::mem::size_of::<ChunkEntry>());
                largest_encoded = largest_encoded.max(chunks.len() * CHUNK_ENTRY_SIZE);
                let mut fits = true;
                for chunk in chunks.iter() {
                    fits &= frame_fits(
                        source,
                        file,
                        chunk.blob_offset(),
                        chunk.compressed_size(),
                        chunk.uncompressed_size,
                    )?;
                }
                fits
            }
        };
        if !fits {
            return Ok(false);
        }
    }
    // An absent or malformed table fails the same way with every reader.
    if let Ok((_, nutation)) = index.nutation_table(source) {
        if !row_fits(file, nutation.degree, nutation.components) {
            return Ok(false);
        }
    }
    // Every directory stays once read, while the last one is still parsed.
    let metadata = file
        .resources
        .metadata
        .used()
        .saturating_add(directories)
        .saturating_add(largest_encoded);
    Ok(metadata <= file.limits.metadata_bytes)
}

/// Uncompressed row: one range, copied once into coefficient words.
fn row_fits(file: &PositionalFile, degree: u32, components: u32) -> bool {
    let bytes = (u64::from(degree) + 1)
        .checked_mul(u64::from(components))
        .and_then(|words| words.checked_mul(8));
    bytes.is_some_and(|bytes| {
        bytes <= file.limits.frame_bytes.min(file.limits.compressed_bytes) as u64
            && bytes
                .checked_mul(2)
                .is_some_and(|working| working <= file.limits.working_bytes as u64)
    })
}

/// Compressed frame, with the reservations of its decode and its own header.
fn frame_fits(
    source: LebSource<'_>,
    file: &PositionalFile,
    offset: u64,
    compressed: u64,
    decoded: u64,
) -> Result<bool> {
    let limits = &file.limits;
    if decoded > limits.frame_bytes as u64 || compressed > limits.compressed_bytes as u64 {
        return Ok(false);
    }
    limit(
        "LEB decode workspace",
        limits.decode_bytes(decoded, compressed)?,
        limits.working_bytes,
    )?;
    let header = source.blob(
        offset,
        compressed.min(ZSTD_HEADER_BYTES),
        "LEB2 frame header",
    )?;
    check_zstd_window(&header, limits.window_log_max)?;
    // Without a declared size the header does not prove the decoder's window.
    Ok(matches!(
        zstd::zstd_safe::get_frame_content_size(&header),
        Ok(Some(size)) if size == decoded
    ))
}
