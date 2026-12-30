//! Check of a complete positional image against its resource limits.

use super::access::{LebSource, PositionalFile, check_zstd_window, limit};
use super::*;

/// Header of one zstd block.
const BLOCK_HEADER_BYTES: usize = 3;

/// Longest zstd frame header (magic, descriptors, dictionary and content size)
/// with the header of the first block.
const ZSTD_START_BYTES: usize = 18 + BLOCK_HEADER_BYTES;

/// Whether each read the evaluators can request from `file` fits its limits.
/// A directory too large to parse reports its own `ResourceLimit`.
pub(super) fn reads_fit(index: &FileIndex, file: &PositionalFile) -> Result<bool> {
    let source = LebSource::Positional(file);
    let (mut directories, mut largest_encoded) = (0_usize, 0_usize);
    for entry in &index.bodies {
        let fits = match index.header.format {
            LebFormat::Leb1 => row_fits(file, entry.degree, entry.components)?,
            LebFormat::Leb2V1 => frame_fits(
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
    match index.nutation_table(source) {
        Ok((_, nutation)) => {
            if !row_fits(file, nutation.degree, nutation.components)? {
                return Ok(false);
            }
        }
        Err(error @ Error::ResourceLimit { .. }) => return Err(error),
        // An absent or malformed table fails the same way with every reader.
        _ => {}
    }
    for (section, record) in [
        (SECTION_DELTA_T, DELTA_T_ENTRY_SIZE),
        (SECTION_STARS, STAR_ENTRY_SIZE),
    ] {
        if index.section(section).is_some() && record > file.limits.compressed_bytes {
            return Ok(false);
        }
    }
    file.validate_identity()?;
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
fn row_fits(file: &PositionalFile, degree: u32, components: u32) -> Result<bool> {
    let bytes = (u64::from(degree) + 1)
        .checked_mul(u64::from(components))
        .and_then(|words| words.checked_mul(8))
        .and_then(|bytes| usize::try_from(bytes).ok());
    let Some(bytes) = bytes else {
        return Ok(false);
    };
    if bytes > file.limits.frame_bytes.min(file.limits.compressed_bytes) {
        return Ok(false);
    }
    workspace_fits(file, bytes.saturating_mul(2))?;
    Ok(true)
}

/// A reservation for one decode, next to all the words that the cache may
/// retain: they stay live, and use the same budget, until they are evicted.
fn workspace_fits(file: &PositionalFile, bytes: usize) -> Result<()> {
    limit(
        "LEB decode workspace",
        bytes.saturating_add(file.limits.cache_bytes),
        file.limits.working_bytes,
    )
}

/// Compressed frame, with the reservations of its decode and its own header.
fn frame_fits(file: &PositionalFile, offset: u64, compressed: u64, decoded: u64) -> Result<bool> {
    let limits = &file.limits;
    if decoded > limits.frame_bytes as u64 || compressed > limits.compressed_bytes as u64 {
        return Ok(false);
    }
    workspace_fits(file, limits.decode_bytes(decoded, compressed)?)?;
    let mut start = [0; ZSTD_START_BYTES];
    let start = &mut start[..compressed.min(ZSTD_START_BYTES as u64) as usize];
    read(file, offset, start)?;
    check_zstd_window(start, limits.window_log_max)?;
    // Without a declared size the header does not prove the decoder's window.
    let declared = matches!(
        zstd::zstd_safe::get_frame_content_size(start),
        Ok(Some(size)) if size == decoded
    );
    Ok(declared && one_frame_fills(file, offset, compressed, start)?)
}

/// Whether the zstd frame at `offset` ends exactly after `compressed` bytes.
///
/// A blob may hold further frames, each with its own window, that add no
/// output. The walk needs only the three-byte header of each block (RFC 8878);
/// `start` holds the frame header and usually the first of them.
fn one_frame_fills(
    file: &PositionalFile,
    offset: u64,
    compressed: u64,
    start: &[u8],
) -> Result<bool> {
    const MAGIC: [u8; 4] = [0x28, 0xb5, 0x2f, 0xfd];
    const RUN_BLOCK: u32 = 1;
    let Some((magic, &[descriptor, ..])) = start.split_first_chunk::<4>() else {
        return Ok(false);
    };
    if *magic != MAGIC {
        return Ok(false);
    }
    let one_segment = descriptor & 0x20 != 0;
    let window = u64::from(!one_segment);
    let dictionary = [0, 1, 2, 4][usize::from(descriptor & 3)];
    let content_size = match descriptor >> 6 {
        0 => u64::from(one_segment),
        power => 1 << power,
    };
    let checksum = if descriptor & 4 != 0 { 4 } else { 0 };
    let mut at = 5 + window + dictionary + content_size;
    loop {
        let after_header = at + BLOCK_HEADER_BYTES as u64;
        if after_header > compressed {
            return Ok(false);
        }
        let mut header = [0; BLOCK_HEADER_BYTES];
        match start.get(at as usize..after_header as usize) {
            Some(known) => header.copy_from_slice(known),
            None => read(file, offset + at, &mut header)?,
        }
        let word = u32::from_le_bytes([header[0], header[1], header[2], 0]);
        let (is_last, kind, size) = (word & 1 != 0, word >> 1 & 3, word >> 3);
        at = after_header + u64::from(if kind == RUN_BLOCK { 1 } else { size });
        if is_last {
            return Ok(at + checksum == compressed);
        }
    }
}

/// One small read, whose file identity [`reads_fit`] validates at the end.
fn read(file: &PositionalFile, offset: u64, output: &mut [u8]) -> Result<()> {
    let offset = usize::try_from(offset).map_err(|_| Error::LebCorrupt {
        what: "LEB2 frame header".into(),
        offset: usize::MAX,
    })?;
    file.read_unvalidated(offset, output)
}
