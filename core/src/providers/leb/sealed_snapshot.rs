//! Linux-only sharing of the pinned compressed medium image. A private runtime
//! directory coordinates peers; it grants no authority over coefficient bytes.

use super::storage::{ImageStorage, MEDIUM_CORE_BYTES, medium_snapshot_digest, open_regular_file};
use rustix::fs::{
    AtFlags, Dir, FlockOperation, MemfdFlags, Mode, OFlags, SealFlags, fcntl_add_seals,
    fcntl_get_seals, flock, memfd_create, open, openat, unlinkat,
};
use rustix::io::Errno;
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{self, Read, Seek, Write};
use std::os::fd::AsRawFd;
use std::os::unix::fs::MetadataExt;
use std::path::Path;
use std::time::{Duration, Instant};

const SEALS: SealFlags = SealFlags::WRITE
    .union(SealFlags::SHRINK)
    .union(SealFlags::GROW)
    .union(SealFlags::SEAL);
const MAX_ENTRIES: usize = 256;
const LOCK_TIMEOUT: Duration = Duration::from_secs(2);
const OPEN_FLAGS: OFlags = OFlags::CLOEXEC
    .union(OFlags::NOFOLLOW)
    .union(OFlags::NONBLOCK);

pub(super) struct Registration {
    directory: File,
    name: String,
    pid: u32,
}

impl Drop for Registration {
    fn drop(&mut self) {
        // A forked child can inherit the image and its file descriptors.
        if self.pid == std::process::id() {
            let _ = unlinkat(&self.directory, self.name.as_str(), AtFlags::empty());
        }
    }
}

pub(super) fn shared_medium(source: &Path, directory: &Path) -> Option<ImageStorage> {
    let mut source = open_regular_file(source).ok()?;
    if source.metadata().ok()?.len() != MEDIUM_CORE_BYTES {
        return None;
    }
    let directory = open_private_directory(directory)?;
    let namespace = format!("medium-v2-{}", medium_snapshot_digest());
    let lock = File::from(
        openat(
            &directory,
            format!("{namespace}.lock").as_str(),
            OPEN_FLAGS | OFlags::RDWR | OFlags::CREATE,
            Mode::RUSR | Mode::WUSR,
        )
        .ok()?,
    );
    let metadata = lock.metadata().ok()?;
    if !metadata.is_file() || metadata.nlink() != 1 || metadata.mode() & 0o077 != 0 {
        return None;
    }
    let deadline = Instant::now() + LOCK_TIMEOUT;
    loop {
        match flock(&lock, FlockOperation::NonBlockingLockExclusive) {
            Ok(()) => break,
            Err(Errno::WOULDBLOCK) if Instant::now() < deadline => {
                std::thread::sleep(Duration::from_millis(4));
            }
            Err(_) => return None,
        }
    }

    let prefix = format!("{namespace}-peer-");
    let (file, map) = match find_peer(&directory, &prefix, &mut source).ok()? {
        Some(peer) => peer,
        None => {
            let file = create_snapshot(&mut source).ok()?;
            // SAFETY: create_snapshot seals the verified image against writes,
            // growth and truncation before returning the descriptor.
            let map = unsafe { memmap2::MmapOptions::new().map(&file) }.ok()?;
            (file, map)
        }
    };
    let fd = file.as_raw_fd();
    // Sharing requires a working procfs view of these descriptors. Read-only
    // open also verifies that the peer reference we publish can be followed.
    open_regular_file(Path::new(&format!("/proc/self/fd/{fd}"))).ok()?;
    let pid = std::process::id();
    let name = format!("{prefix}{pid}-{fd}");
    openat(
        &directory,
        name.as_str(),
        OPEN_FLAGS | OFlags::CREATE | OFlags::WRONLY,
        Mode::RUSR | Mode::WUSR,
    )
    .ok()?;
    Some(ImageStorage::Mapped {
        map,
        _registration: Some(Registration {
            directory,
            name,
            pid,
        }),
        file,
    })
}

fn open_private_directory(path: &Path) -> Option<File> {
    if !path.is_absolute() {
        return None;
    }
    let directory = File::from(
        open(
            path,
            OPEN_FLAGS | OFlags::RDONLY | OFlags::DIRECTORY,
            Mode::empty(),
        )
        .ok()?,
    );
    let metadata = directory.metadata().ok()?;
    (metadata.uid() == rustix::process::geteuid().as_raw() && metadata.mode() & 0o777 == 0o700)
        .then_some(directory)
}

fn parse_record(name: &str, prefix: &str) -> Option<(u32, i32)> {
    let (pid, fd) = name.strip_prefix(prefix)?.split_once('-')?;
    let (pid, fd) = (pid.parse().ok()?, fd.parse().ok()?);
    (pid > 0 && fd >= 0).then_some((pid, fd))
}

fn find_peer(
    directory: &File,
    prefix: &str,
    source: &mut File,
) -> io::Result<Option<(File, memmap2::Mmap)>> {
    let mut entries = Dir::read_from(directory)?;
    let mut unavailable = false;
    for _ in 0..MAX_ENTRIES {
        let Some(entry) = entries.read() else {
            return if unavailable {
                Err(io::Error::new(
                    io::ErrorKind::PermissionDenied,
                    "cannot inspect sealed LEB peer",
                ))
            } else {
                Ok(None)
            };
        };
        let entry = entry?;
        let name = entry.file_name();
        let Some((pid, fd)) = name
            .to_str()
            .ok()
            .and_then(|name| parse_record(name, prefix))
        else {
            continue;
        };
        match open_regular_file(Path::new(&format!("/proc/{pid}/fd/{fd}"))) {
            Ok(file)
                if fcntl_get_seals(&file).is_ok_and(|flags| flags.contains(SEALS))
                    && file.metadata()?.len() == MEDIUM_CORE_BYTES =>
            {
                // SAFETY: the irreversible seals were checked before the
                // length. Neither can change during verification or use.
                let map = unsafe { memmap2::MmapOptions::new().map(&file) }?;
                if verify_peer(source, &map)? {
                    return Ok(Some((file, map)));
                }
            }
            Ok(_) => {}
            Err(error)
                if matches!(
                    error.kind(),
                    io::ErrorKind::NotFound | io::ErrorKind::InvalidInput
                ) || error.raw_os_error() == Some(Errno::NXIO.raw_os_error()) => {}
            Err(error) if error.kind() == io::ErrorKind::PermissionDenied => {
                unavailable = true;
                continue;
            }
            Err(error) => return Err(error),
        }
        let _ = unlinkat(directory, name, AtFlags::empty());
    }
    Err(io::Error::other(
        "sealed LEB peer directory entry limit exceeded",
    ))
}

fn create_snapshot(source: &mut File) -> io::Result<File> {
    source.rewind()?;
    let fd = memfd_create(
        "libephemeris-medium",
        MemfdFlags::CLOEXEC | MemfdFlags::ALLOW_SEALING,
    )?;
    let mut shared = File::from(fd);
    let mut hash = Sha256::new();
    let mut buffer = [0; 64 * 1024];
    let mut remaining = MEDIUM_CORE_BYTES as usize;
    while remaining != 0 {
        let length = remaining.min(buffer.len());
        let block = &mut buffer[..length];
        source.read_exact(block)?;
        shared.write_all(block)?;
        hash.update(block);
        remaining -= length;
    }
    check_digest(source, &hash.finalize())?;
    fcntl_add_seals(&shared, SEALS)?;
    Ok(shared)
}

fn verify_peer(source: &mut File, mapped: &[u8]) -> io::Result<bool> {
    source.rewind()?;
    let mut hash = Sha256::new();
    let mut buffer = [0; 64 * 1024];
    let mut matches = true;
    for expected in mapped.chunks(buffer.len()) {
        let actual = &mut buffer[..expected.len()];
        source.read_exact(actual)?;
        matches &= actual == expected;
        hash.update(actual);
    }
    // A worker with the wrong source must not evict another worker's peer.
    check_digest(source, &hash.finalize())?;
    Ok(matches)
}

fn check_digest(source: &mut File, digest: &[u8]) -> io::Result<()> {
    if source.read(&mut [0])? != 0 || crate::download::hex_of(digest) != medium_snapshot_digest() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "LEB differs from pinned medium image",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::os::unix::fs::DirBuilderExt;
    use std::os::unix::net::UnixStream;
    use std::path::PathBuf;

    struct Registry(PathBuf);

    impl Registry {
        fn new() -> Self {
            let path = crate::download::temp_path_for(&std::env::temp_dir().join("leb-registry"));
            fs::DirBuilder::new().mode(0o700).create(&path).unwrap();
            Self(path)
        }
    }

    impl Drop for Registry {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn dropping_the_mapping_unregisters_its_descriptor() {
        let registry = Registry::new();
        let file = File::from(memfd_create("test-leb", MemfdFlags::ALLOW_SEALING).unwrap());
        file.set_len(1).unwrap();
        fcntl_add_seals(&file, SEALS).unwrap();
        // SAFETY: the test sealed the image before mapping it.
        let map = unsafe { memmap2::MmapOptions::new().map(&file) }.unwrap();
        let pid = std::process::id();
        let name = format!("medium-test-peer-{pid}-{}", file.as_raw_fd());
        let record = registry.0.join(&name);
        File::create(&record).unwrap();
        let storage = ImageStorage::Mapped {
            map,
            _registration: Some(Registration {
                directory: open_private_directory(&registry.0).unwrap(),
                name,
                pid,
            }),
            file,
        };

        drop(storage);
        assert!(!record.exists());
    }

    #[test]
    fn socket_records_expire_without_touching_other_image_namespaces() {
        let registry = Registry::new();
        let (socket, _peer) = UnixStream::pair().unwrap();
        let suffix = format!("{}-{}", std::process::id(), socket.as_raw_fd());
        let expired = registry.0.join(format!("medium-current-peer-{suffix}"));
        let other = registry.0.join(format!("medium-other-peer-{suffix}"));
        File::create(&expired).unwrap();
        File::create(&other).unwrap();
        let mut source = File::create(registry.0.join("source")).unwrap();
        let directory = open_private_directory(&registry.0).unwrap();

        assert!(
            find_peer(&directory, "medium-current-peer-", &mut source)
                .unwrap()
                .is_none()
        );
        assert!(!expired.exists());
        assert!(other.exists());
    }
}
