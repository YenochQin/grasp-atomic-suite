//! Private file-integrity and locking operations for the Suite Fortran applications.
//!
//! The Fortran C ABI passes paths and outputs as raw pointers and transfers file
//! ownership as a POSIX descriptor. Unsafe operations are needed to translate
//! those ABI values to Rust borrows and an owned file. Rust's safe I/O and
//! locking APIs perform the file operations.

use sha2::{Digest, Sha256};
use std::ffi::{CStr, OsStr, c_char};
use std::fs::{File, OpenOptions};
use std::io;
use std::os::fd::{FromRawFd, IntoRawFd, RawFd};
use std::os::unix::ffi::OsStrExt;

/// Write the file's SHA-256 as 64 lowercase ASCII bytes and return zero on success.
///
/// # Safety
///
/// `path` must be readable through its NUL terminator and remain unchanged
/// during the call. `digest` must point to 64 writable bytes, disjoint from
/// `path` and exclusively accessible for the write.
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_file_sha256(path: *const c_char, digest: *mut u8) -> i32 {
    // SAFETY: The caller provides a readable, immutable C string for this call.
    let path = OsStr::from_bytes(unsafe { CStr::from_ptr(path) }.to_bytes());
    let Ok(mut file) = File::open(path) else {
        return 1;
    };
    let mut hash = Sha256::new();
    if io::copy(&mut file, &mut hash).is_err() {
        return 1;
    }
    let encoded = format!("{:x}", hash.finalize());
    // SAFETY: SHA-256 formats to 64 hex bytes in local storage. The caller
    // provides 64 writable bytes disjoint from that storage.
    unsafe { digest.copy_from_nonoverlapping(encoded.as_ptr(), 64) };
    0
}

/// Acquire a shared lock for zero or an exclusive lock for a nonzero `writing`.
/// Return an owned descriptor on success or `-1` on failure.
///
/// # Safety
///
/// `path` must be readable through its NUL terminator and remain unchanged
/// during the call. The caller takes ownership of a successful result and
/// must return it once to [`grasp_unlock_state_files`].
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_lock_state_files(path: *const c_char, writing: i32) -> RawFd {
    // SAFETY: The caller provides a readable, immutable C string for this call.
    let path = OsStr::from_bytes(unsafe { CStr::from_ptr(path) }.to_bytes());
    let writing = writing != 0;
    let Ok(file) = OpenOptions::new()
        .read(true)
        .write(writing)
        .create(writing)
        .truncate(false)
        .open(path)
    else {
        return -1;
    };
    let lock_result = if writing {
        file.lock()
    } else {
        file.lock_shared()
    };
    if lock_result.is_err() {
        return -1;
    }
    file.into_raw_fd()
}

/// Close the lock file and release its lock.
///
/// # Safety
///
/// `lock` must be the still-open descriptor returned by a successful
/// [`grasp_lock_state_files`] call. The caller relinquishes ownership and must
/// neither use nor close it after this call.
#[unsafe(no_mangle)]
unsafe extern "C" fn grasp_unlock_state_files(lock: RawFd) {
    // SAFETY: The caller transfers exclusive ownership of a live file descriptor.
    drop(unsafe { File::from_raw_fd(lock) });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CString;
    use std::fs::{self, TryLockError};

    #[test]
    fn hashes_file_to_exactly_64_bytes() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("state");
        let c_path = CString::new(path.as_os_str().as_bytes()).unwrap();
        let mut digest = [0xa5; 65];
        // SAFETY: The C string is live and the output buffer is independently writable.
        assert_eq!(
            unsafe { grasp_file_sha256(c_path.as_ptr(), digest.as_mut_ptr()) },
            1
        );
        fs::write(path, b"abc").unwrap();
        // SAFETY: The arguments still point to the same live buffers.
        assert_eq!(
            unsafe { grasp_file_sha256(c_path.as_ptr(), digest.as_mut_ptr()) },
            0
        );
        assert_eq!(
            &digest[..64],
            b"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        assert_eq!(digest[64], 0xa5);
    }

    #[test]
    fn shared_and_exclusive_file_locks() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join(".lock");
        let c_path = CString::new(path.as_os_str().as_bytes()).unwrap();
        // SAFETY: The path is a live NUL-terminated string.
        assert_eq!(unsafe { grasp_lock_state_files(c_path.as_ptr(), 0) }, -1);
        assert!(!path.exists());

        // SAFETY: The path is a live NUL-terminated string.
        let exclusive = unsafe { grasp_lock_state_files(c_path.as_ptr(), 1) };
        assert!(exclusive >= 0);
        let other = OpenOptions::new()
            .read(true)
            .write(true)
            .open(&path)
            .unwrap();
        assert!(matches!(
            other.try_lock_shared(),
            Err(TryLockError::WouldBlock)
        ));
        // SAFETY: Return the owned descriptor exactly once.
        unsafe { grasp_unlock_state_files(exclusive) };

        // SAFETY: The path is a live NUL-terminated string.
        let shared = unsafe { grasp_lock_state_files(c_path.as_ptr(), 0) };
        assert!(shared >= 0);
        other.try_lock_shared().unwrap();
        other.unlock().unwrap();
        assert!(matches!(other.try_lock(), Err(TryLockError::WouldBlock)));
        // SAFETY: Return the owned descriptor exactly once.
        unsafe { grasp_unlock_state_files(shared) };
        other.try_lock().unwrap();
    }
}
