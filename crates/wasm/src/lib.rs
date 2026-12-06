//! mini-mol for the web: the other crates compiled to one WebAssembly
//! module, with a JavaScript wrapper in `js/mini-mol.js`.
//!
//! The module has two functions:
//!
//! - [`describe()`] parses a SMILES string and returns everything the other
//!   crates can calculate about the molecule, as JSON.
//! - [`shape()`] parses a molecule with 3D coordinates (a component of the
//!   PDB Chemical Component Dictionary) and returns the atom positions and
//!   the electrostatic potential of the partial charges around the
//!   molecule, for a web page to draw in 3D.
//!
//! The page in `demo/` uses both.
//!
//! # The module's interface
//!
//! The module does not use `wasm-bindgen` and imports nothing from the
//! host. It exports four functions and its memory. Strings are passed as
//! UTF-8 bytes in that memory. `js/mini-mol.js` wraps these functions, so
//! this section is only for callers that do not use the wrapper.
//!
//! - `mm_alloc(len) -> ptr`: allocates `len` bytes for the caller to fill.
//! - `mm_free(ptr, len)`: frees memory that `mm_alloc`, `mm_describe` or
//!   `mm_shape` returned.
//! - `mm_describe(ptr, len) -> ptr`: reads `len` bytes of SMILES at `ptr`
//!   and returns the report. The result is the length of the report in
//!   bytes as a 4-byte little-endian integer, followed by that many bytes
//!   of JSON. The caller must free all `4 + length` bytes of the result,
//!   and its own input.
//! - `mm_shape(ptr, len) -> ptr`: the same as `mm_describe`, for `len`
//!   bytes of CIF. Returns the report of [`shape()`].
//!
//! To build the module, run `crates/wasm/build.sh`. The script puts the
//! module in the same directory as the JavaScript.

mod json;
mod report;
mod shape;

pub use json::Json;
pub use report::describe;
pub use shape::shape;

/// The size in bytes of the length prefix of a result.
const HEADER: usize = size_of::<u32>();

/// Allocates `len` zeroed bytes in the module's memory. Free them with
/// [`mm_free`].
#[unsafe(no_mangle)]
pub extern "C" fn mm_alloc(len: usize) -> *mut u8 {
    leak(vec![0; len])
}

/// Frees `len` bytes at `ptr`.
///
/// # Safety
///
/// `ptr` must be a pointer that [`mm_alloc`] returned for a request of
/// `len` bytes, or a pointer that [`mm_describe`] or [`mm_shape`] returned,
/// with `len` equal to the full size of the result. The memory must not
/// already be freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_free(ptr: *mut u8, len: usize) {
    // SAFETY: the caller guarantees that this is a boxed slice of `len` bytes
    // that `leak` released.
    drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, len)) });
}

/// Calls [`describe()`] on the SMILES in the `len` bytes at `ptr`. The result
/// is the length of the report in bytes as a little-endian `u32`, followed
/// by that many bytes of JSON. Free the result with [`mm_free`].
///
/// Bytes that are not valid UTF-8 are replaced with U+FFFD. U+FFFD is not
/// valid in SMILES, so the error in the report gives the position of the
/// invalid bytes.
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_describe(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&describe(&String::from_utf8_lossy(input))))
}

/// Calls [`shape()`] on the component in the `len` bytes of CIF at `ptr`. The
/// result has the same layout as the result of [`mm_describe`]: the length
/// in bytes as a little-endian `u32`, followed by that many bytes of JSON.
/// Free the result with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_shape(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&shape(&String::from_utf8_lossy(input))))
}

/// Encodes `report` in the layout that [`mm_describe`] and [`mm_shape`]
/// return.
fn result(report: &Json) -> Vec<u8> {
    let json = report.to_string();
    let len = u32::try_from(json.len()).expect("a report under 4 GB");
    let mut out = Vec::with_capacity(HEADER + json.len());
    out.extend(len.to_le_bytes());
    out.extend(json.bytes());
    out
}

/// Leaks `bytes` and returns a pointer to them. The caller owns the memory
/// until it calls [`mm_free`].
fn leak(bytes: Vec<u8>) -> *mut u8 {
    Box::into_raw(bytes.into_boxed_slice()).cast()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_report_crosses_as_its_length_and_its_bytes() {
        let input = "CCO ethanol";
        let report = unsafe {
            let ptr = mm_alloc(input.len());
            std::ptr::copy_nonoverlapping(input.as_ptr(), ptr, input.len());
            let out = mm_describe(ptr, input.len());
            mm_free(ptr, input.len());

            let len = u32::from_le_bytes(*out.cast::<[u8; HEADER]>()) as usize;
            let json = std::slice::from_raw_parts(out.add(HEADER), len).to_vec();
            mm_free(out, HEADER + len);
            String::from_utf8(json).unwrap()
        };
        assert_eq!(report, describe(input).to_string());
        assert!(report.contains(r#""name":"ethanol""#));
    }

    #[test]
    fn a_shape_crosses_the_same_way() {
        let input = include_str!("../../parse/tests/data/ALA.cif");
        let report = unsafe {
            let out = mm_shape(input.as_ptr(), input.len());
            let len = u32::from_le_bytes(*out.cast::<[u8; HEADER]>()) as usize;
            let json = std::slice::from_raw_parts(out.add(HEADER), len).to_vec();
            mm_free(out, HEADER + len);
            String::from_utf8(json).unwrap()
        };
        assert_eq!(report, shape(input).to_string());
        assert!(report.contains(r#""id":"ALA""#));
    }

    #[test]
    fn bytes_that_are_not_text_are_an_error_in_the_report() {
        let report = unsafe {
            let bad = [b'C', 0xff, b'C'];
            let out = mm_describe(bad.as_ptr(), bad.len());
            let len = u32::from_le_bytes(*out.cast::<[u8; HEADER]>()) as usize;
            let json = std::slice::from_raw_parts(out.add(HEADER), len).to_vec();
            mm_free(out, HEADER + len);
            String::from_utf8(json).unwrap()
        };
        assert!(report.starts_with(r#"{"ok":false"#), "{report}");
    }
}
