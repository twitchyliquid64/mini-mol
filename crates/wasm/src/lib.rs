//! mini-mol for the web: the other crates compiled to one WebAssembly
//! module, with a JavaScript layer over it in `js/mini-mol.js`.
//!
//! What the module does is [`describe`]: read a SMILES string and say
//! everything the other crates know about the molecule, as JSON. And
//! [`shape`]: read a molecule with coordinates, a component of the PDB's
//! Chemical Component Dictionary, and say where its atoms are and what
//! the field of their charges is around it, for a page to draw in three
//! dimensions. The page in `demo/` shows both.
//!
//! # The module's interface
//!
//! There is no `wasm-bindgen` here, and nothing imported from the host:
//! the module exports four functions and its memory, and strings cross as
//! UTF-8 in that memory. `js/mini-mol.js` wraps them, so this is for
//! whoever calls the module from somewhere else.
//!
//! - `mm_alloc(len) -> ptr`: room for `len` bytes, for the caller to fill.
//! - `mm_free(ptr, len)`: gives back what `mm_alloc`, `mm_describe` or
//!   `mm_shape` returned.
//! - `mm_describe(ptr, len) -> ptr`: reads `len` bytes of SMILES at `ptr`
//!   and returns the report: its length in bytes as four bytes, low byte
//!   first, and then that many bytes of JSON. The caller frees it, all
//!   `4 + length` bytes, and its own input.
//! - `mm_shape(ptr, len) -> ptr`: the same, for `len` bytes of CIF and
//!   the shape of the component they hold.
//!
//! Build it with `crates/wasm/build.sh`, which leaves the module beside
//! the JavaScript.

mod json;
mod report;
mod shape;

pub use json::Json;
pub use report::describe;
pub use shape::shape;

/// How many bytes say how long a result is, ahead of it.
const HEADER: usize = size_of::<u32>();

/// Room for `len` bytes in the module's memory, zeroed. Give it back with
/// [`mm_free`].
#[unsafe(no_mangle)]
pub extern "C" fn mm_alloc(len: usize) -> *mut u8 {
    leak(vec![0; len])
}

/// Gives back `len` bytes at `ptr`.
///
/// # Safety
///
/// `ptr` must have come from [`mm_alloc`] asked for `len` bytes, or from
/// [`mm_describe`] or [`mm_shape`] with `len` the whole of the result,
/// and not have been given back already.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_free(ptr: *mut u8, len: usize) {
    // SAFETY: the caller says this is a boxed slice of `len` bytes that
    // `leak` let go of.
    drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, len)) });
}

/// Describes the SMILES in the `len` bytes at `ptr`: [`describe`], for
/// JavaScript. The result is its length in bytes as a little-endian
/// `u32`, then that many bytes of JSON; give it back with [`mm_free`].
///
/// Bytes that are not UTF-8 are read as U+FFFD, which no SMILES holds, so
/// the report says where they are.
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_describe(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller says there are `len` bytes to read at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&describe(&String::from_utf8_lossy(input))))
}

/// The shape of the component in the `len` bytes of CIF at `ptr`:
/// [`shape`], for JavaScript. The result is as [`mm_describe`]'s: its
/// length in bytes as a little-endian `u32`, then that many bytes of
/// JSON; give it back with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_shape(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller says there are `len` bytes to read at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&shape(&String::from_utf8_lossy(input))))
}

/// `report` as [`mm_describe`] and [`mm_shape`] return it.
fn result(report: &Json) -> Vec<u8> {
    let json = report.to_string();
    let len = u32::try_from(json.len()).expect("a report under 4 GB");
    let mut out = Vec::with_capacity(HEADER + json.len());
    out.extend(len.to_le_bytes());
    out.extend(json.bytes());
    out
}

/// Lets go of `bytes`, for the caller to hold until [`mm_free`].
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
