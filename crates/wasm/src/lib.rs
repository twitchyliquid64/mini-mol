//! mini-mol for the web: the other crates compiled to one WebAssembly
//! module, with a JavaScript wrapper in `js/mini-mol.js`.
//!
//! The module has two functions and one type:
//!
//! - [`describe()`] parses a SMILES string and returns everything the other
//!   crates can calculate about the molecule, as JSON.
//! - [`shape()`] parses a molecule with 3D coordinates (a component of the
//!   PDB Chemical Component Dictionary) and returns the atom positions and
//!   the electrostatic potential of the partial charges around the
//!   molecule, for a web page to draw in 3D.
//! - A [`Relaxation`] minimises the energy of a molecule from SMILES. It
//!   takes steps in groups and returns the positions of the atoms after
//!   each group, so that a web page can show the minimisation as it runs.
//!   A minimisation can take seconds, so a page runs it in a web worker
//!   (`js/relax-worker.js`).
//!
//! The page in `demo/` uses all three.
//!
//! # The module's interface
//!
//! The module does not use `wasm-bindgen` and imports nothing from the
//! host. It exports seven functions and its memory. Strings are passed as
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
//! - `mm_relax_start(ptr, len) -> ptr`: the same as `mm_describe`. Starts a
//!   [`Relaxation`] and returns its first report, with a `handle` member
//!   for the other two functions. The handle is never 0.
//! - `mm_relax_step(handle, steps) -> ptr`: takes up to `steps` steps of
//!   the relaxation and returns `{"ok":true,"frame":...}`. The result has
//!   the same layout as the result of `mm_describe`.
//! - `mm_relax_free(handle)`: ends the relaxation and frees its memory.
//!   A handle that is not in use is ignored.
//!
//! To build the module, run `crates/wasm/build.sh`. The script puts the
//! module in the same directory as the JavaScript.

mod json;
mod relax;
mod report;
mod shape;

use std::cell::RefCell;

pub use json::Json;
pub use relax::Relaxation;
pub use report::describe;
pub use shape::shape;

thread_local! {
    /// The relaxations in progress. The handle of a relaxation is its index
    /// plus one. A finished relaxation leaves `None`, and the next one
    /// takes its place.
    static RELAXATIONS: RefCell<Vec<Option<Relaxation>>> = const { RefCell::new(Vec::new()) };
}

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

/// Calls [`Relaxation::start`] on the SMILES in the `len` bytes at `ptr`.
/// If the relaxation starts, the report has a `handle` member for
/// [`mm_relax_step`] and [`mm_relax_free`]. The result has the same layout
/// as the result of [`mm_describe`]. Free the result with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_relax_start(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    let report = match Relaxation::start(&String::from_utf8_lossy(input)) {
        Ok((relaxation, mut report)) => {
            report.push("handle", store(relaxation));
            report
        }
        Err(error) => error,
    };
    leak(result(&report))
}

/// Takes up to `steps` steps of the relaxation with handle `handle`. The
/// report is `{"ok":true,"frame":...}`, or `ok` is `false` if no
/// relaxation has the handle. The result has the same layout as the
/// result of [`mm_describe`]. Free the result with [`mm_free`].
#[unsafe(no_mangle)]
pub extern "C" fn mm_relax_step(handle: u32, steps: u32) -> *mut u8 {
    let frame = RELAXATIONS.with_borrow_mut(|relaxations| {
        let relaxation = slot(relaxations, handle)?.as_mut()?;
        Some(relaxation.step(steps as usize))
    });
    let report = match frame {
        Some(frame) => Json::object([("ok", true.into()), ("frame", frame)]),
        None => Json::object([
            ("ok", false.into()),
            (
                "error",
                Json::object([(
                    "message",
                    format!("no relaxation has the handle {handle}").into(),
                )]),
            ),
        ]),
    };
    leak(result(&report))
}

/// Ends the relaxation with handle `handle` and frees its memory. Does
/// nothing if no relaxation has the handle.
#[unsafe(no_mangle)]
pub extern "C" fn mm_relax_free(handle: u32) {
    RELAXATIONS.with_borrow_mut(|relaxations| {
        if let Some(slot) = slot(relaxations, handle) {
            *slot = None;
        }
    });
}

/// Stores `relaxation` in the first free slot and returns its handle.
fn store(relaxation: Relaxation) -> u32 {
    RELAXATIONS.with_borrow_mut(|relaxations| {
        let index = match relaxations.iter().position(Option::is_none) {
            Some(free) => {
                relaxations[free] = Some(relaxation);
                free
            }
            None => {
                relaxations.push(Some(relaxation));
                relaxations.len() - 1
            }
        };
        u32::try_from(index + 1).expect("fewer than 4 billion relaxations")
    })
}

/// Returns the slot of the relaxation with handle `handle`, or `None` if
/// the handle is 0 or past the end.
fn slot(relaxations: &mut [Option<Relaxation>], handle: u32) -> Option<&mut Option<Relaxation>> {
    let index = usize::try_from(handle).ok()?.checked_sub(1)?;
    relaxations.get_mut(index)
}

/// Encodes `report` in the layout that [`mm_describe`] and the other
/// functions return.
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

    /// Returns the JSON text of a result, and frees it.
    unsafe fn read(out: *mut u8) -> String {
        unsafe {
            let len = u32::from_le_bytes(*out.cast::<[u8; HEADER]>()) as usize;
            let json = std::slice::from_raw_parts(out.add(HEADER), len).to_vec();
            mm_free(out, HEADER + len);
            String::from_utf8(json).unwrap()
        }
    }

    #[test]
    fn a_relaxation_runs_through_its_handle_until_it_is_freed() {
        let input = "CCO";
        let start = unsafe { read(mm_relax_start(input.as_ptr(), input.len())) };
        let handle: u32 = start
            .rsplit_once(r#""handle":"#)
            .and_then(|(_, rest)| rest.trim_end_matches('}').parse().ok())
            .unwrap_or_else(|| panic!("{start}"));
        assert_ne!(handle, 0);

        let frame = unsafe { read(mm_relax_step(handle, 20)) };
        assert!(
            frame.starts_with(r#"{"ok":true,"frame":{"steps":20,"#),
            "{frame}"
        );

        mm_relax_free(handle);
        let gone = unsafe { read(mm_relax_step(handle, 1)) };
        assert!(gone.starts_with(r#"{"ok":false"#), "{gone}");
        assert!(unsafe { read(mm_relax_step(0, 1)) }.starts_with(r#"{"ok":false"#));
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
