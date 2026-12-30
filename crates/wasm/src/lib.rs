//! mini-mol for the web: the other crates compiled to one WebAssembly
//! module, with a JavaScript wrapper in `js/mini-mol.js`.
//!
//! The module has fourteen functions and two types:
//!
//! - [`describe()`] parses a SMILES string, a Molfile, or a peptide, DNA
//!   or RNA sequence after a prefix such as `peptide:`, and returns
//!   everything the other crates can calculate about the molecule, as
//!   JSON.
//! - [`molfile()`] parses a SMILES string and returns a 2D Molfile of the
//!   molecule.
//! - [`shape()`] parses a molecule with 3D coordinates (a component of the
//!   PDB Chemical Component Dictionary) and returns the atom positions and
//!   the electrostatic potential of the partial charges around the
//!   molecule, for a web page to draw in 3D.
//! - [`find()`] parses a SMARTS pattern and a SMILES string and returns
//!   the matches of the pattern in the molecule, as JSON.
//! - [`standardise()`] parses a SMILES string and returns the standard
//!   forms and the tautomers of the molecule, as JSON.
//! - [`reagent()`] parses a SMILES string and returns the roles of the
//!   molecule as a reagent, as JSON.
//! - [`fragments()`] parses a SMILES string and returns the Murcko
//!   scaffold, the generic framework, and the RECAP and BRICS fragments
//!   of the molecule, as JSON.
//! - [`r_groups()`] parses the SMILES of a core and of a series of
//!   molecules, and returns the R groups of each molecule, as JSON.
//! - [`fingerprint()`] parses a SMILES string and returns a fingerprint
//!   and the atoms of the environments of each bit, as JSON.
//! - [`similarity()`] parses two SMILES strings and returns their
//!   similarity for each kind of fingerprint, as JSON.
//! - [`transform()`] parses a reaction SMARTS and the SMILES of the
//!   reactants, and returns the products of each outcome and a reaction
//!   scheme of it, as JSON.
//! - [`reaction_search()`] parses a reaction SMARTS and a reaction SMILES
//!   and returns the number of matches of the pattern in the reaction, as
//!   JSON.
//! - [`route()`] parses the SMILES of a target molecule and of a stock of
//!   starting materials, and returns the synthesis routes that the common
//!   [`mm_predict::NAMED_REACTIONS`] give, with reaction schemes, as JSON.
//!   The routes are in order of the cost of their steps, from the
//!   probabilities that [`mm_predict::PredictedCost`] predicts.
//! - [`prediction()`] parses the SMILES of the molecules of a flask and of
//!   the reagents, and returns the predicted products in order of share,
//!   with the terms of each score and a reaction scheme, as JSON.
//! - A [`Calculation`] runs Hartree–Fock on a small molecule from
//!   SMILES and keeps the result. [`Calculation::surface`] returns the
//!   triangles of the surface of the electron density or of one orbital,
//!   for a web page to draw. A calculation can take seconds, so a page
//!   runs it in a web worker (`js/orbitals-worker.js`).
//! - A [`Relaxation`] minimises the energy of a molecule from SMILES: the
//!   Universal Force Field, with the electrostatic term of its
//!   [`Electrostatics`]. It
//!   takes steps in groups and returns the positions of the atoms after
//!   each group, so that a web page can show the minimisation as it runs.
//!   A minimisation can take seconds, so a page runs it in a web worker
//!   (`js/relax-worker.js`). [`Relaxation::export`] writes the current
//!   positions as an SDF record or an XYZ frame.
//!
//! The page in `demo/` uses all of them except [`shape()`] and
//! [`reaction_search()`].
//!
//! # The module's interface
//!
//! The module does not use `wasm-bindgen` and imports nothing from the
//! host. It exports twenty-five functions and its memory. Strings are passed as
//! UTF-8 bytes in that memory. `js/mini-mol.js` wraps these functions, so
//! this section is only for callers that do not use the wrapper.
//!
//! - `mm_alloc(len) -> ptr`: allocates `len` bytes for the caller to fill.
//! - `mm_free(ptr, len)`: frees `len` bytes at `ptr`. The memory must come
//!   from `mm_alloc`, or be the result of another function.
//! - `mm_describe(ptr, len) -> ptr`: reads `len` bytes of SMILES or of a
//!   Molfile at `ptr` and returns the report. The result is the length of the report in
//!   bytes as a 4-byte little-endian integer, followed by that many bytes
//!   of JSON. The caller must free all `4 + length` bytes of the result,
//!   and its own input.
//! - `mm_molfile(ptr, len) -> ptr`: the same as `mm_describe`. Returns the
//!   report of [`molfile()`].
//! - `mm_shape(ptr, len) -> ptr`: the same as `mm_describe`, for `len`
//!   bytes of CIF. Returns the report of [`shape()`].
//! - `mm_find(pattern_ptr, pattern_len, ptr, len, flags) -> ptr`: the same
//!   as `mm_describe`, for a SMARTS pattern and a SMILES string. Bit 0 of
//!   `flags` lists every map, and bit 1 tests stereo. Returns the report
//!   of [`find()`]. The caller frees both inputs.
//! - `mm_standardise(ptr, len) -> ptr`: the same as `mm_describe`. Returns
//!   the report of [`standardise()`].
//! - `mm_reagent(ptr, len) -> ptr`: the same as `mm_describe`. Returns the
//!   report of [`reagent()`].
//! - `mm_fragments(ptr, len) -> ptr`: the same as `mm_describe`. Returns
//!   the report of [`fragments()`].
//! - `mm_r_groups(core_ptr, core_len, ptr, len, flags) -> ptr`: the same
//!   as `mm_describe`, for the SMILES of the core and the SMILES of the
//!   molecules, one on each line. Bit 0 of `flags` is the
//!   `only_at_labels` argument. Returns the report of [`r_groups()`]. The
//!   caller frees both inputs.
//! - `mm_fingerprint(ptr, len, kind) -> ptr`: the same as `mm_describe`,
//!   with the code of a [`Kind`](mm_fingerprint::Kind): its index in
//!   `Kind::ALL`, from 0 for `morgan` to 5 for `paths`. Returns the report
//!   of [`fingerprint()`].
//! - `mm_similarity(first_ptr, first_len, ptr, len) -> ptr`: the same as
//!   `mm_describe`, for two SMILES strings. Returns the report of
//!   [`similarity()`]. The caller frees both inputs.
//! - `mm_route(target_ptr, target_len, start_ptr, start_len, ptr, len,
//!   max_depth, small, flags) -> ptr`: the same as `mm_describe`, for the
//!   SMILES of the target, of the molecule to start from and of the stock,
//!   with the largest depth of a route and the number of heavy atoms of a
//!   small molecule. Bit 0 of `flags` draws the reagents as structures.
//!   Returns the report of [`route()`]. The caller frees all three inputs.
//! - `mm_predict(first_ptr, first_len, ptr, len, conditions_ptr,
//!   conditions_len, min_share) -> ptr`: the same as `mm_describe`, for
//!   the SMILES of the molecules and of the reagents, the names of the
//!   conditions (`heat`, `light`, `ignition`) one on each line, and the
//!   smallest share as an `f64`. A line of the conditions can also be
//!   `solvent` and then the name or the SMILES of a solvent. Returns the report of [`prediction()`].
//!   The caller frees all three inputs.
//! - `mm_course(first_ptr, first_len, ptr, len, conditions_ptr,
//!   conditions_len, max_rounds) -> ptr`: the same as `mm_predict`, with
//!   an optional amount before each SMILES of the molecules (`2:Cl`) and
//!   the largest number of rounds as a `u32`. Returns the report of
//!   [`flask_course()`]. The caller frees all three inputs.
//! - `mm_relax_start(ptr, len, tolerance, electrostatics) -> ptr`: the
//!   same as `mm_describe`, with a [`Tolerance`] in kcal/mol/Å as an `f64`
//!   and the code of an [`Electrostatics`]: 0 for none, 1 for vacuum and 2
//!   for screened. Starts a [`Relaxation`] and returns its first report,
//!   with a `handle` member for the other functions. The handle is never
//!   0.
//! - `mm_relax_step(handle, steps) -> ptr`: takes up to `steps` steps of
//!   the relaxation and returns `{"ok":true,"frame":...}`. The result has
//!   the same layout as the result of `mm_describe`.
//! - `mm_relax_set_tolerance(handle, tolerance) -> ptr`: changes the
//!   tolerance of the relaxation and returns `{"ok":true,"frame":...}`.
//! - `mm_relax_export(handle, format) -> ptr`: returns the current
//!   positions of the relaxation as `{"ok":true,"text":...}`: an SDF
//!   record for the format 0, an XYZ frame for 1.
//! - `mm_relax_free(handle)`: ends the relaxation and frees its memory.
//!   A handle that is not in use is ignored.
//! - `mm_qm_start(ptr, len, basis, multiplicity, correlation, method) -> ptr`: the
//!   same as `mm_describe`, with the code of a basis set (0 for STO-3G to 5
//!   for cc-pVTZ), the spin multiplicity (0 for the lowest), the
//!   correlation method (0 for none, 1 for MP2, 3 for CCSD and 5 for
//!   CCSD(T) with the frozen core, and 2, 4 and 6 for the same methods
//!   with all electrons) and
//!   the method (0 for the restricted method for a singlet and the
//!   unrestricted method for every other multiplicity, 1 for the
//!   unrestricted method for every multiplicity). Runs a
//!   [`Calculation`] and returns its report, with a `handle` member for
//!   the other functions. The handle is never 0.
//! - `mm_qm_surface(handle, field, spin, level, spacing) -> ptr`: returns
//!   the surfaces of the field with the code `field` (−1 for the density,
//!   −2 for the density with the electrostatic potential at each vertex,
//!   −3 for the spin density, the index of an orbital for 0 or more) at
//!   `level`, on a lattice with `spacing` Å between its points. `spin` is
//!   0 for an alpha orbital and 1 for a beta orbital. `level` and
//!   `spacing` are `f64`. The result has the same layout as the result of
//!   `mm_describe`.
//! - `mm_qm_free(handle)`: ends the calculation and frees its memory. A
//!   handle that is not in use is ignored.
//!
//! To build the module, run `crates/wasm/build.sh`. The script puts the
//! module in the same directory as the JavaScript.

mod course;
mod files;
mod find;
mod fingerprint;
mod fragment;
mod json;
mod orbitals;
mod predict;
mod reagent;
mod relax;
mod report;
mod route;
mod rxn;
mod scheme;
mod sequence;
mod shape;
mod standardise;

use std::cell::RefCell;
use std::thread::LocalKey;

pub use course::flask_course;
pub use files::molfile;
pub use find::{MAX_MATCHES, find};
pub use fingerprint::{fingerprint, similarity};
pub use fragment::{fragments, r_groups};
pub use json::Json;
pub use orbitals::{
    Calculation, Field, MAX_FUNCTIONS, MIN_SPACING, Shading, basis_from_code,
    correlation_from_code, method_from_code,
};
pub use predict::{MAX_PREDICTIONS, prediction};
pub use reagent::reagent;
pub use relax::{Electrostatics, Export, InvalidTolerance, Relaxation, Tolerance};
pub use report::describe;
pub use route::{MAX_ROUTES, RouteRequest, route};
pub use rxn::{MAX_OUTCOMES, reaction_search, transform};
pub use shape::shape;
pub use standardise::{MAX_TAUTOMERS, standardise};

thread_local! {
    /// The relaxations in progress. The handle of a relaxation is its index
    /// plus one. A freed relaxation leaves `None` in its slot. The next
    /// relaxation that starts uses the first such slot.
    static RELAXATIONS: RefCell<Vec<Option<Relaxation>>> = const { RefCell::new(Vec::new()) };

    /// The calculations of orbitals in use, with handles as for
    /// `RELAXATIONS`.
    static CALCULATIONS: RefCell<Vec<Option<Calculation>>> = const { RefCell::new(Vec::new()) };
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
/// `len` bytes, or a result that another function of this module
/// returned, with `len` equal to the full size of the result. The memory
/// must not already be freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_free(ptr: *mut u8, len: usize) {
    // SAFETY: the caller guarantees that this is a boxed slice of `len` bytes
    // that `leak` released.
    drop(unsafe { Box::from_raw(std::ptr::slice_from_raw_parts_mut(ptr, len)) });
}

/// Calls [`describe()`] on the SMILES or the Molfile in the `len` bytes at
/// `ptr`. The result is the length of the report in bytes as a
/// little-endian `u32`, followed by that many bytes of JSON. Free the
/// result with [`mm_free`].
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

/// Calls [`fingerprint()`] on the SMILES in the `len` bytes at `ptr`, with
/// the kind whose index in `Kind::ALL` is `kind`. A code that is too large
/// gives a report with `ok` false. The result has the same layout as the
/// result of [`mm_describe`]. Free the result with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_fingerprint(ptr: *const u8, len: usize, kind: u32) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    let report = match fingerprint::kind_of(kind) {
        Some(kind) => fingerprint(&String::from_utf8_lossy(input), kind),
        None => failure(None, &format!("{kind} is not the code of a kind")),
    };
    leak(result(&report))
}

/// Calls [`similarity()`] with the SMILES in the `first_len` bytes at
/// `first_ptr` and the SMILES in the `len` bytes at `ptr`. The result has
/// the same layout as the result of [`mm_describe`]. Free the result with
/// [`mm_free`].
///
/// # Safety
///
/// `first_ptr` must point to `first_len` bytes that can be read, and `ptr`
/// to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_similarity(
    first_ptr: *const u8,
    first_len: usize,
    ptr: *const u8,
    len: usize,
) -> *mut u8 {
    // SAFETY: the caller guarantees `first_len` readable bytes at
    // `first_ptr` and `len` readable bytes at `ptr`.
    let (first, second) = unsafe {
        (
            std::slice::from_raw_parts(first_ptr, first_len),
            std::slice::from_raw_parts(ptr, len),
        )
    };
    let report = similarity(
        &String::from_utf8_lossy(first),
        &String::from_utf8_lossy(second),
    );
    leak(result(&report))
}

/// Calls [`find()`] with the SMARTS in the `pattern_len` bytes at
/// `pattern_ptr` and the SMILES in the `len` bytes at `ptr`. Bit 0 of
/// `flags` is the `all` argument and bit 1 the `stereo` argument. The
/// result has the same layout as the result of [`mm_describe`]. Free the
/// result with [`mm_free`].
///
/// # Safety
///
/// `pattern_ptr` must point to `pattern_len` bytes that can be read, and
/// `ptr` to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_find(
    pattern_ptr: *const u8,
    pattern_len: usize,
    ptr: *const u8,
    len: usize,
    flags: u32,
) -> *mut u8 {
    // SAFETY: the caller guarantees `pattern_len` readable bytes at
    // `pattern_ptr` and `len` readable bytes at `ptr`.
    let (pattern, input) = unsafe {
        (
            std::slice::from_raw_parts(pattern_ptr, pattern_len),
            std::slice::from_raw_parts(ptr, len),
        )
    };
    let report = find(
        &String::from_utf8_lossy(pattern),
        &String::from_utf8_lossy(input),
        flags & 1 != 0,
        flags & 2 != 0,
    );
    leak(result(&report))
}

/// Calls [`transform()`] with the reaction SMARTS in the `pattern_len`
/// bytes at `pattern_ptr` and the reactants in the `len` bytes at `ptr`.
/// The result has the same layout as the result of [`mm_describe`]. Free
/// the result with [`mm_free`].
///
/// # Safety
///
/// `pattern_ptr` must point to `pattern_len` bytes that can be read, and
/// `ptr` to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_transform(
    pattern_ptr: *const u8,
    pattern_len: usize,
    ptr: *const u8,
    len: usize,
) -> *mut u8 {
    // SAFETY: the caller guarantees `pattern_len` readable bytes at
    // `pattern_ptr` and `len` readable bytes at `ptr`.
    let (pattern, input) = unsafe {
        (
            std::slice::from_raw_parts(pattern_ptr, pattern_len),
            std::slice::from_raw_parts(ptr, len),
        )
    };
    let report = transform(
        &String::from_utf8_lossy(pattern),
        &String::from_utf8_lossy(input),
    );
    leak(result(&report))
}

/// Calls [`reaction_search()`] with the reaction SMARTS in the
/// `pattern_len` bytes at `pattern_ptr` and the reaction SMILES in the
/// `len` bytes at `ptr`. The result has the same layout as the result of
/// [`mm_describe`]. Free the result with [`mm_free`].
///
/// # Safety
///
/// `pattern_ptr` must point to `pattern_len` bytes that can be read, and
/// `ptr` to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_reaction_search(
    pattern_ptr: *const u8,
    pattern_len: usize,
    ptr: *const u8,
    len: usize,
) -> *mut u8 {
    // SAFETY: the caller guarantees `pattern_len` readable bytes at
    // `pattern_ptr` and `len` readable bytes at `ptr`.
    let (pattern, input) = unsafe {
        (
            std::slice::from_raw_parts(pattern_ptr, pattern_len),
            std::slice::from_raw_parts(ptr, len),
        )
    };
    let report = reaction_search(
        &String::from_utf8_lossy(pattern),
        &String::from_utf8_lossy(input),
    );
    leak(result(&report))
}

/// Calls [`prediction()`] with the SMILES of the molecules in the
/// `first_len` bytes at `first_ptr`, the SMILES of the reagents in the
/// `len` bytes at `ptr`, the names of the conditions in the
/// `conditions_len` bytes at `conditions_ptr`, one on each line, and the
/// smallest share `min_share`. If `min_share` is not from 0 to 1, or a
/// line is not the name of a condition, `ok` is `false` with an `error`.
/// The result has the same layout as the result of [`mm_describe`]. Free
/// the result with [`mm_free`].
///
/// # Safety
///
/// `first_ptr` must point to `first_len` bytes that can be read, `ptr` to
/// `len` bytes that can be read, and `conditions_ptr` to `conditions_len`
/// bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_predict(
    first_ptr: *const u8,
    first_len: usize,
    ptr: *const u8,
    len: usize,
    conditions_ptr: *const u8,
    conditions_len: usize,
    min_share: f64,
) -> *mut u8 {
    // SAFETY: the caller guarantees `first_len` readable bytes at
    // `first_ptr`, `len` readable bytes at `ptr` and `conditions_len`
    // readable bytes at `conditions_ptr`.
    let (molecules, reagents, conditions) = unsafe {
        (
            std::slice::from_raw_parts(first_ptr, first_len),
            std::slice::from_raw_parts(ptr, len),
            std::slice::from_raw_parts(conditions_ptr, conditions_len),
        )
    };
    let report = match (
        condition_lines(conditions),
        mm_predict::Share::new(min_share),
    ) {
        (Err(error), _) => failure(None, &error),
        (Ok(_), None) => failure(None, "the smallest share must be from 0 to 1"),
        (Ok((conditions, solvent)), Some(min_share)) => prediction(
            &String::from_utf8_lossy(molecules),
            &String::from_utf8_lossy(reagents),
            &conditions,
            solvent,
            min_share,
        ),
    };
    leak(result(&report))
}

/// Returns the conditions and the solvent of `text`. Each line is the
/// name of a condition, or `solvent` and then the name or the SMILES of a
/// solvent. A molecule that is not a solvent of the table of
/// [`mm_react::Solvent`] gives no solvent. If two lines state a solvent,
/// the last one counts.
///
/// # Errors
///
/// Returns a message if a line is not the name of a condition, or if the
/// text after `solvent` is not the name of a solvent and is not SMILES.
fn condition_lines(
    text: &[u8],
) -> Result<(Vec<mm_predict::Condition>, Option<mm_react::Solvent>), String> {
    let text = String::from_utf8_lossy(text);
    let lines = || text.lines().map(str::trim).filter(|line| !line.is_empty());
    /// Returns the text after `solvent` in `line`, if the line states a
    /// solvent.
    fn stated(line: &str) -> Option<&str> {
        line.strip_prefix("solvent ").map(str::trim)
    }
    let conditions = lines()
        .filter(|line| stated(line).is_none())
        .map(|line| {
            line.parse()
                .map_err(|error: mm_predict::UnknownCondition| error.to_string())
        })
        .collect::<Result<Vec<_>, String>>()?;
    let solvent = lines()
        .filter_map(stated)
        .next_back()
        .map(|input| {
            mm_react::Solvent::named(input).map_or_else(
                || {
                    mm_parse::smiles::molecule(input)
                        .map(|molecule| mm_react::Solvent::of(&molecule))
                        .map_err(|_| {
                            format!("{input:?} is not the name of a solvent and is not SMILES")
                        })
                },
                |solvent| Ok(Some(solvent)),
            )
        })
        .transpose()?
        .flatten();
    Ok((conditions, solvent))
}

/// Calls [`flask_course()`] with the molecules in the `first_len` bytes at
/// `first_ptr`, one on each line with an optional amount, the SMILES of
/// the reagents in the `len` bytes at `ptr`, the names of the conditions
/// in the `conditions_len` bytes at `conditions_ptr`, one on each line,
/// and the largest number of rounds `max_rounds`. If a line is not the
/// name of a condition, `ok` is `false` with an `error`. The result has
/// the same layout as the result of [`mm_describe`]. Free the result with
/// [`mm_free`].
///
/// # Safety
///
/// `first_ptr` must point to `first_len` bytes that can be read, `ptr` to
/// `len` bytes that can be read, and `conditions_ptr` to `conditions_len`
/// bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_course(
    first_ptr: *const u8,
    first_len: usize,
    ptr: *const u8,
    len: usize,
    conditions_ptr: *const u8,
    conditions_len: usize,
    max_rounds: u32,
) -> *mut u8 {
    // SAFETY: the caller guarantees `first_len` readable bytes at
    // `first_ptr`, `len` readable bytes at `ptr` and `conditions_len`
    // readable bytes at `conditions_ptr`.
    let (molecules, reagents, conditions) = unsafe {
        (
            std::slice::from_raw_parts(first_ptr, first_len),
            std::slice::from_raw_parts(ptr, len),
            std::slice::from_raw_parts(conditions_ptr, conditions_len),
        )
    };
    let report = match condition_lines(conditions) {
        Err(error) => failure(None, &error),
        Ok((conditions, solvent)) => flask_course(
            &String::from_utf8_lossy(molecules),
            &String::from_utf8_lossy(reagents),
            &conditions,
            solvent,
            usize::try_from(max_rounds).unwrap_or(usize::MAX),
        ),
    };
    leak(result(&report))
}

/// Calls [`standardise()`] on the SMILES in the `len` bytes at `ptr`. The
/// result has the same layout as the result of [`mm_describe`]. Free the
/// result with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_standardise(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&standardise(&String::from_utf8_lossy(input))))
}

/// Calls [`fragments()`] on the SMILES in the `len` bytes at `ptr`. The
/// result has the same layout as the result of [`mm_describe`]. Free the
/// result with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_fragments(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&fragments(&String::from_utf8_lossy(input))))
}

/// Calls [`r_groups()`] with the SMILES of the core in the `core_len`
/// bytes at `core_ptr` and the SMILES of the molecules in the `len` bytes
/// at `ptr`. Bit 0 of `flags` is the `only_at_labels` argument. The
/// result has the same layout as the result of [`mm_describe`]. Free the
/// result with [`mm_free`].
///
/// # Safety
///
/// `core_ptr` must point to `core_len` bytes that can be read, and `ptr`
/// to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_r_groups(
    core_ptr: *const u8,
    core_len: usize,
    ptr: *const u8,
    len: usize,
    flags: u32,
) -> *mut u8 {
    // SAFETY: the caller guarantees `core_len` readable bytes at
    // `core_ptr` and `len` readable bytes at `ptr`.
    let (core, input) = unsafe {
        (
            std::slice::from_raw_parts(core_ptr, core_len),
            std::slice::from_raw_parts(ptr, len),
        )
    };
    let report = r_groups(
        &String::from_utf8_lossy(core),
        &String::from_utf8_lossy(input),
        flags & 1 != 0,
    );
    leak(result(&report))
}

/// Calls [`reagent()`] on the SMILES in the `len` bytes at `ptr`. The
/// result has the same layout as the result of [`mm_describe`]. Free the
/// result with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_reagent(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&reagent(&String::from_utf8_lossy(input))))
}

/// Calls [`route()`] with the SMILES of the target in the `target_len`
/// bytes at `target_ptr`, the SMILES of the molecule to start from in the
/// `start_len` bytes at `start_ptr`, and the SMILES of the stock in the
/// `len` bytes at `ptr`. Bit 0 of `flags` draws the reagents as
/// structures. The result has the same layout as the result of
/// [`mm_describe`]. Free the result with [`mm_free`].
///
/// # Safety
///
/// Each pointer must point to the given number of bytes that can be read.
// The C interface passes each string as a pointer and a length, so the
// function has more arguments than the lint allows.
#[allow(clippy::too_many_arguments)]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_route(
    target_ptr: *const u8,
    target_len: usize,
    start_ptr: *const u8,
    start_len: usize,
    ptr: *const u8,
    len: usize,
    max_depth: u32,
    small: u32,
    flags: u32,
) -> *mut u8 {
    // SAFETY: the caller guarantees `target_len` readable bytes at
    // `target_ptr`, `start_len` readable bytes at `start_ptr` and `len`
    // readable bytes at `ptr`.
    let (target, start, stock) = unsafe {
        (
            std::slice::from_raw_parts(target_ptr, target_len),
            std::slice::from_raw_parts(start_ptr, start_len),
            std::slice::from_raw_parts(ptr, len),
        )
    };
    let (target, start, stock) = (
        String::from_utf8_lossy(target),
        String::from_utf8_lossy(start),
        String::from_utf8_lossy(stock),
    );
    let report = route(&RouteRequest {
        target: &target,
        start: &start,
        stock: &stock,
        max_depth: max_depth as usize,
        small: small as usize,
        draw_reagents: flags & 1 != 0,
    });
    leak(result(&report))
}

/// Calls [`Relaxation::start`] on the SMILES in the `len` bytes at `ptr`,
/// with a tolerance of `tolerance` kcal/mol/Å and the electrostatic term
/// with the code `electrostatics` ([`Electrostatics::from_code`]). If the
/// relaxation starts, the report has a `handle` member for
/// [`mm_relax_step`], [`mm_relax_set_tolerance`] and [`mm_relax_free`]. If
/// `tolerance` is not a valid [`Tolerance`], or `electrostatics` is not a
/// code, `ok` is `false` and `error` has a `message`. The
/// result has the same layout as the result of [`mm_describe`]. Free the
/// result with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_relax_start(
    ptr: *const u8,
    len: usize,
    tolerance: f64,
    electrostatics: u32,
) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    let input = String::from_utf8_lossy(input);
    let fail = |message: &str| failure(Some(input.trim()), message);
    let started = Tolerance::new(tolerance)
        .map_err(|e| fail(&e.to_string()))
        .and_then(|tolerance| {
            Electrostatics::from_code(electrostatics)
                .ok_or_else(|| {
                    fail("the electrostatics must be 0 (none), 1 (vacuum) or 2 (screened)")
                })
                .map(|electrostatics| (tolerance, electrostatics))
        })
        .and_then(|(tolerance, electrostatics)| {
            Relaxation::start(&input, tolerance, electrostatics)
        });
    let report = match started {
        Ok((relaxation, mut report)) => {
            report.push("handle", store(&RELAXATIONS, relaxation));
            report
        }
        Err(error) => error,
    };
    leak(result(&report))
}

/// Changes the tolerance of the relaxation with handle `handle` to
/// `tolerance` kcal/mol/Å. The report is `{"ok":true,"frame":...}`, with
/// the state for the new tolerance. `ok` is `false` if no relaxation has
/// the handle or `tolerance` is not a valid [`Tolerance`]. The result has
/// the same layout as the result of [`mm_describe`]. Free the result with
/// [`mm_free`].
#[unsafe(no_mangle)]
pub extern "C" fn mm_relax_set_tolerance(handle: u32, tolerance: f64) -> *mut u8 {
    let report = match Tolerance::new(tolerance) {
        Err(e) => failure(None, &e.to_string()),
        Ok(tolerance) => with_relaxation(handle, |relaxation| {
            relaxation.set_tolerance(tolerance);
            relaxation.frame()
        }),
    };
    leak(result(&report))
}

/// Takes up to `steps` steps of the relaxation with handle `handle`. The
/// report is `{"ok":true,"frame":...}`, or `ok` is `false` if no
/// relaxation has the handle. The result has the same layout as the
/// result of [`mm_describe`]. Free the result with [`mm_free`].
#[unsafe(no_mangle)]
pub extern "C" fn mm_relax_step(handle: u32, steps: u32) -> *mut u8 {
    let report = with_relaxation(handle, |relaxation| relaxation.step(steps as usize));
    leak(result(&report))
}

/// Calls `act` on the relaxation with handle `handle`, and returns
/// `{"ok":true,"frame":...}` with the frame that `act` returns. If no
/// relaxation has the handle, returns a report with `ok` set to `false`.
fn with_relaxation(handle: u32, act: impl FnOnce(&mut Relaxation) -> Json) -> Json {
    let frame = RELAXATIONS.with_borrow_mut(|relaxations| {
        let relaxation = slot(relaxations, handle)?.as_mut()?;
        Some(act(relaxation))
    });
    match frame {
        Some(frame) => Json::object([("ok", true.into()), ("frame", frame)]),
        None => failure(None, &format!("no relaxation has the handle {handle}")),
    }
}

/// Returns a report with `ok` set to `false` and an `error` with only a
/// `message`. The report has an `input` member if `input` is given.
fn failure(input: Option<&str>, message: &str) -> Json {
    let mut report = Json::object([("ok", false.into())]);
    if let Some(input) = input {
        report.push("input", input);
    }
    report.push("error", Json::object([("message", message.into())]));
    report
}

/// Returns the current positions of the relaxation with handle `handle`
/// as a file: an SDF record if `format` is 0, an XYZ frame if it is 1.
/// The report is `{"ok":true,"text":...}`, or `ok` is `false` with an
/// `error` if no relaxation has the handle, the format is not 0 or 1, or
/// the positions cannot be written. The result has the same layout as the
/// result of [`mm_describe`]. Free the result with [`mm_free`].
#[unsafe(no_mangle)]
pub extern "C" fn mm_relax_export(handle: u32, format: u32) -> *mut u8 {
    let format = match format {
        0 => Some(Export::Sdf),
        1 => Some(Export::Xyz),
        _ => None,
    };
    let report = match format {
        None => failure(None, "the format must be 0 (SDF) or 1 (XYZ)"),
        Some(format) => {
            let exported = RELAXATIONS.with_borrow(|relaxations| {
                let index = usize::try_from(handle).ok()?.checked_sub(1)?;
                let relaxation = relaxations.get(index)?.as_ref()?;
                Some(relaxation.export(format))
            });
            match exported {
                None => failure(None, &format!("no relaxation has the handle {handle}")),
                Some(Err(message)) => failure(None, &message),
                Some(Ok(text)) => Json::object([("ok", true.into()), ("text", text.into())]),
            }
        }
    };
    leak(result(&report))
}

/// Calls [`molfile()`] on the SMILES in the `len` bytes at `ptr`. The result
/// has the same layout as the result of [`mm_describe`]. Free the result
/// with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_molfile(ptr: *const u8, len: usize) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    leak(result(&molfile(&String::from_utf8_lossy(input))))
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

/// Calls [`Calculation::start`] on the SMILES in the `len` bytes at
/// `ptr`, in the basis set with the code `basis`
/// ([`basis_from_code`]), with the spin multiplicity `multiplicity`, or
/// the lowest multiplicity for 0, with the correlation method with the code
/// `correlation` ([`correlation_from_code`]) and with the method choice with
/// the code
/// `method` ([`method_from_code`]). If the calculation succeeds, the report
/// has a `handle` member for [`mm_qm_surface`] and [`mm_qm_free`]. If
/// `basis`, `correlation` or `method` is not a code, `ok` is `false` and `error`
/// has a `message`. The result
/// has the same layout as the result of [`mm_describe`]. Free the result
/// with [`mm_free`].
///
/// # Safety
///
/// `ptr` must point to `len` bytes that can be read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn mm_qm_start(
    ptr: *const u8,
    len: usize,
    basis: u32,
    multiplicity: u32,
    correlation: u32,
    method: u32,
) -> *mut u8 {
    // SAFETY: the caller guarantees `len` readable bytes at `ptr`.
    let input = unsafe { std::slice::from_raw_parts(ptr, len) };
    let input = String::from_utf8_lossy(input);
    let report = basis_from_code(basis)
        .ok_or_else(|| {
            failure(
                Some(input.trim()),
                "the basis set must be 0 (STO-3G), 1 (6-31G), 2 (6-31G*), 3 (cc-pVDZ), \
                 4 (def2-TZVP) or 5 (cc-pVTZ)",
            )
        })
        .and_then(|basis| {
            let correlation = correlation_from_code(correlation).ok_or_else(|| {
                failure(
                    Some(input.trim()),
                    "the correlation method must be 0 (none), 1 or 2 (MP2), 3 or 4 (CCSD), or \
                     5 or 6 (CCSD(T)): the first with the frozen core, the second with all \
                     electrons",
                )
            })?;
            let method = method_from_code(method).ok_or_else(|| {
                failure(
                    Some(input.trim()),
                    "the method must be 0 (restricted for a singlet) or 1 (unrestricted)",
                )
            })?;
            let options = mm_qm::HfOptions {
                basis: basis.into(),
                method,
                correlation,
                ..mm_qm::HfOptions::default()
            };
            Calculation::start(&input, mm_qm::Multiplicity::new(multiplicity), options)
        })
        .map(|(calculation, mut report)| {
            report.push("handle", store(&CALCULATIONS, calculation));
            report
        });
    leak(result(&report.unwrap_or_else(|error| error)))
}

/// Calls [`Calculation::surface`] on the calculation with handle
/// `handle`, for the field with the codes `field` and `spin`
/// ([`Field::from_code`]), the level `level` and the spacing `spacing` Å. The report is the JSON
/// of `Calculation::surface`, or `ok` is `false` with an `error` if no
/// calculation has the handle or a value is not valid. The result has the
/// same layout as the result of [`mm_describe`]. Free the result with
/// [`mm_free`].
#[unsafe(no_mangle)]
pub extern "C" fn mm_qm_surface(
    handle: u32,
    field: i32,
    spin: u32,
    level: f64,
    spacing: f64,
) -> *mut u8 {
    let surface = CALCULATIONS.with_borrow_mut(|calculations| {
        let calculation = slot(calculations, handle)
            .and_then(|slot| slot.as_ref())
            .ok_or_else(|| format!("no calculation has the handle {handle}"))?;
        let field = Field::from_code(field, spin)
            .ok_or_else(|| format!("{field} and spin {spin} are not the codes of a field"))?;
        calculation.surface(field, level, spacing)
    });
    let report = surface.unwrap_or_else(|message| failure(None, &message));
    leak(result(&report))
}

/// Ends the calculation with handle `handle` and frees its memory. Does
/// nothing if no calculation has the handle.
#[unsafe(no_mangle)]
pub extern "C" fn mm_qm_free(handle: u32) {
    CALCULATIONS.with_borrow_mut(|calculations| {
        if let Some(slot) = slot(calculations, handle) {
            *slot = None;
        }
    });
}

/// Stores `item` in the first free slot of `table` and returns its
/// handle: the index of the slot plus one.
fn store<T>(table: &'static LocalKey<RefCell<Vec<Option<T>>>>, item: T) -> u32 {
    table.with_borrow_mut(|items| {
        let index = match items.iter().position(Option::is_none) {
            Some(free) => {
                items[free] = Some(item);
                free
            }
            None => {
                items.push(Some(item));
                items.len() - 1
            }
        };
        u32::try_from(index + 1).expect("fewer than 4 billion items")
    })
}

/// Returns the slot with handle `handle`, or `None` if the handle is 0 or
/// past the end.
fn slot<T>(items: &mut [Option<T>], handle: u32) -> Option<&mut Option<T>> {
    let index = usize::try_from(handle).ok()?.checked_sub(1)?;
    items.get_mut(index)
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
    use mm_fingerprint::Kind;

    use super::*;

    #[test]
    fn mm_describe_returns_the_length_then_the_json_bytes() {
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
    fn mm_shape_returns_the_same_json_as_shape() {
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
    fn mm_predict_returns_the_same_json_as_prediction() {
        let (molecules, reagents) = ("CCOC(=O)CCC(C)=O", "[BH4-].[Na+]");
        let call = |conditions: &str| unsafe {
            read(mm_predict(
                molecules.as_ptr(),
                molecules.len(),
                reagents.as_ptr(),
                reagents.len(),
                conditions.as_ptr(),
                conditions.len(),
                0.01,
            ))
        };
        let share = mm_predict::Share::new(0.01).unwrap();
        let report = call("");
        assert_eq!(
            report,
            prediction(molecules, reagents, &[], None, share).to_string()
        );
        assert!(report.contains(r#""rule":"carbonyl reduction""#));
        let heated = [mm_predict::Condition::Heat];
        assert_eq!(
            call("heat\n"),
            prediction(molecules, reagents, &heated, None, share).to_string()
        );
        assert!(call("cold").contains(r#""ok":false"#));
        let ethanol = mm_react::Solvent::named("ethanol");
        let in_ethanol = prediction(molecules, reagents, &heated, ethanol, share).to_string();
        assert!(
            in_ethanol.contains(r#""solvent":"ethanol""#),
            "{in_ethanol}"
        );
        assert_eq!(call("heat\nsolvent EtOH\n"), in_ethanol);
        assert_eq!(call("solvent CCO\nheat"), in_ethanol);
        // A molecule that is not in the table of solvents gives no solvent.
        assert!(call("solvent CCCCO").contains(r#""solvent":null"#));
        assert!(call("solvent brine").contains(r#""ok":false"#));
    }

    #[test]
    fn mm_course_returns_the_same_json_as_flask_course() {
        let (molecules, reagents) = ("[Zn]\n3:Cl", "");
        let call = |conditions: &str| unsafe {
            read(mm_course(
                molecules.as_ptr(),
                molecules.len(),
                reagents.as_ptr(),
                reagents.len(),
                conditions.as_ptr(),
                conditions.len(),
                8,
            ))
        };
        assert_eq!(
            call(""),
            flask_course(molecules, reagents, &[], None, 8).to_string()
        );
        assert!(call("cold").contains(r#""ok":false"#));
    }

    #[test]
    fn a_relaxation_runs_through_its_handle_until_it_is_freed() {
        let input = "CCO";
        let start = unsafe { read(mm_relax_start(input.as_ptr(), input.len(), 0.01, 2)) };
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
    fn a_calculation_makes_surfaces_through_its_handle_until_it_is_freed() {
        let input = "O";
        let start = unsafe { read(mm_qm_start(input.as_ptr(), input.len(), 0, 0, 0, 0)) };
        let handle: u32 = start
            .rsplit_once(r#""handle":"#)
            .and_then(|(_, rest)| rest.trim_end_matches('}').parse().ok())
            .unwrap_or_else(|| panic!("{start}"));
        assert_ne!(handle, 0);

        let density = unsafe { read(mm_qm_surface(handle, -1, 0, 0.002, 0.4)) };
        assert!(
            density.starts_with(r#"{"ok":true,"field":"density","#),
            "{density}"
        );
        let orbital = unsafe { read(mm_qm_surface(handle, 4, 0, 0.05, 0.4)) };
        assert!(orbital.contains(r#""orbital":4,"#), "{orbital}");
        let bad = unsafe { read(mm_qm_surface(handle, -4, 0, 0.05, 0.4)) };
        assert!(bad.starts_with(r#"{"ok":false"#), "{bad}");

        mm_qm_free(handle);
        let gone = unsafe { read(mm_qm_surface(handle, -1, 0, 0.002, 0.4)) };
        assert!(gone.contains("no calculation has the handle"), "{gone}");
        let basis = unsafe { read(mm_qm_start(input.as_ptr(), input.len(), 6, 0, 0, 0)) };
        assert!(basis.contains("the basis set must be"), "{basis}");
        let method = unsafe { read(mm_qm_start(input.as_ptr(), input.len(), 0, 0, 0, 2)) };
        assert!(method.contains("the method must be"), "{method}");
    }

    #[test]
    fn a_tolerance_that_is_not_positive_is_an_error_in_the_report() {
        let input = "CCO";
        let start = unsafe { read(mm_relax_start(input.as_ptr(), input.len(), -1.0, 2)) };
        assert!(
            start.starts_with(r#"{"ok":false,"input":"CCO","error":{"message":"the tolerance"#),
            "{start}"
        );
    }

    #[test]
    fn an_electrostatics_code_that_is_not_known_is_an_error_in_the_report() {
        let input = "CCO";
        let start = unsafe { read(mm_relax_start(input.as_ptr(), input.len(), 0.01, 3)) };
        assert!(
            start
                .starts_with(r#"{"ok":false,"input":"CCO","error":{"message":"the electrostatics"#),
            "{start}"
        );
    }

    #[test]
    fn the_tolerance_of_a_relaxation_changes_through_its_handle() {
        let input = "CCO";
        let start = unsafe { read(mm_relax_start(input.as_ptr(), input.len(), 0.01, 2)) };
        let handle: u32 = start
            .rsplit_once(r#""handle":"#)
            .and_then(|(_, rest)| rest.trim_end_matches('}').parse().ok())
            .unwrap_or_else(|| panic!("{start}"));
        // No force in the guess for ethanol is as large as 10⁹ kcal/mol/Å, so the
        // relaxation converges at once with this tolerance.
        let frame = unsafe { read(mm_relax_set_tolerance(handle, 1e9)) };
        assert!(
            frame.contains(r#""tolerance":1000000000,"state":"converged""#),
            "{frame}"
        );
        let bad = unsafe { read(mm_relax_set_tolerance(handle, f64::NAN)) };
        assert!(bad.starts_with(r#"{"ok":false"#), "{bad}");
        mm_relax_free(handle);
    }

    /// Calls `function` with `input` and returns the JSON text of the result.
    fn call(function: unsafe extern "C" fn(*const u8, usize) -> *mut u8, input: &str) -> String {
        unsafe { read(function(input.as_ptr(), input.len())) }
    }

    /// Calls [`mm_find`] with `pattern`, `input` and `flags`.
    fn find_with(pattern: &str, input: &str, flags: u32) -> String {
        unsafe {
            read(mm_find(
                pattern.as_ptr(),
                pattern.len(),
                input.as_ptr(),
                input.len(),
                flags,
            ))
        }
    }

    /// Starts a relaxation of `input` and returns its handle.
    fn start(input: &str) -> u32 {
        let report = unsafe { read(mm_relax_start(input.as_ptr(), input.len(), 0.01, 2)) };
        report
            .rsplit_once(r#""handle":"#)
            .and_then(|(_, rest)| rest.trim_end_matches('}').parse().ok())
            .unwrap_or_else(|| panic!("{report}"))
    }

    #[test]
    fn the_flags_of_a_find_select_maps_and_stereo() {
        assert_eq!(
            find_with("CC", "CCC", 0),
            find("CC", "CCC", false, false).to_string()
        );
        assert_eq!(
            find_with("CC", "CCC", 1),
            find("CC", "CCC", true, false).to_string()
        );
        let (l_alanine, d_alanine) = ("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O");
        assert_eq!(
            find_with(l_alanine, d_alanine, 2),
            find(l_alanine, d_alanine, false, true).to_string()
        );
        assert!(find_with(l_alanine, d_alanine, 2).contains(r#""matches":[]"#));
        assert!(!find_with(l_alanine, d_alanine, 0).contains(r#""matches":[]"#));
    }

    #[test]
    fn each_export_answers_a_molecule_with_a_wildcard_atom() {
        let input = "[1*]c1ccc(cc1)C(=O)N[C@@H](C)*";
        let two =
            |function: unsafe extern "C" fn(*const u8, usize, *const u8, usize) -> *mut u8,
             first: &str| unsafe {
                read(function(
                    first.as_ptr(),
                    first.len(),
                    input.as_ptr(),
                    input.len(),
                ))
            };
        let (water, none) = ("O", "");
        let answers = [
            call(mm_describe, input),
            call(mm_standardise, input),
            call(mm_reagent, input),
            call(mm_fragments, input),
            unsafe {
                read(mm_r_groups(
                    input.as_ptr(),
                    input.len(),
                    input.as_ptr(),
                    input.len(),
                    0,
                ))
            },
            call(mm_molfile, input),
            unsafe { read(mm_fingerprint(input.as_ptr(), input.len(), 0)) },
            find_with("*", input, 0),
            two(mm_similarity, "*c1ccccc1"),
            two(mm_transform, "[C:1](=O)N>>[C:1](=O)O"),
            two(mm_reaction_search, "C(=O)N"),
            unsafe {
                read(mm_predict(
                    input.as_ptr(),
                    input.len(),
                    water.as_ptr(),
                    water.len(),
                    none.as_ptr(),
                    none.len(),
                    0.0,
                ))
            },
            unsafe {
                read(mm_course(
                    input.as_ptr(),
                    input.len(),
                    water.as_ptr(),
                    water.len(),
                    none.as_ptr(),
                    none.len(),
                    3,
                ))
            },
            unsafe {
                read(mm_route(
                    input.as_ptr(),
                    input.len(),
                    none.as_ptr(),
                    none.len(),
                    none.as_ptr(),
                    none.len(),
                    2,
                    6,
                    0,
                ))
            },
            unsafe { read(mm_relax_start(input.as_ptr(), input.len(), 0.01, 2)) },
            unsafe { read(mm_qm_start(input.as_ptr(), input.len(), 0, 1, 0, 0)) },
        ];
        // Each answer is a report or an error report. No export panics.
        for answer in answers {
            assert!(answer.starts_with('{'), "{answer}");
        }
        let report = call(mm_describe, input);
        assert!(report.contains(r#""text":"C9H9NO*2""#));
        // A conformer cannot have a wildcard atom.
        let relax = unsafe { read(mm_relax_start(input.as_ptr(), input.len(), 0.01, 2)) };
        assert!(relax.starts_with(r#"{"ok":false"#), "{relax}");
    }

    #[test]
    fn mm_standardise_returns_the_same_json_as_standardise() {
        let input = "[Na+].[O-]c1ccccn1";
        assert_eq!(call(mm_standardise, input), standardise(input).to_string());
    }

    #[test]
    fn mm_reagent_returns_the_same_json_as_reagent() {
        let input = "[Na+].[BH4-]";
        assert_eq!(call(mm_reagent, input), reagent(input).to_string());
    }

    #[test]
    fn mm_fingerprint_reads_the_code_of_a_kind() {
        let input = "CCO";
        let with_code =
            |code: u32| unsafe { read(mm_fingerprint(input.as_ptr(), input.len(), code)) };
        Kind::ALL.iter().zip(0..).for_each(|(&kind, code)| {
            assert_eq!(
                with_code(code),
                fingerprint::fingerprint(input, kind).to_string()
            );
        });
        // A code that is too large gives an error with the layout of the
        // other errors.
        let code = u32::try_from(Kind::ALL.len()).unwrap();
        assert_eq!(
            with_code(code),
            format!(r#"{{"ok":false,"error":{{"message":"{code} is not the code of a kind"}}}}"#)
        );
    }

    #[test]
    fn the_kinds_of_the_javascript_api_are_in_the_order_of_the_codes() {
        let script = include_str!("../js/mini-mol.js");
        let line = script
            .lines()
            .find(|line| line.starts_with("export const KINDS = "))
            .unwrap();
        let names: Vec<String> = Kind::ALL
            .iter()
            .map(|kind| format!("\"{}\"", kind.name()))
            .collect();
        assert_eq!(
            line,
            format!("export const KINDS = [{}];", names.join(", "))
        );
    }

    #[test]
    fn mm_molfile_returns_the_same_json_as_molfile() {
        let input = "CC(=O)O acetic acid";
        assert_eq!(call(mm_molfile, input), molfile(input).to_string());
    }

    #[test]
    fn a_relaxation_exports_its_positions_through_its_handle() {
        let handle = start("CCO ethanol");
        let sdf = unsafe { read(mm_relax_export(handle, 0)) };
        assert!(sdf.starts_with(r#"{"ok":true,"text":"ethanol\n"#), "{sdf}");
        assert!(sdf.contains("M  END"), "{sdf}");
        let xyz = unsafe { read(mm_relax_export(handle, 1)) };
        assert!(
            xyz.starts_with(r#"{"ok":true,"text":"9\nethanol\n"#),
            "{xyz}"
        );
        let other = unsafe { read(mm_relax_export(handle, 2)) };
        assert!(
            other.contains("the format must be 0 (SDF) or 1 (XYZ)"),
            "{other}"
        );
        mm_relax_free(handle);
        let gone = unsafe { read(mm_relax_export(handle, 0)) };
        assert!(gone.starts_with(r#"{"ok":false"#), "{gone}");
    }

    #[test]
    fn a_new_relaxation_takes_the_handle_of_a_freed_one() {
        let first = start("CCO");
        let second = start("CCC");
        mm_relax_free(first);
        let third = start("CCN");
        assert_eq!(third, first);
        assert_ne!(third, second);
        // The relaxation of the second handle is still there.
        let frame = unsafe { read(mm_relax_step(second, 1)) };
        assert!(frame.starts_with(r#"{"ok":true"#), "{frame}");
        mm_relax_free(second);
        mm_relax_free(third);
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
