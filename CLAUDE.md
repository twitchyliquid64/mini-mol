# mini-mol

## Comments and documentation

All code comments (`//`), doc comments (`///`, `//!`) and other prose in the
code must be written in simple technical English, in the style of ASD-STE100
(Simplified Technical English).

- Use short, declarative sentences. One idea per sentence. Put the subject
  first and the verb next.
- Use the active voice and the present tense.
- Use the standard technical term (chirality, position, implicit hydrogens,
  biconnected component). Use the same word for the same thing every time.
  Do not use a word as a different part of speech for effect (for example,
  "a bond on no ring" means "a bond that is not in a ring").
- Say directly what the code does and why. Do not make the reader decode the
  sentence.
- Doc comments start with what the item is or does ("Returns ...", "The
  identifier of ..."). List failure cases under an `# Errors` heading.
- A comment must agree with the code. If you change the code, change the
  comment.

The following are not allowed:

- Mannered or literary prose: inverted word order ("Written alike, two labels
  are one too many."), elliptical sentences with no verb, riddles, wordplay,
  rhetorical questions, metaphors and personification ("the atom says",
  "the ring knows").
- "Neuralese": compressed, idiosyncratic phrasing that only makes sense to
  its writer, private shorthand, or invented names for things that have a
  standard name.
- Filler and narration ("Note that", "Here we", "Now", "Simply").

Example:

```rust
// Bad:  Turning three of them round is the same view.
// Good: A cyclic rotation of three neighbours gives the same chirality.

// Bad:  A block of one bond is a bond on no ring.
// Good: A component with only one bond is not a ring. Skip it.
```

## Development conventions and hard rules

- Use **Conventional Commits** for the commit message. Prefer one commit
  per unit of work or large step, not one commit for a whole session.
- Commit and push on `main` (no branches or PRs). Push at the end of a
  session or when asked.
- Never run `cargo test --workspace`. The tests of the whole workspace take
  about an hour. CI runs them on each push.
- Run only the tests that the change affects: select them by name or by
  test file (for example `cargo test -p <crate> --test <file> <name>`). Run
  the tests of a whole crate only if the change affects all of it. Tell the
  user which tests you ran.
- Before each commit, run `cargo fmt --all`, then
  `cargo clippy --all-targets --all-features -- -D warnings`, then the
  affected tests. CI uses `--all-features`, so also run the tests of a
  feature that the change affects with that feature.
- Justify any `#[allow(...)]` with a comment.

### Rust coding standards

#### Functional over imperative

- Iterator chains over manual loops. Use `map`, `filter`, `collect`,
  `try_fold`, `flat_map` instead of `for` with mutable accumulators. Use
  `for` only when side effects dominate or control flow makes a chain
  awkward.
- Combinators on `Option`/`Result`: `map`, `and_then`, `ok_or`,
  `unwrap_or_else`, `map_err`, not a `match` that rebuilds the same enum.
- Immutable by default. Use `mut` only when required. If you build a `Vec`
  with `push`, try `.collect()`.
- No index-based iteration. Use `.iter()`, `.enumerate()`, `.zip()`,
  `.windows()`, `.chunks()` instead of `for i in 0..xs.len()`.

#### Idiomaticity

- Use the cheapest reference that works: `&str` over `&String`, `&[T]` over
  `&Vec<T>`, `&Path` over `&PathBuf`, `impl AsRef<Path>` at boundaries.
- `impl IntoIterator<Item = T>` to consume a sequence; `impl Iterator<Item =
  T>` to return one (avoid allocating).
- Make illegal states unrepresentable. Encode invariants in the type system:
  enums for mutually exclusive states (not bool flags plus `Option`s),
  non-empty collections as `(T, Vec<T>)`, parsed types instead of
  strings that were validated and then passed on. If a function cannot be
  called in some state, that state must not typecheck.
- Newtypes for domain values (`struct AtomId(u32)`) over bare primitives.
  Write them by hand. Keep the field `pub(crate)` if only the crate may
  construct a value.
- Implement `Default` only when the default is meaningful.
- For a type with many fields or optional settings, use a builder or an
  options struct with a meaningful `Default`. Follow the existing patterns
  (`MoleculeBuilder`, `PeptideOptions`).
- Cloning discipline: `.clone()` is fine for `Arc`/`Rc` and small Copy-like
  types. If you clone a `String`/`Vec`/`HashMap` to satisfy the borrow
  checker, restructure or borrow instead.
- Captured-identifier formatting: `format!("{path}")` over
  `format!("{}", path)`.
- `Display` is for users and `Debug` is for developers. Do not use one for
  the other.

#### Error handling

- Library and internal crates: create an enum type for errors, either
  crate-wide or for specific operations where a distinct error makes sense.
- Use `Option` for simple cases, such as getters where the value does not
  apply to a valid case or variant.
- `unwrap()`/`panic!` only for broken invariants. Use `unwrap()` in tests
  only; in production code use `expect("why the invariant holds")`. Never use
  them for recoverable conditions.
- Never swallow errors. No `let _ = result;` or `.ok()` discard without a
  comment that justifies it.
- Preserve the source chain. Wrap errors, do not replace them, so they trace
  back through `source()`.
- Validate at the boundary and trust the data inside.

#### Other

- `unsafe` requires a `// SAFETY:` comment that covers every caller
  invariant.
- Testing: test behaviour, not implementation; one concept per test;
  integration tests under `tests/` for cross-crate flows. For
  snapshot-shaped output, use the existing snapshot tests: set `MM_BLESS=1`
  to update the snapshots (see `crates/draw/tests/text_snapshots.rs`).
- Dependencies: prefer std, then crates already in the workspace, then crates
  listed on <https://blessed.rs>. Pin versions in the workspace
  `Cargo.toml`; crate-level `Cargo.toml` files inherit with
  `workspace = true` and never specify their own version.
