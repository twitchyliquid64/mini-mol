//! Draws every molecule of the layout benchmark into one HTML page, each
//! with the faults that [`Quality`] counts. The layouts with the most
//! faults come first.
//!
//! ```text
//! cargo run -p mm-draw --example gallery -- gallery.html
//! ```
//!
//! With `--faulty`, only the layouts with faults are drawn.

use std::fmt::Write as _;

use mm_layout::{Quality, layout};

const BENCHMARK: &str = include_str!("../../layout/tests/data/benchmark.smi");

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let faulty_only = args.iter().any(|a| a == "--faulty");
    args.retain(|a| a != "--faulty");
    let path = args.first().map_or("gallery.html", String::as_str);

    let mut cards: Vec<(Quality, String)> = Vec::new();
    for line in BENCHMARK.lines().map(str::trim) {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (smiles, name) = line.split_once(' ').expect("a SMILES and a name");
        let mol = match mm_parse::smiles::parse(smiles) {
            Ok(parsed) => parsed.into_molecule(),
            Err(e) => {
                eprintln!("{name}: {}", e.kind);
                continue;
            }
        };
        let layout = layout(&mol);
        let quality = Quality::of(&layout);
        if faulty_only && quality.is_clean() {
            continue;
        }
        let mut card = String::new();
        let _ = write!(
            card,
            r#"<figure class="{}"><div class="art">{}</div><figcaption><b>{}</b> <span>{}</span><code>{}</code></figcaption></figure>"#,
            if quality.is_clean() {
                "clean"
            } else {
                "faulty"
            },
            mm_draw::svg(&layout),
            escape(name),
            quality,
            escape(smiles),
        );
        cards.push((quality, card));
    }
    let total = cards.len();
    let clean = cards.iter().filter(|(q, _)| q.is_clean()).count();
    // Put the worst first. The sort is stable, so ties keep the file order.
    cards.sort_by_key(|(q, _)| {
        std::cmp::Reverse(
            q.crossings
                + q.close_atoms
                + q.uneven_bonds
                + q.wrong_geometry
                + q.wrong_chirality
                + q.atoms_on_bonds,
        )
    });

    let mut page = String::new();
    let _ = write!(
        page,
        r#"<!doctype html><meta charset="utf-8"><title>Layout gallery</title>
<style>
body {{ font: 14px system-ui, sans-serif; margin: 16px; background: #f4f4f4; }}
main {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(260px, 1fr)); gap: 12px; }}
figure {{ margin: 0; background: #fff; border: 2px solid #ddd; border-radius: 6px; padding: 8px; }}
figure.faulty {{ border-color: #d33; }}
.art {{ height: 220px; display: flex; align-items: center; justify-content: center; }}
.art svg {{ max-width: 100%; max-height: 100%; height: auto; }}
figcaption span {{ color: #555; }} .faulty figcaption span {{ color: #c00; }}
code {{ display: block; font-size: 11px; color: #777; word-break: break-all; margin-top: 4px; }}
</style>
<h1>Layout gallery</h1><p>{clean} of {total} clean.</p><main>"#
    );
    for (_, card) in cards {
        page.push_str(&card);
        page.push('\n');
    }
    page.push_str("</main>\n");
    std::fs::write(path, page).unwrap_or_else(|e| panic!("cannot write {path}: {e}"));
    println!("{clean} of {total} clean; wrote {path}");
}

fn escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}
