//! Prints the faults that `Quality` counts in the layout of each given
//! SMILES.
//!
//! ```text
//! cargo run -p mm-layout --example quality -- 'C1CCCC/C=C/CCC1'
//! ```

fn main() {
    for smiles in std::env::args().skip(1) {
        match mm_parse::smiles::parse(&smiles) {
            Ok(parsed) => {
                let mol = parsed.into_molecule();
                let quality = mm_layout::Quality::of(&mm_layout::layout(&mol));
                println!("{quality}\t{smiles}");
            }
            Err(e) => println!("error: {}\t{smiles}", e.kind),
        }
    }
}
