//! Basis sets read from text in the NWChem format.

use mm_core::Element;
use thiserror::Error;

use super::{BasisSet, Form, InvalidShell, Primitive, Shell};

/// The reason that [`BasisTable::parse`] cannot read a text. Each line
/// number starts at 1.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum InvalidTable {
    /// The first word of a shell heading is not the symbol of an element.
    #[error("line {line}: `{symbol}` is not the symbol of an element")]
    Element { line: usize, symbol: String },
    /// The second word of a shell heading is not a shell type. A shell type
    /// is one of the letters S, P, D, F and G, or more than one of them,
    /// such as SP.
    #[error("line {line}: `{kind}` is not a shell type")]
    ShellType { line: usize, kind: String },
    /// A word in a line of primitives is not a number.
    #[error("line {line}: `{word}` is not a number")]
    Number { line: usize, word: String },
    /// A line of primitives is before the first shell heading.
    #[error("line {line}: the primitive is not in a shell")]
    NoHeading { line: usize },
    /// A line of primitives does not have an exponent and the number of
    /// coefficients that the shell type needs.
    #[error("line {line}: the shell type needs an exponent and {expected} coefficients")]
    Columns { line: usize, expected: usize },
    /// The shell that starts at this line is not valid.
    #[error("line {line}: the shell is not valid")]
    Shell {
        line: usize,
        #[source]
        source: InvalidShell,
    },
}

/// A basis set from a table of shells for each element.
///
/// [`parse`](Self::parse) reads a table in the NWChem format, which the
/// Basis Set Exchange (<https://www.basissetexchange.org>) supplies for
/// every basis set. The crate includes these tables:
///
/// | basis set | form | highest shell |
/// |---|---|---|
/// | [6-31G](Self::pople_6_31g) | spherical | p |
/// | [6-31G*](Self::pople_6_31g_star) | Cartesian | d |
/// | [cc-pVDZ](Self::cc_pvdz) | spherical | d |
/// | [cc-pVTZ](Self::cc_pvtz) | spherical | f |
/// | [def2-TZVP](Self::def2_tzvp) | spherical | f |
///
/// Each table covers hydrogen to argon. The [`Form`] of the functions of
/// the d shells and higher is the form that the table states.
#[derive(Debug, Clone, PartialEq)]
pub struct BasisTable {
    name: String,
    form: Form,
    elements: Vec<(Element, Vec<Shell>)>,
}

/// The shells of one heading: the heading line, the element, the angular
/// momentum of each coefficient column, and the lines of primitives.
struct Block {
    line: usize,
    element: Element,
    /// The angular momentum of each coefficient column. For a heading with
    /// one letter, all columns have the angular momentum of that letter.
    momenta: Vec<u8>,
    rows: Vec<Vec<f64>>,
}

impl Block {
    fn shells(&self) -> Result<Vec<Shell>, InvalidTable> {
        let first = self.rows.first().ok_or(InvalidTable::Shell {
            line: self.line,
            source: InvalidShell::NoPrimitives,
        })?;
        let columns = first.len() - 1;
        (0..columns)
            .map(|column| {
                let momentum = self.momenta[column.min(self.momenta.len() - 1)];
                let primitives = self
                    .rows
                    .iter()
                    .map(|row| Primitive {
                        exponent: row[0],
                        coefficient: row[column + 1],
                    })
                    // A table with several columns gives a coefficient of
                    // zero to a primitive that a shell does not use.
                    .filter(|primitive| primitive.coefficient != 0.0);
                Shell::new(momentum, primitives).map_err(|source| InvalidTable::Shell {
                    line: self.line,
                    source,
                })
            })
            .collect()
    }
}

impl BasisTable {
    /// Reads a basis set from `text` in the NWChem format. `name` is the
    /// name of the basis set.
    ///
    /// A shell starts with a heading: the symbol of an element and a shell
    /// type, for example `C SP`. Each line after the heading is one
    /// primitive: an exponent and one contraction coefficient for each
    /// shell. A heading with one letter and several coefficient columns
    /// gives one shell for each column. Empty lines, lines that start with
    /// `#`, and the `END` line are ignored.
    ///
    /// The `BASIS` line gives the [`Form`]: the word `SPHERICAL` selects
    /// [`Form::Spherical`]. Otherwise the form is [`Form::Cartesian`], as in
    /// NWChem.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidTable`] with the number of the first line that is
    /// not valid.
    pub fn parse(name: impl Into<String>, text: &str) -> Result<BasisTable, InvalidTable> {
        let mut blocks: Vec<Block> = Vec::new();
        let mut form = Form::Cartesian;
        for (index, text) in text.lines().enumerate() {
            let line = index + 1;
            let words: Vec<&str> = text.split_whitespace().collect();
            let Some(&first) = words.first() else {
                continue;
            };
            let keyword = first.to_ascii_uppercase();
            if keyword == "BASIS" {
                if words
                    .iter()
                    .any(|word| word.eq_ignore_ascii_case("SPHERICAL"))
                {
                    form = Form::Spherical;
                }
                continue;
            }
            if first.starts_with('#') || keyword == "END" {
                continue;
            }
            if first.starts_with(|c: char| c.is_ascii_alphabetic()) {
                blocks.push(heading(line, &words)?);
                continue;
            }
            let row: Vec<f64> = words
                .iter()
                .map(|word| {
                    // Fortran writes the exponent of a number as D.
                    word.replace(['D', 'd'], "E")
                        .parse()
                        .map_err(|_| InvalidTable::Number {
                            line,
                            word: (*word).to_owned(),
                        })
                })
                .collect::<Result<_, _>>()?;
            let block = blocks.last_mut().ok_or(InvalidTable::NoHeading { line })?;
            // A heading with one letter can have any number of columns. All
            // lines of a shell have the same number.
            let expected = match (block.rows.first(), block.momenta.len()) {
                (Some(first), _) => first.len() - 1,
                (None, 1) => (row.len() - 1).max(1),
                (None, letters) => letters,
            };
            if row.len() != expected + 1 {
                return Err(InvalidTable::Columns { line, expected });
            }
            block.rows.push(row);
        }
        let mut elements: Vec<(Element, Vec<Shell>)> = Vec::new();
        for block in &blocks {
            let shells = block.shells()?;
            match elements
                .iter_mut()
                .find(|(known, _)| *known == block.element)
            {
                Some((_, all)) => all.extend(shells),
                None => elements.push((block.element, shells)),
            }
        }
        Ok(BasisTable {
            name: name.into(),
            form,
            elements,
        })
    }

    /// Returns the 6-31G basis set (Hehre, Ditchfield and Pople, J. Chem.
    /// Phys. 56, 2257, 1972), for hydrogen to argon.
    ///
    /// 6-31G is a split-valence basis set. Each core orbital has one basis
    /// function. Each valence orbital has two, so that the orbital can
    /// change its size in a molecule.
    pub fn pople_6_31g() -> BasisTable {
        BasisTable::parse("6-31G", include_str!("6-31g.nw")).expect("the included table is valid")
    }

    /// Returns the 6-31G* basis set, also called 6-31G(d) (Hariharan and
    /// Pople, Theor. Chim. Acta 28, 213, 1973), for hydrogen to argon.
    ///
    /// 6-31G* is [6-31G](Self::pople_6_31g) with one d shell on each atom
    /// from lithium to argon. The d functions let the orbitals of an atom
    /// change their shape in a molecule.
    pub fn pople_6_31g_star() -> BasisTable {
        BasisTable::parse("6-31G*", include_str!("6-31g_star.nw"))
            .expect("the included table is valid")
    }

    /// Returns the cc-pVDZ basis set (Dunning, J. Chem. Phys. 90, 1007,
    /// 1989; Woon and Dunning, J. Chem. Phys. 98, 1358, 1993), for
    /// hydrogen to argon.
    ///
    /// cc-pVDZ is a correlation-consistent basis set with two functions
    /// for each valence orbital, d functions on each atom from lithium to
    /// argon and p functions on hydrogen and helium. Its functions are
    /// spherical.
    pub fn cc_pvdz() -> BasisTable {
        BasisTable::parse("cc-pVDZ", include_str!("cc-pvdz.nw"))
            .expect("the included table is valid")
    }

    /// Returns the cc-pVTZ basis set (Dunning, J. Chem. Phys. 90, 1007,
    /// 1989; Woon and Dunning, J. Chem. Phys. 98, 1358, 1993), for
    /// hydrogen to argon.
    ///
    /// cc-pVTZ has three functions for each valence orbital. It adds two d
    /// shells and one f shell to each atom from lithium to argon, and two p
    /// shells and one d shell to hydrogen and helium. Its functions are
    /// spherical. It is much larger than [cc-pVDZ](Self::cc_pvdz): water
    /// has 58 functions.
    pub fn cc_pvtz() -> BasisTable {
        BasisTable::parse("cc-pVTZ", include_str!("cc-pvtz.nw"))
            .expect("the included table is valid")
    }

    /// Returns the def2-TZVP basis set (Weigend and Ahlrichs, Phys. Chem.
    /// Chem. Phys. 7, 3297, 2005), for hydrogen to argon.
    ///
    /// def2-TZVP has three functions for each valence orbital. Each atom
    /// from boron to neon and from aluminium to argon has d and f shells.
    /// Hydrogen and helium have one p shell. Its functions are spherical.
    pub fn def2_tzvp() -> BasisTable {
        BasisTable::parse("def2-TZVP", include_str!("def2-tzvp.nw"))
            .expect("the included table is valid")
    }

    /// Returns the basis set with the functions of its d shells and higher
    /// in `form`. The calculation with a form other than the one that
    /// defines the basis set gives slightly different results.
    #[must_use]
    pub fn with_form(self, form: Form) -> BasisTable {
        BasisTable { form, ..self }
    }

    /// Returns the elements that the basis set covers, in the order of the
    /// table.
    pub fn elements(&self) -> impl Iterator<Item = Element> + '_ {
        self.elements.iter().map(|&(element, _)| element)
    }
}

/// Reads a shell heading: the symbol of an element and a shell type.
fn heading(line: usize, words: &[&str]) -> Result<Block, InvalidTable> {
    let symbol = words[0];
    let element = Element::from_symbol(symbol).ok_or_else(|| InvalidTable::Element {
        line,
        symbol: symbol.to_owned(),
    })?;
    let kind = words.get(1).copied().unwrap_or("");
    let momenta: Option<Vec<u8>> = kind
        .chars()
        .map(|letter| "SPDFG".find(letter.to_ascii_uppercase()).map(|l| l as u8))
        .collect();
    match momenta {
        Some(momenta) if !momenta.is_empty() && words.len() == 2 => Ok(Block {
            line,
            element,
            momenta,
            rows: Vec::new(),
        }),
        _ => Err(InvalidTable::ShellType {
            line,
            kind: words[1..].join(" "),
        }),
    }
}

impl BasisSet for BasisTable {
    fn name(&self) -> &str {
        &self.name
    }

    fn form(&self) -> Form {
        self.form
    }

    fn shells(&self, element: Element) -> Option<Vec<Shell>> {
        self.elements
            .iter()
            .find(|&&(known, _)| known == element)
            .map(|(_, shells)| shells.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn momenta(basis: &BasisTable, element: Element) -> Vec<u8> {
        let shells = basis.shells(element).unwrap();
        shells.iter().map(Shell::angular_momentum).collect()
    }

    #[test]
    fn the_included_tables_cover_hydrogen_to_argon() {
        let plain = BasisTable::pople_6_31g();
        let star = BasisTable::pople_6_31g_star();
        assert_eq!((plain.name(), star.name()), ("6-31G", "6-31G*"));
        assert_eq!(plain.elements().count(), 18);
        assert_eq!(star.elements().last(), Some(Element::Argon));
        assert_eq!(momenta(&plain, Element::Hydrogen), [0, 0]);
        assert_eq!(momenta(&plain, Element::Carbon), [0, 0, 1, 0, 1]);
        assert_eq!(momenta(&star, Element::Carbon), [0, 0, 1, 0, 1, 2]);
        assert_eq!(momenta(&star, Element::Sulfur), [0, 0, 1, 0, 1, 0, 1, 2]);
        assert!(star.shells(Element::Potassium).is_none());
        // The inner shell of carbon is a contraction of six primitives.
        let carbon = star.shells(Element::Carbon).unwrap();
        assert_eq!(carbon[0].primitives().len(), 6);
        assert_eq!(carbon[5].primitives()[0].exponent, 0.8);
    }

    #[test]
    fn the_basis_line_gives_the_form() {
        let form = |text| BasisTable::parse("test", text).unwrap().form();
        assert_eq!(
            form("BASIS \"ao basis\" SPHERICAL PRINT\nH S\n 1.0 1.0\n"),
            Form::Spherical
        );
        assert_eq!(
            form("BASIS \"ao basis\" CARTESIAN PRINT\nH S\n 1.0 1.0\n"),
            Form::Cartesian
        );
        // NWChem uses Cartesian functions if the BASIS line does not give a
        // form.
        assert_eq!(form("H S\n 1.0 1.0\n"), Form::Cartesian);
        assert_eq!(BasisTable::pople_6_31g_star().form(), Form::Cartesian);
        let tzvp = BasisTable::def2_tzvp();
        assert_eq!(tzvp.form(), Form::Spherical);
        assert_eq!(tzvp.with_form(Form::Cartesian).form(), Form::Cartesian);
    }

    #[test]
    fn the_triple_zeta_tables_have_f_shells() {
        let pvtz = BasisTable::cc_pvtz();
        assert_eq!(pvtz.elements().count(), 18);
        assert_eq!(momenta(&pvtz, Element::Hydrogen), [0, 0, 0, 1, 1, 2]);
        assert_eq!(
            momenta(&pvtz, Element::Carbon),
            [0, 0, 0, 0, 1, 1, 1, 2, 2, 3]
        );
        let tzvp = BasisTable::def2_tzvp();
        assert_eq!(tzvp.elements().count(), 18);
        assert_eq!(momenta(&tzvp, Element::Hydrogen), [0, 0, 0, 1]);
        assert_eq!(momenta(&tzvp, Element::Chlorine).last(), Some(&3));
        let pvdz = BasisTable::cc_pvdz();
        assert_eq!(momenta(&pvdz, Element::Carbon), [0, 0, 0, 1, 1, 2]);
    }

    #[test]
    fn a_heading_with_one_letter_and_two_columns_gives_two_shells() {
        let text = "H S\n 3.0 0.5 0.0\n 1.0 0.5 0.25\n 0.2D+00 0.0 1.0\n";
        let basis = BasisTable::parse("test", text).unwrap();
        let shells = basis.shells(Element::Hydrogen).unwrap();
        let exponents =
            |shell: &Shell| -> Vec<f64> { shell.primitives().iter().map(|p| p.exponent).collect() };
        assert_eq!(shells.len(), 2);
        // A primitive with a coefficient of zero is not in the shell.
        assert_eq!(exponents(&shells[0]), [3.0, 1.0]);
        assert_eq!(exponents(&shells[1]), [1.0, 0.2]);
    }

    #[test]
    fn parse_returns_the_line_of_each_error() {
        let error = |text| BasisTable::parse("test", text).unwrap_err();
        assert_eq!(
            error("Xx S\n 1.0 1.0\n"),
            InvalidTable::Element {
                line: 1,
                symbol: "Xx".to_owned()
            }
        );
        assert_eq!(
            error("# a comment\nH Q\n"),
            InvalidTable::ShellType {
                line: 2,
                kind: "Q".to_owned()
            }
        );
        assert_eq!(error(" 1.0 1.0\n"), InvalidTable::NoHeading { line: 1 });
        assert_eq!(
            error("H S\n 1.0 one\n"),
            InvalidTable::Number {
                line: 2,
                word: "one".to_owned()
            }
        );
        assert_eq!(
            error("C SP\n 1.0 1.0\n"),
            InvalidTable::Columns {
                line: 2,
                expected: 2
            }
        );
        assert_eq!(
            error("H S\n -1.0 1.0\n"),
            InvalidTable::Shell {
                line: 1,
                source: InvalidShell::Exponent { exponent: -1.0 }
            }
        );
        assert_eq!(
            error("H S\nC S\n 1.0 1.0\n"),
            InvalidTable::Shell {
                line: 1,
                source: InvalidShell::NoPrimitives
            }
        );
    }
}
