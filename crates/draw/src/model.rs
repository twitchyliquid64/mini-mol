//! A ball-and-stick drawing of a molecule with 3D coordinates.

use std::collections::BTreeSet;
use std::fmt::Write as _;

use mm_core::{AtomMap, BondOrder, Element};
use mm_space::{Conformer, Point3, Vec3};

use crate::svg::num;

/// A colour, as red, green and blue components from 0 to 255.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Rgb(pub u8, pub u8, pub u8);

impl Rgb {
    pub const WHITE: Rgb = Rgb(255, 255, 255);
    pub const BLACK: Rgb = Rgb(0, 0, 0);

    /// Returns the linear interpolation between this colour and `other`.
    ///
    /// An `amount` of 0 gives this colour and 1 gives `other`. `amount`
    /// is clamped to the range 0 to 1.
    pub fn towards(self, other: Rgb, amount: f64) -> Rgb {
        let amount = amount.clamp(0.0, 1.0);
        let part = |from: u8, to: u8| {
            (f64::from(from) + (f64::from(to) - f64::from(from)) * amount).round() as u8
        };
        Rgb(
            part(self.0, other.0),
            part(self.1, other.1),
            part(self.2, other.2),
        )
    }

    /// Returns the colour in CSS hexadecimal notation: `#rrggbb`.
    pub fn css(self) -> String {
        format!("#{}", self.hex())
    }

    fn hex(self) -> String {
        format!("{:02x}{:02x}{:02x}", self.0, self.1, self.2)
    }

    /// Returns the conventional model colour of `element`.
    ///
    /// The colours follow the Corey–Pauling–Koltun (CPK) scheme, with
    /// the values that Jmol uses for the more common elements. All other
    /// elements are pink.
    pub fn of(element: Element) -> Rgb {
        match element {
            Element::Hydrogen => Rgb(0xf4, 0xf4, 0xf4),
            Element::Carbon => Rgb(0x80, 0x80, 0x80),
            Element::Nitrogen => Rgb(0x30, 0x50, 0xf8),
            Element::Oxygen => Rgb(0xf0, 0x20, 0x20),
            Element::Fluorine => Rgb(0x90, 0xe0, 0x50),
            Element::Phosphorus => Rgb(0xff, 0x80, 0x00),
            Element::Sulfur => Rgb(0xf0, 0xd0, 0x30),
            Element::Chlorine => Rgb(0x1f, 0xd0, 0x1f),
            Element::Bromine => Rgb(0xa6, 0x29, 0x29),
            Element::Iodine => Rgb(0x94, 0x00, 0x94),
            Element::Boron => Rgb(0xff, 0xb5, 0xb5),
            Element::Silicon => Rgb(0xf0, 0xc8, 0xa0),
            Element::Sodium => Rgb(0xab, 0x5c, 0xf2),
            Element::Magnesium => Rgb(0x8a, 0xff, 0x00),
            Element::Calcium => Rgb(0x3d, 0xff, 0x00),
            Element::Iron => Rgb(0xe0, 0x66, 0x33),
            Element::Zinc => Rgb(0x7d, 0x80, 0xb0),
            _ => Rgb(0xdd, 0x77, 0xcc),
        }
    }

    /// Returns the colour for `charge` in the usual electrostatic colour
    /// scale: red for negative, white for zero and blue for positive.
    ///
    /// The colour is fully saturated when the magnitude of `charge` is
    /// `full` or more. If `charge` is NaN, returns grey.
    pub fn of_charge(charge: f64, full: f64) -> Rgb {
        const RED: Rgb = Rgb(0xd7, 0x1e, 0x1e);
        const BLUE: Rgb = Rgb(0x1e, 0x46, 0xd7);
        if charge.is_nan() {
            return Rgb(0x80, 0x80, 0x80);
        }
        let amount = (charge.abs() / full).min(1.0);
        Rgb::WHITE.towards(if charge < 0.0 { RED } else { BLUE }, amount)
    }
}

/// The colour scheme for the atoms of a [model](crate::model()).
#[derive(Debug, Clone, PartialEq, Default)]
pub enum Paint {
    /// Each atom has the colour of its element, from [`Rgb::of`].
    #[default]
    Element,
    /// Each atom has the colour given for it in the map.
    /// [`Rgb::of_charge`] converts a charge to a colour.
    Each(AtomMap<Rgb>),
}

/// The appearance of a model.
///
/// Dimensions of the molecule are in ångströms. Dimensions of the image
/// are in SVG user units, which are pixels at the natural size of the
/// image.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelStyle {
    /// The scale of the image, in SVG user units per ångström.
    pub scale: f64,
    /// The radius of the ball of an atom, as a fraction of its van der
    /// Waals radius. At 1, the balls have the full van der Waals radius
    /// and hide the bonds, which gives a space-filling model.
    pub ball: f64,
    /// The radius of the stick of a single bond, in ångströms. At 0, no
    /// bonds are drawn.
    pub stick: f64,
    /// Whether explicit hydrogens are drawn.
    pub hydrogens: bool,
    /// The colour scheme for the atoms.
    pub paint: Paint,
    /// The empty margin around the drawing.
    pub padding: f64,
    /// The background colour, or `None` for a transparent background.
    pub background: Option<Rgb>,
}

impl Default for ModelStyle {
    fn default() -> ModelStyle {
        ModelStyle {
            scale: 40.0,
            ball: 0.25,
            stick: 0.1,
            hydrogens: true,
            paint: Paint::Element,
            padding: 12.0,
            background: Some(Rgb::WHITE),
        }
    }
}

/// One shape to draw. Its [`depth`](Part::depth) gives the drawing order.
#[derive(Debug, Clone, PartialEq)]
enum Part {
    Ball {
        at: Point3,
        radius: f64,
        colour: Rgb,
    },
    /// One half of the stick of a bond, from the ball of an atom to the
    /// middle of the bond, in the colour of that atom.
    Stick {
        from: Point3,
        to: Point3,
        radius: f64,
        colour: Rgb,
    },
}

impl Part {
    fn depth(&self) -> f64 {
        match self {
            Part::Ball { at, .. } => at.z,
            Part::Stick { from, to, .. } => from.midpoint(*to).z,
        }
    }
}

pub(crate) fn model(conformer: Conformer<'_>, style: &ModelStyle) -> String {
    let molecule = conformer.molecule();
    // `Conformer::new` refuses a molecule with a wildcard, so each atom has
    // an element.
    let element =
        |atom: mm_core::AtomRef<'_>| atom.element().expect("a conformer has no wildcard atom");
    let shown = |atom: mm_core::AtomRef<'_>| style.hydrogens || !atom.is(Element::Hydrogen);
    let radius = |atom: mm_core::AtomRef<'_>| element(atom).van_der_waals_radius() * style.ball;
    let colour = |atom: mm_core::AtomRef<'_>| match &style.paint {
        Paint::Element => Rgb::of(element(atom)),
        Paint::Each(colours) => colours[atom.id()],
    };

    let mut parts = Vec::new();
    for atom in molecule.atoms().filter(|atom| shown(*atom)) {
        parts.push(Part::Ball {
            at: conformer.position(atom.id()),
            radius: radius(atom),
            colour: colour(atom),
        });
    }
    for bond in molecule.bonds() {
        let (a, b) = bond.ends();
        if style.stick <= 0.0 || !shown(a) || !shown(b) {
            continue;
        }
        let (from, to) = (conformer.position(a.id()), conformer.position(b.id()));
        let step = to - from;
        let length = step.length();
        let (clear_a, clear_b) = (radius(a), radius(b));
        if length <= clear_a + clear_b {
            // The balls touch or overlap, so no part of the stick is
            // visible.
            continue;
        }
        let along = step / length;
        // A double bond has two sticks side by side, and a triple
        // bond has three. They are offset across the line of sight.
        let across = match Vec3::new(-along.y, along.x, 0.0).direction() {
            Some(across) => Vec3::from(across),
            None => Vec3::new(1.0, 0.0, 0.0),
        };
        let (thickness, offsets): (f64, &[f64]) = match bond.order() {
            BondOrder::Double => (0.62, &[-1.0, 1.0]),
            BondOrder::Triple => (0.5, &[-1.25, 0.0, 1.25]),
            _ => (1.0, &[0.0]),
        };
        let middle = from + along * ((length + clear_a - clear_b) / 2.0);
        // Each half goes a little past the middle, so no gap shows.
        let lap = along * (0.4 / style.scale);
        for offset in offsets {
            let aside = across * (offset * style.stick);
            for (end, clear, lap, atom) in [(from, clear_a, lap, a), (to, -clear_b, -lap, b)] {
                parts.push(Part::Stick {
                    from: end + along * clear + aside,
                    to: middle + lap + aside,
                    radius: style.stick * thickness,
                    colour: colour(atom),
                });
            }
        }
    }
    // Sort furthest first, so that nearer parts are drawn over them.
    parts.sort_by(|a, b| a.depth().total_cmp(&b.depth()));

    // Scale the points to the page and flip them, because y increases
    // downwards in an image. The viewer is on the positive z axis.
    let page = |point: Point3| (point.x * style.scale, -point.y * style.scale);
    let mut bounds: Option<[f64; 4]> = None;
    for part in &parts {
        if let Part::Ball { at, radius, .. } = part {
            let ((x, y), r) = (page(*at), radius * style.scale);
            let ball = [x - r, y - r, x + r, y + r];
            bounds = Some(match bounds {
                None => ball,
                Some(b) => [
                    b[0].min(ball[0]),
                    b[1].min(ball[1]),
                    b[2].max(ball[2]),
                    b[3].max(ball[3]),
                ],
            });
        }
    }
    let [left, top, right, bottom] = bounds.unwrap_or([0.0; 4]);
    let (left, top) = (left - style.padding, top - style.padding);
    let (width, height) = (right + style.padding - left, bottom + style.padding - top);

    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="{} {} {} {}" width="{}" height="{}">"#,
        num(left),
        num(top),
        num(width),
        num(height),
        num(width),
        num(height),
    );
    if let Some(background) = style.background {
        let _ = writeln!(
            out,
            r#"<rect x="{}" y="{}" width="{}" height="{}" fill="{}"/>"#,
            num(left),
            num(top),
            num(width),
            num(height),
            background.css(),
        );
    }
    // The light comes from the upper left. Use one gradient for each colour.
    let colours: BTreeSet<Rgb> = parts
        .iter()
        .filter_map(|part| match part {
            Part::Ball { colour, .. } => Some(*colour),
            Part::Stick { .. } => None,
        })
        .collect();
    if !colours.is_empty() {
        out.push_str("<defs>\n");
        for colour in colours {
            let _ = writeln!(
                out,
                r#"<radialGradient id="mm-ball-{}" cx="0.36" cy="0.32" r="0.72"><stop offset="0" stop-color="{}"/><stop offset="0.55" stop-color="{}"/><stop offset="1" stop-color="{}"/></radialGradient>"#,
                colour.hex(),
                colour.towards(Rgb::WHITE, 0.7).css(),
                colour.css(),
                colour.towards(Rgb::BLACK, 0.45).css(),
            );
        }
        out.push_str("</defs>\n");
    }
    for part in &parts {
        match part {
            Part::Ball { at, radius, colour } => {
                let (x, y) = page(*at);
                let _ = writeln!(
                    out,
                    r#"<circle cx="{}" cy="{}" r="{}" fill="url(#mm-ball-{})" stroke="{}" stroke-width="0.6"/>"#,
                    num(x),
                    num(y),
                    num(radius * style.scale),
                    colour.hex(),
                    colour.towards(Rgb::BLACK, 0.6).css(),
                );
            }
            Part::Stick {
                from,
                to,
                radius,
                colour,
            } => {
                let ((x1, y1), (x2, y2)) = (page(*from), page(*to));
                let width = 2.0 * radius * style.scale;
                // A dark line under a lighter line gives a stick with an edge.
                let line = |out: &mut String, colour: Rgb, width: f64| {
                    let _ = writeln!(
                        out,
                        r#"<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="{}" stroke-width="{}"/>"#,
                        num(x1),
                        num(y1),
                        num(x2),
                        num(y2),
                        colour.css(),
                        num(width),
                    );
                };
                line(&mut out, colour.towards(Rgb::BLACK, 0.6), width + 1.2);
                line(&mut out, colour.towards(Rgb::BLACK, 0.12), width);
            }
        }
    }
    out.push_str("</svg>\n");
    out
}
