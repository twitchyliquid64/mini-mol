//! Electron configurations of every element and of common ions, against
//! NIST's ground states and against the other data of the element table.

use mm_core::{Atom, Block, Configuration, Element, Orbital, Subshell};

/// NIST's ground-state configurations for every element mini-mol has.
const GROUND_STATES: &[(Element, &str)] = {
    use Element::*;
    &[
        (Hydrogen, "1s1"),
        (Helium, "1s2"),
        (Lithium, "[He] 2s1"),
        (Beryllium, "[He] 2s2"),
        (Boron, "[He] 2s2 2p1"),
        (Carbon, "[He] 2s2 2p2"),
        (Nitrogen, "[He] 2s2 2p3"),
        (Oxygen, "[He] 2s2 2p4"),
        (Fluorine, "[He] 2s2 2p5"),
        (Neon, "[He] 2s2 2p6"),
        (Sodium, "[Ne] 3s1"),
        (Magnesium, "[Ne] 3s2"),
        (Aluminium, "[Ne] 3s2 3p1"),
        (Silicon, "[Ne] 3s2 3p2"),
        (Phosphorus, "[Ne] 3s2 3p3"),
        (Sulfur, "[Ne] 3s2 3p4"),
        (Chlorine, "[Ne] 3s2 3p5"),
        (Argon, "[Ne] 3s2 3p6"),
        (Potassium, "[Ar] 4s1"),
        (Calcium, "[Ar] 4s2"),
        (Scandium, "[Ar] 3d1 4s2"),
        (Titanium, "[Ar] 3d2 4s2"),
        (Vanadium, "[Ar] 3d3 4s2"),
        (Chromium, "[Ar] 3d5 4s1"),
        (Manganese, "[Ar] 3d5 4s2"),
        (Iron, "[Ar] 3d6 4s2"),
        (Cobalt, "[Ar] 3d7 4s2"),
        (Nickel, "[Ar] 3d8 4s2"),
        (Copper, "[Ar] 3d10 4s1"),
        (Zinc, "[Ar] 3d10 4s2"),
        (Gallium, "[Ar] 3d10 4s2 4p1"),
        (Germanium, "[Ar] 3d10 4s2 4p2"),
        (Arsenic, "[Ar] 3d10 4s2 4p3"),
        (Selenium, "[Ar] 3d10 4s2 4p4"),
        (Bromine, "[Ar] 3d10 4s2 4p5"),
        (Krypton, "[Ar] 3d10 4s2 4p6"),
        (Rubidium, "[Kr] 5s1"),
        (Strontium, "[Kr] 5s2"),
        (Yttrium, "[Kr] 4d1 5s2"),
        (Zirconium, "[Kr] 4d2 5s2"),
        (Niobium, "[Kr] 4d4 5s1"),
        (Molybdenum, "[Kr] 4d5 5s1"),
        (Ruthenium, "[Kr] 4d7 5s1"),
        (Rhodium, "[Kr] 4d8 5s1"),
        (Palladium, "[Kr] 4d10"),
        (Silver, "[Kr] 4d10 5s1"),
        (Cadmium, "[Kr] 4d10 5s2"),
        (Indium, "[Kr] 4d10 5s2 5p1"),
        (Tin, "[Kr] 4d10 5s2 5p2"),
        (Antimony, "[Kr] 4d10 5s2 5p3"),
        (Tellurium, "[Kr] 4d10 5s2 5p4"),
        (Iodine, "[Kr] 4d10 5s2 5p5"),
        (Xenon, "[Kr] 4d10 5s2 5p6"),
        (Caesium, "[Xe] 6s1"),
        (Barium, "[Xe] 6s2"),
        (Hafnium, "[Xe] 4f14 5d2 6s2"),
        (Tantalum, "[Xe] 4f14 5d3 6s2"),
        (Tungsten, "[Xe] 4f14 5d4 6s2"),
        (Rhenium, "[Xe] 4f14 5d5 6s2"),
        (Osmium, "[Xe] 4f14 5d6 6s2"),
        (Iridium, "[Xe] 4f14 5d7 6s2"),
        (Platinum, "[Xe] 4f14 5d9 6s1"),
        (Gold, "[Xe] 4f14 5d10 6s1"),
        (Mercury, "[Xe] 4f14 5d10 6s2"),
        (Thallium, "[Xe] 4f14 5d10 6s2 6p1"),
        (Lead, "[Xe] 4f14 5d10 6s2 6p2"),
        (Bismuth, "[Xe] 4f14 5d10 6s2 6p3"),
    ]
};

fn subshell(n: u8, orbital: Orbital) -> Subshell {
    Subshell::new(n, orbital).unwrap()
}

fn ion(element: Element, charge: i8) -> String {
    Atom {
        charge,
        ..Atom::new(element)
    }
    .electron_configuration()
    .unwrap_or_else(|| panic!("{element:?} {charge}"))
    .to_string()
}

#[test]
fn every_element_matches_nist() {
    assert_eq!(GROUND_STATES.len(), Element::ALL.len());
    for (&element, &(listed, expected)) in Element::ALL.iter().zip(GROUND_STATES) {
        assert_eq!(element, listed);
        assert_eq!(
            element.electron_configuration().to_string(),
            expected,
            "{element:?}"
        );
    }
}

#[test]
fn every_element_holds_its_atomic_number_of_electrons() {
    for &element in Element::ALL {
        let configuration = element.electron_configuration();
        assert_eq!(configuration.electrons(), element.atomic_number());
        for (subshell, electrons) in configuration.subshells() {
            assert!(electrons <= subshell.capacity(), "{element:?} {subshell}");
        }
    }
}

#[test]
fn the_exceptions_are_the_only_departures_from_aufbau() {
    use Element::*;
    let exceptions: Vec<_> = Element::ALL
        .iter()
        .copied()
        .filter(|e| e.electron_configuration() != Configuration::aufbau(e.atomic_number()).unwrap())
        .collect();
    assert_eq!(
        exceptions,
        [
            Chromium, Copper, Niobium, Molybdenum, Ruthenium, Rhodium, Palladium, Silver, Platinum,
            Gold
        ]
    );
}

#[test]
fn the_long_form_lists_every_subshell_in_shell_order() {
    assert_eq!(
        format!("{:#}", Element::Gold.electron_configuration()),
        "1s2 2s2 2p6 3s2 3p6 3d10 4s2 4p6 4d10 4f14 5s2 5p6 5d10 6s1"
    );
    for &element in Element::ALL {
        let configuration = element.electron_configuration();
        let long = format!("{configuration:#}");
        assert!(!long.contains('['), "{element:?}");
        assert_eq!(long.split(' ').count(), configuration.subshells().count());
    }
}

#[test]
fn valence_electrons_agree_with_the_configuration() {
    for &element in Element::ALL {
        let configuration = element.electron_configuration();
        let n = element.period().number();
        let expected = match element.block() {
            // For a transition metal, the valence electron count includes
            // only the outer s electrons.
            Block::D => configuration.occupancy(subshell(n, Orbital::S)),
            _ => configuration.shell_electrons(n),
        };
        assert_eq!(element.valence_electrons(), expected, "{element:?}");
    }
}

#[test]
fn the_outer_shell_is_the_period_except_for_palladium() {
    for &element in Element::ALL {
        let outer = element.electron_configuration().outer_shell();
        if element == Element::Palladium {
            assert_eq!(outer, Some(4));
        } else {
            assert_eq!(outer, Some(element.period().number()), "{element:?}");
        }
    }
}

#[test]
fn the_block_is_the_subshell_aufbau_fills_last() {
    for &element in Element::ALL {
        let aufbau = Configuration::aufbau(element.atomic_number()).unwrap();
        let last = Configuration::FILLING_ORDER
            .iter()
            .rev()
            .find(|&&s| aufbau.occupancy(s) > 0)
            .unwrap();
        assert_eq!(
            last.orbital.to_string(),
            element.block().to_string(),
            "{element:?}"
        );
    }
}

#[test]
fn noble_gases_have_full_outer_shells() {
    use Element::*;
    for gas in [Helium, Neon, Argon, Krypton, Xenon] {
        let configuration = gas.electron_configuration();
        assert_eq!(configuration.unpaired_electrons(), 0, "{gas:?}");
        assert!(
            configuration
                .subshells()
                .all(|(subshell, electrons)| electrons == subshell.capacity()),
            "{gas:?}"
        );
    }
}

#[test]
fn noble_gas_cores() {
    use Element::*;
    for (element, core) in [
        (Hydrogen, None),
        (Helium, None),
        (Lithium, Some(Helium)),
        (Neon, Some(Helium)),
        (Sodium, Some(Neon)),
        (Argon, Some(Neon)),
        (Iron, Some(Argon)),
        (Krypton, Some(Argon)),
        (Palladium, Some(Krypton)),
        (Xenon, Some(Krypton)),
        (Gold, Some(Xenon)),
        (Bismuth, Some(Xenon)),
    ] {
        assert_eq!(
            element.electron_configuration().noble_gas_core(),
            core,
            "{element:?}"
        );
    }
}

#[test]
fn unpaired_electrons_by_hunds_rule() {
    use Element::*;
    for (element, unpaired) in [
        (Hydrogen, 1),
        (Helium, 0),
        (Lithium, 1),
        (Beryllium, 0),
        (Boron, 1),
        (Carbon, 2),
        (Nitrogen, 3),
        (Oxygen, 2),
        (Fluorine, 1),
        (Neon, 0),
        (Phosphorus, 3),
        (Sulfur, 2),
        (Scandium, 1),
        (Titanium, 2),
        (Vanadium, 3),
        (Chromium, 6),
        (Manganese, 5),
        (Iron, 4),
        (Cobalt, 3),
        (Nickel, 2),
        (Copper, 1),
        (Zinc, 0),
        (Niobium, 5),
        (Molybdenum, 6),
        (Ruthenium, 4),
        (Rhodium, 3),
        (Palladium, 0),
        (Silver, 1),
        (Tungsten, 4),
        (Platinum, 2),
        (Gold, 1),
        (Mercury, 0),
        (Bismuth, 3),
    ] {
        assert_eq!(
            element.electron_configuration().unpaired_electrons(),
            unpaired,
            "{element:?}"
        );
    }
}

#[test]
fn shell_electrons() {
    let iron = Element::Iron.electron_configuration();
    assert_eq!(
        (1..=5).map(|n| iron.shell_electrons(n)).collect::<Vec<_>>(),
        [2, 8, 14, 2, 0]
    );
}

#[test]
fn neutral_atoms_are_their_elements() {
    for &element in Element::ALL {
        assert_eq!(
            Atom::new(element).electron_configuration(),
            Some(element.electron_configuration())
        );
    }
}

#[test]
fn main_group_ions() {
    use Element::*;
    for (element, charge, expected) in [
        (Hydrogen, 1, ""),
        (Hydrogen, -1, "1s2"),
        (Lithium, 1, "1s2"),
        (Sodium, 1, "[He] 2s2 2p6"),
        (Magnesium, 2, "[He] 2s2 2p6"),
        (Aluminium, 3, "[He] 2s2 2p6"),
        (Nitrogen, -3, "[He] 2s2 2p6"),
        (Oxygen, -2, "[He] 2s2 2p6"),
        (Fluorine, -1, "[He] 2s2 2p6"),
        (Chlorine, -1, "[Ne] 3s2 3p6"),
        (Sulfur, -2, "[Ne] 3s2 3p6"),
        (Potassium, 1, "[Ne] 3s2 3p6"),
        (Calcium, 2, "[Ne] 3s2 3p6"),
        (Bromine, -1, "[Ar] 3d10 4s2 4p6"),
        (Iodine, -1, "[Kr] 4d10 5s2 5p6"),
        // N⁺ has the electrons of carbon. C⁻ has the electrons of nitrogen.
        (Nitrogen, 1, "[He] 2s2 2p2"),
        (Carbon, -1, "[He] 2s2 2p3"),
        // The ion loses its p electrons before its s electrons. The ns²
        // pair (the inert pair) stays.
        (Tin, 2, "[Kr] 4d10 5s2"),
        (Tin, 4, "[Kr] 4d10"),
        (Thallium, 1, "[Xe] 4f14 5d10 6s2"),
        (Lead, 2, "[Xe] 4f14 5d10 6s2"),
        (Bismuth, 3, "[Xe] 4f14 5d10 6s2"),
        (Gallium, 3, "[Ar] 3d10"),
    ] {
        assert_eq!(ion(element, charge), expected, "{element:?} {charge}");
    }
}

#[test]
fn transition_metal_ions_lose_s_before_d() {
    use Element::*;
    for (element, charge, expected, unpaired) in [
        (Scandium, 3, "[Ne] 3s2 3p6", 0),
        (Titanium, 3, "[Ar] 3d1", 1),
        (Vanadium, 3, "[Ar] 3d2", 2),
        (Chromium, 3, "[Ar] 3d3", 3),
        (Manganese, 2, "[Ar] 3d5", 5),
        (Iron, 2, "[Ar] 3d6", 4),
        (Iron, 3, "[Ar] 3d5", 5),
        (Cobalt, 2, "[Ar] 3d7", 3),
        (Cobalt, 3, "[Ar] 3d6", 4),
        (Nickel, 2, "[Ar] 3d8", 2),
        (Copper, 1, "[Ar] 3d10", 0),
        (Copper, 2, "[Ar] 3d9", 1),
        (Zinc, 2, "[Ar] 3d10", 0),
        (Ruthenium, 2, "[Kr] 4d6", 4),
        (Palladium, 2, "[Kr] 4d8", 2),
        (Silver, 1, "[Kr] 4d10", 0),
        (Cadmium, 2, "[Kr] 4d10", 0),
        (Platinum, 2, "[Xe] 4f14 5d8", 2),
        (Platinum, 4, "[Xe] 4f14 5d6", 4),
        (Gold, 1, "[Xe] 4f14 5d10", 0),
        (Gold, 3, "[Xe] 4f14 5d8", 2),
        (Mercury, 2, "[Xe] 4f14 5d10", 0),
    ] {
        let configuration = Atom {
            charge,
            ..Atom::new(element)
        }
        .electron_configuration()
        .unwrap();
        assert_eq!(configuration.to_string(), expected, "{element:?} {charge}");
        assert_eq!(
            configuration.unpaired_electrons(),
            unpaired,
            "{element:?} {charge}"
        );
    }
}

#[test]
fn isoelectronic_ions_share_a_configuration() {
    use Element::*;
    let neon = Neon.electron_configuration();
    for (element, charge) in [
        (Nitrogen, -3),
        (Oxygen, -2),
        (Fluorine, -1),
        (Sodium, 1),
        (Magnesium, 2),
        (Aluminium, 3),
    ] {
        let atom = Atom {
            charge,
            ..Atom::new(element)
        };
        assert_eq!(atom.electron_configuration(), Some(neon), "{element:?}");
    }
    let argon = Argon.electron_configuration();
    for (element, charge) in [(Sulfur, -2), (Chlorine, -1), (Potassium, 1), (Calcium, 2)] {
        let atom = Atom {
            charge,
            ..Atom::new(element)
        };
        assert_eq!(atom.electron_configuration(), Some(argon), "{element:?}");
    }
}

#[test]
fn ionising_round_trips_where_no_exception_intervenes() {
    // Remove electrons and add them back in the filling order. This gives
    // the original configuration if its outermost subshell filled last.
    for &element in Element::ALL {
        let configuration = element.electron_configuration();
        if element.block() == Block::D {
            continue;
        }
        let back = configuration.ionised(1).and_then(|c| c.ionised(-1));
        assert_eq!(back, Some(configuration), "{element:?}");
    }
}

#[test]
fn a_charge_outside_the_possible_electron_counts_has_no_configuration() {
    let over = |element: Element, charge| {
        Atom {
            charge,
            ..Atom::new(element)
        }
        .electron_configuration()
    };
    assert_eq!(over(Element::Hydrogen, 2), None);
    assert_eq!(over(Element::Carbon, 7), None);
    assert_eq!(over(Element::Carbon, 6).map(|c| c.electrons()), Some(0));
    assert_eq!(over(Element::Bismuth, 84), None);
    // 83 + 35 is 118, a full 7p. There is no subshell for one more.
    assert_eq!(
        over(Element::Bismuth, -35).map(|c| c.electrons()),
        Some(118)
    );
    assert_eq!(over(Element::Bismuth, -36), None);
}

/// Returns the ion with each charge in `charges` of each element that has
/// enough electrons to lose.
fn every_ion(charges: std::ops::RangeInclusive<i8>) -> Vec<(Element, i8, Configuration)> {
    let mut ions = Vec::new();
    for &element in Element::ALL {
        for charge in charges.clone() {
            let atom = Atom {
                charge,
                ..Atom::new(element)
            };
            let has = i16::from(element.atomic_number()) >= i16::from(charge);
            let configuration = atom.electron_configuration();
            assert_eq!(configuration.is_some(), has, "{element:?} {charge}");
            if let Some(configuration) = configuration {
                ions.push((element, charge, configuration));
            }
        }
    }
    ions
}

#[test]
fn every_ion_holds_its_electrons_within_capacity() {
    let ions = every_ion(-3..=3);
    assert!(ions.len() > 450, "only {} ions", ions.len());
    for (element, charge, ion) in ions {
        let expected = i16::from(element.atomic_number()) - i16::from(charge);
        assert_eq!(i16::from(ion.electrons()), expected, "{element:?} {charge}");
        for (subshell, electrons) in ion.subshells() {
            assert!(
                electrons <= subshell.capacity(),
                "{element:?} {charge}: {subshell}"
            );
        }
        let unpaired = ion.unpaired_electrons();
        assert!(unpaired <= ion.electrons(), "{element:?} {charge}");
        assert_eq!(
            unpaired % 2,
            ion.electrons() % 2,
            "{element:?} {charge}: an odd count leaves one unpaired"
        );
    }
}

#[test]
fn each_charge_moves_one_electron_in_one_subshell() {
    for &element in Element::ALL {
        let neutral = element.electron_configuration();
        for charge in -3i8..=2 {
            let (Some(this), Some(next)) = (neutral.ionised(charge), neutral.ionised(charge + 1))
            else {
                continue;
            };
            let changed: Vec<_> = Configuration::FILLING_ORDER
                .iter()
                .filter(|&&s| this.occupancy(s) != next.occupancy(s))
                .collect();
            let [subshell] = changed[..] else {
                panic!("{element:?} {charge}: {changed:?} changed");
            };
            assert_eq!(
                this.occupancy(*subshell),
                next.occupancy(*subshell) + 1,
                "{element:?} {charge}"
            );
        }
    }
}

#[test]
fn cations_lose_from_the_highest_subshell_and_anions_gain_in_filling_order() {
    for &element in Element::ALL {
        let neutral = element.electron_configuration();
        if let Some(cation) = neutral.ionised(1) {
            let (highest, _) = neutral.subshells().max().unwrap();
            assert_eq!(
                cation.occupancy(highest) + 1,
                neutral.occupancy(highest),
                "{element:?}"
            );
        }
        let anion = neutral.ionised(-1).unwrap();
        let first_open = Configuration::FILLING_ORDER
            .iter()
            .copied()
            .find(|&s| neutral.occupancy(s) < s.capacity())
            .unwrap();
        assert_eq!(
            anion.occupancy(first_open),
            neutral.occupancy(first_open) + 1,
            "{element:?}"
        );
    }
}

#[test]
fn ions_charged_in_steps_match_ions_charged_at_once() {
    for (element, charge, ion) in every_ion(-3..=3) {
        let neutral = element.electron_configuration();
        let step = charge.signum();
        let stepped = (0..charge.abs()).try_fold(neutral, |c, _| c.ionised(step));
        assert_eq!(stepped, Some(ion), "{element:?} {charge}");
    }
}

#[test]
fn main_group_ions_keep_their_valence_in_the_outer_shell() {
    // In the s and p blocks, the electrons of an ion after its noble-gas
    // core (and any full d and f subshells) are in the shell of its
    // period, if that shell has space. The space is s² p⁶, or only s² for
    // the s-block. From period 4, extra electrons of an s-block ion go into
    // the (n-1)d subshell.
    let mut checked = 0;
    for (element, charge, ion) in every_ion(-3..=3) {
        let room = match element.block() {
            Block::S => 2,
            Block::P => 8,
            _ => continue,
        };
        let valence = i16::from(element.valence_electrons()) - i16::from(charge);
        if element.period().number() == 1 {
            if !(0..=2).contains(&valence) {
                continue;
            }
        } else if !(0..=room).contains(&valence) {
            continue;
        }
        let shell = element.period().number();
        assert_eq!(
            i16::from(ion.shell_electrons(shell)),
            valence,
            "{element:?} {charge}: {ion}"
        );
        checked += 1;
    }
    assert!(checked > 200, "only {checked} checked");
}

#[test]
fn more_transition_metal_ions() {
    use Element::*;
    // The exceptions lose their lone s electron first.
    assert_eq!(ion(Chromium, 1), "[Ar] 3d5");
    assert_eq!(ion(Copper, 1), "[Ar] 3d10");
    assert_eq!(ion(Silver, 1), "[Kr] 4d10");
    assert_eq!(ion(Gold, 1), "[Xe] 4f14 5d10");
    assert_eq!(ion(Molybdenum, 1), "[Kr] 4d5");
    // Palladium has no s electrons, so it loses d electrons.
    assert_eq!(ion(Palladium, 1), "[Kr] 4d9");
    assert_eq!(ion(Palladium, 2), "[Kr] 4d8");
    assert_eq!(ion(Platinum, 2), "[Xe] 4f14 5d8");
    // Common biological and catalytic ions.
    assert_eq!(ion(Manganese, 2), "[Ar] 3d5");
    assert_eq!(ion(Cobalt, 3), "[Ar] 3d6");
    assert_eq!(ion(Nickel, 2), "[Ar] 3d8");
    assert_eq!(ion(Zinc, 2), "[Ar] 3d10");
    assert_eq!(ion(Vanadium, 3), "[Ar] 3d2");
    // Ti⁴⁺ has as many electrons as argon. The core must have fewer
    // electrons than the ion, so the core is [Ne], not [Ar].
    assert_eq!(ion(Titanium, 4), "[Ne] 3s2 3p6");
    // p-block metals keep their s pair. This is the inert pair.
    assert_eq!(ion(Tin, 2), "[Kr] 4d10 5s2");
    assert_eq!(ion(Thallium, 1), "[Xe] 4f14 5d10 6s2");
    assert_eq!(ion(Bismuth, 3), "[Xe] 4f14 5d10 6s2");
}
