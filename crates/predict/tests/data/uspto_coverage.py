"""Groups the reactions that no prediction of mm-predict covers by the
bonds that change, and prints the largest groups.

The input is the output of the ignored test the_rows_with_no_claim of
crates/predict/tests/uspto.rs: one row on each line, with its identifier
and its state first. The script uses the rows with the state
"uncovered". The script reads the atom maps of each uncovered row from the
source file of uspto_sample.py and gives the row a signature: the set of
the bonds that form, that break and that change order. Run from the
repository root:

    cargo test -p mm-predict --test uspto the_rows_with_no_claim \\
        -- --ignored --nocapture 2>/dev/null | grep -P '\\t(listed|unmet|uncovered)\\t' \\
        > no_claim.tsv
    uv run --with rdkit python -I crates/predict/tests/data/uspto_coverage.py \\
        path/to/1976_Sep2016_USPTOgrants_smiles.rsmi no_claim.tsv

A bond has the elements of its atoms in alphabetical order and the
symbol of its order: "-", "=", "#" or ":" for aromatic. A bond between a
mapped atom of the product and an atom that is not in the product breaks.
A change between an aromatic bond and another order is not listed: the
signature has the word "aromatic ring formed" or "aromatic ring lost"
in its place, because each bond of a new ring would otherwise be listed.
"""

import argparse
import collections

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

GROUPS = 30
EXAMPLES = 3
SYMBOLS = {
    Chem.BondType.SINGLE: "-",
    Chem.BondType.DOUBLE: "=",
    Chem.BondType.TRIPLE: "#",
    Chem.BondType.AROMATIC: ":",
}


def mapped_bonds(molecules):
    """Returns a dict from the pair of map numbers of each bond between two
    mapped atoms to the order symbol, and the set of the map numbers of the
    atoms with a bond to an atom with no map number, each with that bond."""
    bonds = {}
    to_unmapped = []
    for mol in molecules:
        for bond in mol.GetBonds():
            a, b = bond.GetBeginAtom(), bond.GetEndAtom()
            symbol = SYMBOLS.get(bond.GetBondType(), "~")
            ma, mb = a.GetAtomMapNum(), b.GetAtomMapNum()
            if ma and mb and ma != mb:
                bonds[frozenset((ma, mb))] = symbol
            elif ma or mb:
                mapped, other = (a, b) if ma else (b, a)
                to_unmapped.append((mapped.GetAtomMapNum(), mapped.GetSymbol(), other.GetSymbol(), symbol))
    return bonds, to_unmapped


def label(x, y, symbol):
    """Returns the name of a bond between the elements x and y."""
    first, second = sorted((x, y))
    return f"{first}{symbol}{second}"


def signature(line):
    """Returns the signature of the changed bonds of one reaction SMILES."""
    reactants, _, products = line.split(">")
    product = Chem.MolFromSmiles(products)
    molecules = [Chem.MolFromSmiles(part) for part in reactants.split(".")]
    if product is None or any(mol is None for mol in molecules):
        return None
    in_product = {atom.GetAtomMapNum(): atom.GetSymbol() for atom in product.GetAtoms() if atom.GetAtomMapNum()}
    element = dict(in_product)
    for mol in molecules:
        for atom in mol.GetAtoms():
            if atom.GetAtomMapNum():
                element.setdefault(atom.GetAtomMapNum(), atom.GetSymbol())
    before, to_unmapped = mapped_bonds(molecules)
    after, _ = mapped_bonds([product])
    changes = set()
    aromatic = set()
    for pair, symbol in before.items():
        a, b = sorted(pair)
        if a in in_product and b in in_product:
            now = after.get(pair)
            if now is None:
                changes.add("broken " + label(element[a], element[b], symbol))
            elif now != symbol:
                if ":" in (now, symbol):
                    aromatic.add("aromatic ring formed" if now == ":" else "aromatic ring lost")
                else:
                    changes.add(f"{label(element[a], element[b], symbol)} to {now}")
        elif a in in_product or b in in_product:
            changes.add("broken " + label(element[a], element[b], symbol))
    for number, mine, other, symbol in to_unmapped:
        if number in in_product:
            changes.add("broken " + label(mine, other, symbol))
    for pair, symbol in after.items():
        if pair not in before:
            a, b = sorted(pair)
            changes.add("formed " + label(element[a], element[b], symbol))
    return tuple(sorted(changes | aromatic))


def unmapped(smiles):
    """Returns `smiles` with no map numbers, or `smiles` if RDKit does not
    read it."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source")
    parser.add_argument("rows")
    parser.add_argument("--examples", type=int, default=EXAMPLES)
    parser.add_argument("--group", help="print only the group with this signature")
    arguments = parser.parse_args()
    wanted = {}
    with open(arguments.rows) as file:
        for line in file:
            identifier, state = line.rstrip("\n").split("\t")[:2]
            if state == "uncovered":
                patent, number = identifier.split(":")
                wanted[int(number)] = identifier
    found = {}
    with open(arguments.source, encoding="utf-8") as source:
        for number, line in enumerate(source, start=1):
            if number in wanted:
                found[wanted[number]] = line.split("\t")[0].split(" ")[0]
    groups = collections.defaultdict(list)
    for identifier, reaction in sorted(found.items()):
        key = signature(reaction)
        groups[key or ("not read",)].append((identifier, reaction))
    print(f"{len(found)} uncovered rows in {len(groups)} groups")
    largest = sorted(groups.items(), key=lambda item: (-len(item[1]), item[0]))
    if arguments.group is not None:
        largest = [item for item in largest if "; ".join(item[0]) == arguments.group]
    for key, members in largest[:GROUPS]:
        print(f"\n{len(members)}: {'; '.join(key)}")
        for identifier, reaction in members[: arguments.examples]:
            reactants, _, product = reaction.split(">")
            print(f"  {identifier}  {unmapped(reactants)} >> {unmapped(product)}")


if __name__ == "__main__":
    main()
