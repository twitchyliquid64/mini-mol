"""Selects a sample of reactions from the USPTO set of Lowe that the
forward rules of mm-predict cover, and writes them as tab-separated
values.

The source is "Chemical reactions from US patents (1976-Sep2016)" by
Daniel Lowe, CC0 (https://doi.org/10.6084/m9.figshare.5104873), the file
1976_Sep2016_USPTOgrants_smiles.7z. Extract it and run from the
repository root:

    uv run --with rdkit python -I crates/predict/tests/data/uspto_sample.py \
        path/to/1976_Sep2016_USPTOgrants_smiles.rsmi \
        > crates/predict/tests/data/uspto.tsv

The script shuffles the reactions with a fixed seed. It keeps a reaction
if it has one product, and if the forward template of a rule, run with
RDKit on the mapped reactants, gives that product. The comparison ignores
stereo. The script keeps at most PER_RULE reactions for each rule. The
row gets the name of the first rule in the table that gives the product
and that has fewer than PER_RULE rows.

A reactant is mapped if one of its atoms has a map number that is in the
product. The mapped reactants are the molecules of the flask. The other
reactants and the agents are the reagents. Fragments that the CXSMILES
group with "f:" are one molecule, so that a salt such as NaBH4 is one
reagent. A reagent group with no charged fragment is a solution, such as
TFA in dichloromethane, and each of its fragments is a separate reagent.

The columns are: the identifier (the patent number and the line number
in the source file), the rule, the molecules, separated by spaces, the
reagents, separated by spaces, or "-", and the product. The SMILES have
no atom maps. The test uspto.rs reads this file.

With the option --unselected, the script does not use the rules. It
writes the first UNSELECTED reactions of the shuffled file that have one
product and one to three mapped reactants, with "-" as the rule:

    uv run --with rdkit python -I crates/predict/tests/data/uspto_sample.py \
        --unselected path/to/1976_Sep2016_USPTOgrants_smiles.rsmi \
        > crates/predict/tests/data/uspto_unselected.tsv

The test uspto.rs measures on this file how many reactions of the
patents the rules cover.

The options --seed N and --count N change the seed and the number of
reactions of --unselected. The option --exclude FILE skips each reaction
whose identifier is in the first column of FILE, and each reaction with
the same molecules, reagents and product as a row of FILE. A patent can
record a reaction of an earlier patent. The held-out sample of
the precision test is:

    uv run --with rdkit python -I crates/predict/tests/data/uspto_sample.py \
        --unselected --seed 20261220 --count 4000 \
        --exclude crates/predict/tests/data/uspto_unselected.tsv \
        --exclude crates/predict/tests/data/uspto.tsv \
        path/to/1976_Sep2016_USPTOgrants_smiles.rsmi \
        > crates/predict/tests/data/uspto_heldout.tsv

The sample that the test fit.rs uses to fit the rate of each rule is:

    uv run --with rdkit python -I crates/predict/tests/data/uspto_sample.py \
        --unselected --seed 20261225 --count 20000 \
        --exclude crates/predict/tests/data/uspto.tsv \
        --exclude crates/predict/tests/data/uspto_unselected.tsv \
        --exclude crates/predict/tests/data/uspto_heldout.tsv \
        path/to/1976_Sep2016_USPTOgrants_smiles.rsmi \
        > crates/predict/tests/data/uspto_fit.tsv

The test file, which is measured only at the end of a plan, is:

    uv run --with rdkit python -I crates/predict/tests/data/uspto_sample.py \
        --unselected --seed 20261226 --count 4000 \
        --exclude crates/predict/tests/data/uspto.tsv \
        --exclude crates/predict/tests/data/uspto_unselected.tsv \
        --exclude crates/predict/tests/data/uspto_heldout.tsv \
        --exclude crates/predict/tests/data/uspto_fit.tsv \
        path/to/1976_Sep2016_USPTOgrants_smiles.rsmi \
        > crates/predict/tests/data/uspto_test.tsv

The commands above do not take a reaction whose product is a salt, such as
an amine hydrochloride. With the option --salts, --unselected takes only
these reactions. A product is a salt if it has two or more fragments and one
of them is not in COUNTERIONS and has carbon. This fragment is the product
of the row. Its charges are removed if a proton can remove them, so an
ammonium ion is the amine and a carboxylate is the acid. A phosphonium ion
or a quaternary ammonium ion keeps its charge. The sample is:

    uv run --with rdkit python -I crates/predict/tests/data/uspto_sample.py \
        --unselected --salts --seed 20261227 --count 4000 \
        path/to/1976_Sep2016_USPTOgrants_smiles.rsmi \
        > crates/predict/tests/data/uspto_salts.tsv
"""
import argparse
import itertools
import random
import sys

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

SEED = 20261216
PER_RULE = 30
# The number of reactions that the script tries before it stops.
LIMIT = 600_000
# The number of reactions that the option --unselected writes.
UNSELECTED = 1000

# The forward templates of NAMED_REACTIONS in crates/predict/src/named.rs,
# in the same order. The test uspto.rs checks that the file is equal to the
# table, and writes it with MM_BLESS=1.
TEMPLATES = "crates/predict/tests/data/templates.tsv"

# The acids and the anions with carbon that form a salt with a product:
# trifluoroacetic, formic, acetic, oxalic, maleic or fumaric,
# methanesulfonic and p-toluenesulfonic acid. The SMILES have no stereo.
COUNTERIONS = {
    Chem.CanonSmiles(smiles)
    for smiles in (
        "OC(=O)C(F)(F)F", "[O-]C(=O)C(F)(F)F", "OC=O", "[O-]C=O",
        "CC(=O)O", "CC(=O)[O-]", "OC(=O)C(=O)O", "OC(=O)C(=O)[O-]",
        "[O-]C(=O)C(=O)[O-]", "OC(=O)C=CC(=O)O", "OC(=O)C=CC(=O)[O-]",
        "CS(=O)(=O)O", "CS(=O)(=O)[O-]",
        "Cc1ccc(S(=O)(=O)O)cc1", "Cc1ccc(S(=O)(=O)[O-])cc1",
    )
}


def rules():
    """Returns the name and the forward template of each rule, from
    TEMPLATES."""
    with open(TEMPLATES) as file:
        return [
            tuple(line.rstrip("\n").split("\t"))
            for line in file
            if not line.startswith("#")
        ]


def fragment_groups(extension):
    """Returns the groups of fragment indices of a CXSMILES extension such
    as "|f:2.3,5.6|"."""
    groups = []
    for part in extension.strip("|").split(","):
        if part.startswith("f:"):
            part = part[2:]
        if part and all(index.isdigit() for index in part.split(".")):
            groups.append([int(index) for index in part.split(".")])
    return groups


def split_reaction(line):
    """Returns the reactants, agents and products of a reaction SMILES,
    each a list of SMILES with the grouped fragments joined."""
    text, _, extension = line.partition(" ")
    sections = text.split(">")
    if len(sections) != 3:
        return None
    pieces = [[s for s in section.split(".") if s] for section in sections]
    flat = [(role, s) for role, section in enumerate(pieces) for s in section]
    groups = fragment_groups(extension) if extension.startswith("|") else []
    grouped = {index for group in groups for index in group}
    molecules = [[], [], []]
    for group in groups:
        if any(index >= len(flat) for index in group):
            return None
        roles = {flat[index][0] for index in group}
        if len(roles) != 1:
            return None
        molecules[roles.pop()].append(".".join(flat[index][1] for index in group))
    for index, (role, smiles) in enumerate(flat):
        if index not in grouped:
            molecules[role].append(smiles)
    return molecules


def map_numbers(mol):
    """Returns the set of the atom map numbers of `mol` that are not 0."""
    return {atom.GetAtomMapNum() for atom in mol.GetAtoms()} - {0}


def plain(mol, isomeric=True):
    """Returns the canonical SMILES of a copy of `mol` with no atom maps."""
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(0)
    return Chem.MolToSmiles(copy, isomericSmiles=isomeric)


def solution_parts(mol):
    """Returns the fragments of a reagent if each fragment is neutral, and
    otherwise the reagent. A group of neutral fragments is a solution, such
    as TFA in dichloromethane. A group with charges is a salt."""
    parts = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    if len(parts) > 1 and all(Chem.GetFormalCharge(part) == 0 for part in parts):
        return list(parts)
    return [mol]


def products_of(reaction, molecules):
    """Returns the canonical SMILES, with no stereo, of each product of
    each outcome of `reaction` on each assignment of distinct molecules to
    its reactant templates."""
    count = reaction.GetNumReactantTemplates()
    found = set()
    for chosen in itertools.permutations(molecules, count):
        for outcome in reaction.RunReactants(chosen, 1000):
            for product in outcome:
                try:
                    Chem.SanitizeMol(product)
                    found.add(plain(product, isomeric=False))
                except Exception:
                    # A product that RDKit cannot sanitise is not a valid
                    # molecule. It cannot be the recorded product.
                    continue
    return found


def salt_product(products):
    """Returns the product of a reaction whose products are the fragments of
    one salt, as an RDKit molecule with its atom maps, or None if the
    products are not one salt."""
    fragments = [
        Chem.MolFromSmiles(smiles)
        for product in products
        for smiles in product.split(".")
    ]
    if len(fragments) < 2 or None in fragments:
        return None
    organic = [
        fragment
        for fragment in fragments
        if any(atom.GetAtomicNum() == 6 for atom in fragment.GetAtoms())
        and plain(fragment, isomeric=False) not in COUNTERIONS
    ]
    if len(organic) != 1:
        return None
    return rdMolStandardize.Uncharger().uncharge(organic[0])


def flask_of(line, salts=False):
    """Returns the mapped reactants, the reagents and the product of one
    line of the source file, each as RDKit molecules, or None. With `salts`,
    only a reaction that makes a salt has a result."""
    parts = split_reaction(line)
    if parts is None:
        return None
    reactants, agents, products = parts
    if salts:
        product = salt_product(products)
    elif len(products) != 1 or "." in products[0]:
        return None
    else:
        product = Chem.MolFromSmiles(products[0])
    if product is None or product.GetNumAtoms() > 60:
        return None
    wanted = map_numbers(product)
    molecules, reagents = [], []
    for smiles in reactants + agents:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        if map_numbers(mol) & wanted:
            molecules.append(mol)
        else:
            reagents.extend(solution_parts(mol))
    if not 1 <= len(molecules) <= 3:
        return None
    return molecules, reagents, product


def columns(molecules, reagents, product):
    """Returns the last three columns of a row."""
    return (
        " ".join(plain(mol) for mol in molecules),
        " ".join(plain(mol) for mol in reagents) or "-",
        plain(product),
    )


def select(line, reactions, full):
    """Returns the row for one line of the source file, or None."""
    flask = flask_of(line)
    if flask is None:
        return None
    molecules, reagents, product = flask
    target = plain(product, isomeric=False)
    stripped = [Chem.MolFromSmiles(plain(mol)) for mol in molecules]
    if any(mol is None for mol in stripped):
        return None
    for name, reaction in reactions:
        if name in full:
            continue
        if reaction.GetNumReactantTemplates() > len(stripped):
            continue
        if target in products_of(reaction, stripped):
            return (name, *columns(molecules, reagents, product))
    return None


def shuffled(path, seed=SEED):
    """Returns the lines of the source file in the order of `seed`, each
    with its line number and its fields."""
    with open(path, encoding="utf-8") as source:
        next(source)
        lines = [
            (number, line.rstrip("\n").split("\t"))
            for number, line in enumerate(source, start=2)
        ]
    random.Random(seed).shuffle(lines)
    return lines


def excluded(paths):
    """Returns the identifiers and the rows (molecules, reagents, product)
    of the files `paths`."""
    ids = set()
    rows = set()
    for path in paths:
        with open(path, encoding="utf-8") as table:
            for line in table:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                ids.add(fields[0])
                rows.add(tuple(fields[2:]))
    return ids, rows


def unselected(path, seed, count, exclude, salts=False):
    """Writes the first `count` reactions in the order of `seed` that have
    a flask and that are not in `exclude`, with no use of the rules.
    `exclude` is a pair of a set of identifiers and a set of rows. With
    `salts`, it writes only reactions that make a salt."""
    excluded_ids, excluded_rows = exclude
    seen = set()
    rows = []
    tried = 0
    for tried, (number, fields) in enumerate(shuffled(path, seed), start=1):
        if len(rows) == count:
            break
        if f"{fields[1]}:{number}" in excluded_ids:
            continue
        flask = flask_of(fields[0], salts)
        if flask is None:
            continue
        row = columns(*flask)
        if row in seen or row in excluded_rows:
            continue
        seen.add(row)
        rows.append((f"{fields[1]}:{number}", "-", *row))
    skipped = f"; {len(excluded_ids)} reactions excluded" if excluded_ids else ""
    kind = "a flask and a salt as the product" if salts else "a flask"
    print(f"# RDKit {rdkit.__version__}; seed {seed}; the first {count} reactions with {kind}; no rule selects them{skipped}")
    for row in sorted(rows):
        print("\t".join(row))
    print(f"{tried - 1} tried, {len(rows)} kept", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--unselected", action="store_true")
    parser.add_argument("--salts", action="store_true")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--count", type=int, default=UNSELECTED)
    parser.add_argument("--exclude", action="append", default=[])
    parser.add_argument("source")
    arguments = parser.parse_args()
    if arguments.unselected:
        unselected(
            arguments.source,
            arguments.seed,
            arguments.count,
            excluded(arguments.exclude),
            arguments.salts,
        )
        return
    lines = shuffled(arguments.source)
    templates = rules()
    reactions = []
    for name, smarts in templates:
        reaction = AllChem.ReactionFromSmarts(smarts)
        reaction.Initialize()
        reactions.append((name, reaction))
    counts = {name: 0 for name, _ in templates}
    full = set()
    seen = set()
    rows = []
    for tried, (number, fields) in enumerate(lines[:LIMIT]):
        if len(full) == len(templates):
            break
        if tried % 20000 == 0:
            print(f"{tried} tried, {len(rows)} kept", file=sys.stderr)
        row = select(fields[0], reactions, full)
        if row is None or row[1:] in seen:
            continue
        seen.add(row[1:])
        name = row[0]
        counts[name] += 1
        if counts[name] == PER_RULE:
            full.add(name)
        rows.append((f"{fields[1]}:{number}", *row))

    print(f"# RDKit {rdkit.__version__}; seed {SEED}; at most {PER_RULE} for each rule")
    order = {name: index for index, (name, _) in enumerate(templates)}
    for row in sorted(rows, key=lambda row: (order[row[1]], row[0])):
        print("\t".join(row))
    for name, count in counts.items():
        print(f"{name}: {count}", file=sys.stderr)


if __name__ == "__main__":
    main()
