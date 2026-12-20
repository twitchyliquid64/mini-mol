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
"""
import argparse
import itertools
import random
import sys

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

SEED = 20261216
PER_RULE = 30
# The number of reactions that the script tries before it stops.
LIMIT = 600_000
# The number of reactions that the option --unselected writes.
UNSELECTED = 1000

# The forward templates of NAMED_REACTIONS in crates/predict/src/named.rs,
# in the same order. The test uspto.rs checks that each line is equal to
# the table.
RULES = [
    ("amide coupling", r"[CX3;!$(C(=O)(O)[!#6]):1](=[O:2])[OX2H1:8].[NX3;H1,H2;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):3]>>[C:1](=[O:2])[N:3].[O:8]"),
    ("Fischer esterification", r"[CX3;!$(C(=O)(O)[!#6]):1](=[O:2])[OX2H1:8].[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3].[O:8]"),
    ("Steglich esterification", r"[CX3;!$(C(=O)(O)[!#6]):1](=[O:2])[OX2H1:8].[OX2H1;$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3].[O:8]"),
    ("sulfonamide formation", r"[#6:5][S:1](=[O:2])(=[O:3])[Cl:6].[NX3;H1,H2;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):4]>>[#6:5][S:1](=[O:2])(=[O:3])[N:4].[Cl:6]"),
    ("Suzuki coupling", r"[c:1][B:3]([O:4])[O:5].[c:2][Br,I:6]>>[c:1]-[c:2].[*:6][B:3]([O:4])[O:5]"),
    ("Sonogashira coupling", r"[c:1][I,Br:4].[CH:2]#[C:3]>>[c:1]-[C:2]#[C:3].[*:4]"),
    ("Buchwald–Hartwig amination", r"[c:1][Br,I:3].[NX3;H1,H2;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):2]>>[c:1]-[N:2].[*:3]"),
    ("reductive amination", r"[NX3;H1,H2;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):1].[CX3;!$(C[!#6;!#1]):2](=[O:4])[#6:3]>>[N:1][C:2][#6:3].[O:4]"),
    ("Williamson ether synthesis", r"[c:1][OX2H1:2].[CH2;!$(C=*):3][Br,I:4]>>[c:1][O:2][C:3].[*:4]"),
    ("CuAAC click reaction", r"[#6:6][N:1]=[N+:5]=[N-:4].[CH:2]#[C:3][#6:7]>>[#6:6][N+0:1]1[CH:2]=[C:3]([#6:7])[N+0:4]=[N+0:5]1"),
    ("ester hydrolysis", r"[#6:4][C:1](=[O:2])[O:3][CH3,$([CH2][CH3]):5]>>[#6:4][C:1](=[O:2])O.[O:3][C:5]"),
    ("Boc deprotection", r"[N;!a:1][C:2](=[O:3])[O:4][C:5]([CH3:6])([CH3:7])[CH3:8]>>[N:1].[O:3]=[C:2]=[O:4].[C:5](=[C:6])([C:7])[C:8]"),
    ("carbonyl reduction", r"[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2]>>[#6:3][C:1][O:2]"),
    ("nitro reduction", r"[c:1][N+:2](=[O:3])[O-:4]>>[c:1][N+0:2].[O:3].[O+0:4]"),
    ("ester reduction", r"[#6:3][C:1](=[O:2])!@[O:4][#6:5]>>[#6:3][C:1][O:2].[O:4][#6:5]"),
    ("amide reduction", r"[#6:3][C:1](=[O:4])[NX3:2]>>[#6:3][C:1][N:2].[O:4]"),
    ("carboxylic acid reduction", r"[#6:3][C:1](=[O:2])[OX2H1:4]>>[#6:3][C:1][O:2].[O:4]"),
    ("addition of HBr", r"[C:1]=[C:2].[BrH1:3]>>[C:1]-[C:2]-[Br:3]"),
    ("hydroboration–oxidation", r"[C:1]=[C:2].[BH3:3]>>[C:1]-[C:2]-[OH].[B:3](O)(O)O"),
    ("aromatic bromination", r"[cH:1].[Br:2][Br:3]>>[c:1]-[Br:2].[Br:3]"),
    ("aromatic bromination of an activated ring", r"[cH;$(c1:a(-[$([OX2H1]),$([OX1-]),$([OX2][CX4]),$([NX3;!a;!$(N[#6,#16]=[#7,#8,#16])])]):a:a:a:a1),$(c1:a:a(-[$([OX2H1]),$([OX1-]),$([OX2][CX4]),$([NX3;!a;!$(N[#6,#16]=[#7,#8,#16])])]):a:a:a1),$(c1:a:a:a(-[$([OX2H1]),$([OX1-]),$([OX2][CX4]),$([NX3;!a;!$(N[#6,#16]=[#7,#8,#16])])]):a:a1),$(c1[nX3,o,s]ccc1),$(c1c[nX3,o,s]cc1):1].[Br:2][Br:3]>>[c:1]-[Br:2].[Br:3]"),
    ("aromatic nitration", r"[cH:1].[OX2H1:5][N+:2](=[O:3])[O-:4]>>[c:1]-[N+:2](=[O:3])[O-:4].[O:5]"),
    ("SN2 substitution", r"[CX4:1][Cl,Br,I,$([OX2]S(=O)(=O)[#6]):3].[O-&!$([O-][#7+])&!$([O-]S(=O)=O)&!$([O-]P=O)&!$([O-]C(=O)[CX4][NX4+]),S-,N-,C-,Cl-,Br-,I-:2]>>[C:1]-[+0:2].[-:3]"),
    ("E2 elimination", r"[CX4;!H0:3][CX4:1][Cl,Br,I,$([OX2]S(=O)(=O)[#6]):4].[O-,N-;!$(*~[#6,#7,#15,#16]=O):2]>>[C:3]=[C:1].[+0:2].[-:4]"),
    ("addition of HCl", r"[C:1]=[C:2].[ClH1:3]>>[C:1]-[C:2]-[Cl:3]"),
    ("halogen addition", r"[C:1]=[C:2].[Cl,Br,I:3]-[Cl,Br,I:4]>>[*:3]-[C:1]-[C:2]-[*:4]"),
    ("alkene hydrogenation", r"[C:1]=[C:2]>>[C:1]-[C:2]"),
    ("alkene hydration", r"[C:1]=[C:2].[OH2:3]>>[C:1]-[C:2]-[O:3]"),
    ("dihydroxylation", r"[C:1]=[C:2]>>[OH]-[C:1]-[C:2]-[OH]"),
    ("epoxidation", r"[C:1]=[C:2]>>[C:1]1-[C:2]-O-1"),
    ("radical halogenation", r"[CX4;!H0:1].[Cl,Br:2]-[Cl,Br:3]>>[C:1]-[*:2].[*:3]"),
    ("oxidation to an aldehyde", r"[#6:3][CH2:1][OX2H1:2]>>[#6:3][C:1]=[O:2]"),
    ("oxidation to a carboxylic acid", r"[#6:3][CH2:1][OX2H1:2]>>[#6:3][C:1](=[O:2])-O"),
    ("oxidation to a ketone", r"[#6:3][CH1:1]([#6:4])[OX2H1:2]>>[#6:3][C:1]([#6:4])=[O:2]"),
    ("aldehyde oxidation", r"[#6:3][CH1:1]=[O:2]>>[#6:3][C:1](=[O:2])-O"),
    ("alcohol dehydration", r"[CX4;!H0:3][CX4:1][OX2H1:4]>>[C:3]=[C:1].[O:4]"),
    ("alkyl halide from an alcohol and HX", r"[CX4:1][OX2H1:3].[Cl,Br,I;H1:2]>>[C:1]-[*:2].[O:3]"),
    ("alkyl halide from an alcohol and SOCl2 or PX", r"[CX4:1][OX2H1:3].[Cl,Br:2][$([SX3](=O)Cl),PX3,PX5:4]>>[C:1]-[*:2].[O:3][*:4]"),
    ("amine alkylation", r"[CX4;!$(C([Cl,Br,I])[Cl,Br,I]):1][Cl,Br,I,$([OX2]S(=O)(=O)[#6]):3].[NX3;!H0;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]);!$([NH2]c:n):2]>>[C:1]-[N:2].[*:3]"),
    ("N-acylation", r"[CX3:1](=[O:2])[Cl,$([OX2]([CX3]=O)[CX3]=O):4].[NX3;H1,H2,H3;+0;!a;!$(N[#6,#16,#15]=[#8,#16,#7]):3]>>[C:1](=[O:2])[N:3].[*:4]"),
    ("O-acylation", r"[CX3:1](=[O:2])[Cl,$([OX2]([CX3]=O)[CX3]=O):4].[OX2;H1,H2;$([OH2]),$(O[#6;!$(C=[O,S,N])]):3]>>[C:1](=[O:2])[O:3].[*:4]"),
    ("acid-catalysed ester hydrolysis", r"[#6:4][C:1](=[O:2])[O:3][CX4:5].[OH2:6]>>[#6:4][C:1](=[O:2])[O:6].[C:5][O:3]"),
    ("cyanohydrin formation", r"[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[CH1:4]#[N:5]>>[#6:3][C:1](-[O:2])-[C:4]#[N:5]"),
    ("Grignard addition", r"[#6:3][CX3;!$(C[!#6;!#1]):1]=[O:2].[#6:4][Mg:5]>>[#6:3][C:1](-[O:2])-[#6:4].O[Mg:5]"),
    ("Friedel–Crafts alkylation", r"[cH:1].[CX4:2][Cl,Br:3]>>[c:1]-[C:2].[*:3]"),
    ("Friedel–Crafts acylation", r"[cH:1].[CX3:2](=[O:3])[Cl:4]>>[c:1]-[C:2]=[O:3].[Cl:4]"),
    ("imine formation", r"[#6:4][CX3;!$(C[!#6;!#1]);!$(C(=O)C=O);!$(C(=O)[#6]C=O);!$(C(=O)C=C[OH]);!$(C(=O)[CX4][Cl,Br,I]):1]=[O:5].[NX3;H2;+0;!$(N[#6,#16]=[O,S,N]):3]>>[#6:4][C:1]=[N:3].[O:5]"),
    ("nitrile hydrolysis", r"[#6:3][C:1]#[N:4]>>[#6:3][C:1](=O)-O.[N:4]"),
    ("amide hydrolysis", r"[#6:3][C:1](=[O:2])!@[NX3:4]>>[#6:3][C:1](=[O:2])-O.[N:4]"),
    ("nitrile reduction", r"[#6:3][C:1]#[N:2]>>[#6:3][C:1]-[N:2]"),
    ("aromatic chlorination", r"[cH:1].[Cl:2][Cl:3]>>[c:1]-[Cl:2].[Cl:3]"),
    ("alkyne hydrogenation", r"[C:1]#[C:2]>>[C:1]-[C:2]"),
    ("Grignard carboxylation", r"[O:1]=[C:2]=[O:3].[#6:4][Mg:5]>>[O:1]=[C:2](-[O:3])-[#6:4].O[Mg:5]"),
    ("SN1 substitution", r"[CX4;H0,H1;!$(C([Cl,Br,I])[F,Cl,Br,I]):1][Cl,Br,I,$([OX2]S(=O)(=O)[#6]):3].[OX2;H1,H2;$([OH2]),$([OH][CX4]):2]>>[C:1]-[O:2].[*:3]"),
    ("Grignard addition to an ester", r"[#6:3][CX3:1](=[O:2])[OX2:6][#6:7].[#6:4][Mg:5]>>[#6:3][C:1](=[O:2])[#6:4].[#6:7][O:6][Mg:5]"),
    ("protonation of a Grignard reagent", r"[#6:1][Mg:2].[O,S;X2;!H0:3]>>[#6:1].[*:3][Mg:2]"),
    ("1,4-addition of HX to a diene", r"[C:1]=[C:2]-[C:3]=[C:4].[Cl,Br,I;H1:5]>>[C:1]-[C:2]=[C:3]-[C:4]-[*:5]"),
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


def flask_of(line):
    """Returns the mapped reactants, the reagents and the product of one
    line of the source file, each as RDKit molecules, or None."""
    parts = split_reaction(line)
    if parts is None:
        return None
    reactants, agents, products = parts
    if len(products) != 1 or "." in products[0]:
        return None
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


def unselected(path, seed, count, exclude):
    """Writes the first `count` reactions in the order of `seed` that have
    a flask and that are not in `exclude`, with no use of the rules.
    `exclude` is a pair of a set of identifiers and a set of rows."""
    excluded_ids, excluded_rows = exclude
    seen = set()
    rows = []
    tried = 0
    for tried, (number, fields) in enumerate(shuffled(path, seed), start=1):
        if len(rows) == count:
            break
        if f"{fields[1]}:{number}" in excluded_ids:
            continue
        flask = flask_of(fields[0])
        if flask is None:
            continue
        row = columns(*flask)
        if row in seen or row in excluded_rows:
            continue
        seen.add(row)
        rows.append((f"{fields[1]}:{number}", "-", *row))
    skipped = f"; {len(excluded_ids)} reactions excluded" if excluded_ids else ""
    print(f"# RDKit {rdkit.__version__}; seed {seed}; the first {count} reactions with a flask; no rule selects them{skipped}")
    for row in sorted(rows):
        print("\t".join(row))
    print(f"{tried - 1} tried, {len(rows)} kept", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--unselected", action="store_true")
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
        )
        return
    lines = shuffled(arguments.source)
    reactions = []
    for name, smarts in RULES:
        reaction = AllChem.ReactionFromSmarts(smarts)
        reaction.Initialize()
        reactions.append((name, reaction))
    counts = {name: 0 for name, _ in RULES}
    full = set()
    seen = set()
    rows = []
    for tried, (number, fields) in enumerate(lines[:LIMIT]):
        if len(full) == len(RULES):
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
    order = {name: index for index, (name, _) in enumerate(RULES)}
    for row in sorted(rows, key=lambda row: (order[row[1]], row[0])):
        print("\t".join(row))
    for name, count in counts.items():
        print(f"{name}: {count}", file=sys.stderr)


if __name__ == "__main__":
    main()
