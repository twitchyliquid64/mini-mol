"""Runs the Molecular Transformer (Schwaller et al., ACS Cent. Sci. 2019, 5,
1572) on reactions of the USPTO files, for a comparison with mm-predict.

The script needs three things that are not in git. The licence of the
weights is not stated, so do not commit them or the output of the model:

- the checkpoint MIT_mixed_augm_model_average_20.pt, from
  https://ibm.box.com/v/MolecularTransformerModels (experiments.zip);
- the folder MIT_mixed of https://ibm.box.com/v/MolecularTransformerData;
- the claims of mm-predict, from the ignored test the_claim_of_each_row.

Run it from the repository root in an environment with torch, numpy and
rdkit:

    python -I uspto_transformer.py gate CHECKPOINT MIT_mixed
    python -I uspto_transformer.py predict CHECKPOINT ROWS.tsv OUT.tsv
    python -I uspto_transformer.py compare CLAIMS FILE ROWS.tsv OUT.tsv MIT_mixed
    python -I uspto_transformer.py missed NO_CLAIM.tsv ROWS.tsv OUT.tsv

`gate` measures the top-1 accuracy on a sample of the test split of the
model. The paper gives 88.6% for this input format. `predict` writes the
identifier, the probability and the product of each row. The input is the
molecules and the reagents of the row as one mixture with no stereo,
because the training set has almost no stereo.

`compare` prints only counts, so it can read the held-out file and the test
file. CLAIMS is the output of the_claim_of_each_row, and FILE is
`unselected`, `heldout` or `test`. A row is clean if its product is not a
product of the training split or of the validation split of the model. Most clean rows are in no split of the
model, and both programs have a lower score on them. The clean rows of the
test split are also counted alone. A product is right if it is the
recorded product with no stereo. A first step of mm-predict is counted
separately, because the model has no such count.

`missed` prints the lines of NO_CLAIM.tsv, the output of the test
the_rows_with_no_claim, for which the model is right. uspto_coverage.py
groups them by their changed bonds. Use it only on uspto_unselected.tsv.

The checkpoint is a pickle file. The script reads it with an unpickler that
permits only tensors and plain containers, so it runs no code of the file.
"""
import collections
import math
import multiprocessing
import pickle
import random
import re
import sys
import types

import torch
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

TOKEN = re.compile(
    r"(\[[^\]]+]|Br?|Cl?|N|O|S|P|F|I|b|c|n|o|s|p|\(|\)|\.|=|#|-|\+|\\|\/|:|~|@|\?|>|\*|\$|\%[0-9]{2}|[0-9])"
)
UNKNOWN, PAD, START, END = 0, 1, 2, 3
HEADS = 8
LAYERS = 4
BEAM = 5
MOST_TOKENS = 200
GATE_ROWS = 1500


class Stub:
    """Stands for a class that the unpickler does not permit."""

    def __init__(self, *args, **kwargs):
        pass

    def __setstate__(self, state):
        self.state = state


class Restricted(pickle.Unpickler):
    def find_class(self, module, name):
        if module == "collections" and name in ("OrderedDict", "Counter"):
            return getattr(collections, name)
        if (module, name) == ("collections", "defaultdict"):
            return lambda *args: collections.defaultdict(int)
        if module == "torch._utils" and name.startswith("_rebuild_tensor"):
            return getattr(torch._utils, name)
        if module == "torch" and name.endswith("Storage"):
            return getattr(torch, name)
        return type(name, (Stub,), {})


def read_checkpoint(path):
    """Returns the weights and the list of tokens."""
    restricted = types.SimpleNamespace(
        Unpickler=Restricted,
        load=lambda file, **options: Restricted(file, **options).load(),
        __name__="restricted",
    )
    saved = torch.load(
        path, map_location="cpu", pickle_module=restricted, weights_only=False
    )
    weights = {k: v for k, v in saved["model"].items() if not k.endswith(".mask")}
    weights |= {f"generator.{k}": v for k, v in saved["generator"].items()}
    vocabulary = dict(saved["vocab"])["src"]
    state = getattr(vocabulary, "state", vocabulary.__dict__)
    return weights, state["itos"]


class Transformer:
    """The forward pass of the encoder and the decoder of OpenNMT-py 0.4.1,
    with a normalisation layer before each sublayer."""

    def __init__(self, path, device):
        weights, self.tokens = read_checkpoint(path)
        self.index = {token: i for i, token in enumerate(self.tokens)}
        self.w = {k: v.to(device) for k, v in weights.items()}
        self.device = device

    def linear(self, name, x):
        return torch.nn.functional.linear(
            x, self.w[name + ".weight"], self.w[name + ".bias"]
        )

    def norm(self, name, x):
        mean, sd = x.mean(-1, keepdim=True), x.std(-1, keepdim=True)
        return self.w[name + ".a_2"] * (x - mean) / (sd + 1e-6) + self.w[name + ".b_2"]

    def split(self, x):
        return x.view(x.shape[0], x.shape[1], HEADS, -1).transpose(1, 2)

    def attend(self, name, query, key, value, mask):
        query = self.split(self.linear(name + ".linear_query", query))
        scores = query @ key.transpose(2, 3) / math.sqrt(query.shape[-1])
        if mask is not None:
            scores = scores.masked_fill(mask, -1e18)
        mixed = (scores.softmax(-1) @ value).transpose(1, 2).flatten(2)
        return self.linear(name + ".final_linear", mixed)

    def keys(self, name, x):
        return (
            self.split(self.linear(name + ".linear_keys", x)),
            self.split(self.linear(name + ".linear_values", x)),
        )

    def feed(self, name, x):
        inner = self.linear(name + ".w_1", self.norm(name + ".layer_norm", x)).relu()
        return x + self.linear(name + ".w_2", inner)

    def embed(self, side, tokens, start):
        table = self.w[f"{side}.embeddings.make_embedding.emb_luts.0.weight"]
        places = self.w[f"{side}.embeddings.make_embedding.pe.pe"][:, 0]
        x = table[tokens] * math.sqrt(table.shape[1])
        return x + places[start : start + tokens.shape[1]]

    def encode(self, tokens):
        mask = (tokens == PAD)[:, None, None, :]
        x = self.embed("encoder", tokens, 0)
        for i in range(LAYERS):
            layer = f"encoder.transformer.{i}"
            y = self.norm(layer + ".layer_norm", x)
            name = layer + ".self_attn"
            x = x + self.attend(name, y, *self.keys(name, y), mask)
            x = self.feed(layer + ".feed_forward", x)
        return self.norm("encoder.layer_norm", x), mask

    def step(self, tokens, place, cache, memory, mask):
        """Returns the log-probabilities of the next token. `cache` has the
        keys and the values of the earlier tokens, and is changed."""
        x = self.embed("decoder", tokens[:, None], place)
        for i in range(LAYERS):
            layer = f"decoder.transformer_layers.{i}"
            y = self.norm(layer + ".layer_norm_1", x)
            new = self.keys(layer + ".self_attn", y)
            if cache[i] is not None:
                new = tuple(torch.cat(pair, 2) for pair in zip(cache[i], new))
            cache[i] = new
            x = x + self.attend(layer + ".self_attn", y, *new, None)
            y = self.norm(layer + ".layer_norm_2", x)
            x = x + self.attend(layer + ".context_attn", y, *memory[i], mask)
            x = self.feed(layer + ".feed_forward", x)
        x = self.norm("decoder.layer_norm", x[:, 0])
        return self.linear("generator.0", x).log_softmax(-1)

    @torch.no_grad()
    def translate(self, texts):
        """Returns the best product of each of `texts` and its probability,
        by a beam search with no length penalty. A text is a list of
        tokens."""
        count = len(texts)
        longest = max(map(len, texts))
        source = torch.full((count, longest), PAD)
        for row, text in enumerate(texts):
            source[row, : len(text)] = torch.tensor(
                [self.index.get(token, UNKNOWN) for token in text]
            )
        encoded, mask = self.encode(source.to(self.device))
        encoded = encoded.repeat_interleave(BEAM, 0)
        mask = mask.repeat_interleave(BEAM, 0)
        memory = [
            self.keys(f"decoder.transformer_layers.{i}.context_attn", encoded)
            for i in range(LAYERS)
        ]
        cache = [None] * LAYERS
        base = torch.arange(count, device=self.device)[:, None] * BEAM
        # The first step starts from one beam, so that the beams differ.
        scores = torch.full((count, BEAM), -1e9, device=self.device)
        scores[:, 0] = 0
        paths = torch.full((count * BEAM, 1), START, device=self.device)
        best = torch.full((count,), -1e9, device=self.device)
        found = [[] for _ in range(count)]
        for place in range(MOST_TOKENS):
            logs = self.step(paths[:, -1], place, cache, memory, mask)
            size = logs.shape[1]
            totals = (scores.view(-1, 1) + logs).view(count, -1)
            scores, chosen = totals.topk(BEAM, 1)
            origin = (base + chosen // size).view(-1)
            token = (chosen % size).view(-1)
            paths = torch.cat([paths[origin], token[:, None]], 1)
            cache = [tuple(part[origin] for part in pair) for pair in cache]
            ended = (token == END).view(count, BEAM)
            top, which = scores.masked_fill(~ended, -1e9).max(1)
            for row in (top > best).nonzero().flatten().tolist():
                best[row] = top[row]
                found[row] = paths[row * BEAM + which[row], 1:-1].tolist()
            scores = scores.masked_fill(ended, -1e9)
            # A longer path has a lower score, so no path can become better.
            if (scores.max(1).values <= best).all():
                break
        return [
            ("".join(self.tokens[i] for i in path), math.exp(score))
            for path, score in zip(found, best.tolist())
        ]

    def translate_all(self, texts, batch=64):
        """Returns the result of each of `texts`, in order. Texts of a
        similar length are in one batch."""
        order = sorted(range(len(texts)), key=lambda i: len(texts[i]))
        results = [None] * len(texts)
        for start in range(0, len(order), batch):
            part = order[start : start + batch]
            for i, result in zip(part, self.translate([texts[i] for i in part])):
                results[i] = result
            print(f"{start + len(part)} of {len(order)}", file=sys.stderr, end="\r")
        return results


def flat(smiles):
    """Returns the canonical SMILES with no stereo, or None."""
    molecule = Chem.MolFromSmiles(smiles)
    return molecule and Chem.MolToSmiles(molecule, isomericSmiles=False)


def mixture(row):
    """Returns the tokens of the molecules and the reagents of `row`, or
    None if RDKit does not read them."""
    parts = " ".join(column for column in row[2:4] if column != "-")
    text = flat(parts.replace(" ", "."))
    return text and TOKEN.findall(text)


def read_rows(path):
    with open(path, encoding="utf-8") as table:
        return [
            line.rstrip("\n").split("\t") for line in table if not line.startswith("#")
        ]


def flat_all(texts):
    """Returns `flat` of each of `texts`, from all the processors."""
    with multiprocessing.Pool() as pool:
        return pool.map(flat, texts, chunksize=2000)


def report(name, rows):
    """Prints the counts of `rows`, each a tuple of the claim of mm-predict,
    whether the model is right, and the probability of the model."""
    count = len(rows)
    model = sum(right for _, right, _ in rows)
    claimed = [row for row in rows if row[0] != "none"]
    ours = collections.Counter(claim for claim, _, _ in rows)
    good = ours["right"] + ours["first_step"]
    print(f"\n{name}: {count} rows")
    print(f"  all rows: mm-predict right {ours['right']} ({ours['right'] / count:.3f}), "
          f"first step {ours['first_step']}; model right {model} ({model / count:.3f})")
    if not claimed:
        return
    on_claims = sum(right for _, right, _ in claimed)
    print(f"  on the {len(claimed)} claims: mm-predict right {ours['right'] / len(claimed):.3f} "
          f"({good / len(claimed):.3f} with first steps), model right {on_claims / len(claimed):.3f}")
    surest = sorted(rows, key=lambda row: -row[2])[: len(claimed)]
    print(f"  on the {len(claimed)} surest rows of the model: model right "
          f"{sum(right for _, right, _ in surest) / len(surest):.3f}, "
          f"least probability {surest[-1][2]:.3f}")
    print("  claim        model right  model wrong")
    for claim in ("right", "first_step", "wrong", "none"):
        part = [right for name, right, _ in rows if name == claim]
        print(f"  {claim:<12} {sum(part):>11}  {len(part) - sum(part):>11}")


def compare(claims, file, rows, out, split):
    with open(claims, encoding="utf-8") as lines:
        fields = [line.rstrip("\n").split("\t") for line in lines]
    claim_of = {f[2]: f[3] for f in fields if f[0] == "claim" and f[1] == file}
    found = {row[0]: (float(row[1]), row[2]) for row in read_rows(out)}

    def products(part):
        with open(f"{split}/tgt-{part}.txt") as target:
            return set(flat_all(list(set(target.read().replace(" ", "").splitlines()))))

    seen = products("train") | products("val")
    tested = products("test") - seen
    kept = [row for row in read_rows(rows) if row[0] in claim_of and row[0] in found]
    wanted = [flat(row[4]) for row in kept]
    results = [
        (claim_of[row[0]], flat(found[row[0]][1]) == want, found[row[0]][0])
        for row, want in zip(kept, wanted)
    ]
    report(f"{file}, all rows", results)
    report(
        f"{file}, clean rows",
        [result for result, want in zip(results, wanted) if want not in seen],
    )
    report(
        f"{file}, rows of the test split of the model",
        [result for result, want in zip(results, wanted) if want in tested],
    )


def missed(no_claim, rows, out):
    found = {row[0]: row[2] for row in read_rows(out)}
    right = {
        row[0]
        for row in read_rows(rows)
        if row[0] in found and flat(found[row[0]]) == flat(row[4])
    }
    for row in read_rows(no_claim):
        if row[0] in right:
            print("\t".join(row))


def main():
    if sys.argv[1] == "missed":
        missed(*sys.argv[2:])
        return
    if sys.argv[1] == "compare":
        compare(*sys.argv[2:])
        return
    mode, checkpoint, *paths = sys.argv[1:]
    device = "mps" if torch.backends.mps.is_available() else "cpu"
    model = Transformer(checkpoint, device)
    if mode == "gate":
        with open(f"{paths[0]}/src-test.txt") as source:
            sources = source.read().splitlines()
        with open(f"{paths[0]}/tgt-test.txt") as target:
            targets = target.read().splitlines()
        rows = random.Random(0).sample(range(len(sources)), GATE_ROWS)
        results = model.translate_all([sources[i].split() for i in rows])
        right = [
            flat(result[0]) == flat(targets[i].replace(" ", ""))
            for i, result in zip(rows, results)
        ]
        share = sum(right) / len(right)
        error = math.sqrt(share * (1 - share) / len(right))
        print(f"top-1 {share:.3f} ± {error:.3f} on {len(right)} rows")
        return
    rows = [(row[0], mixture(row)) for row in read_rows(paths[0])]
    readable = [(name, text) for name, text in rows if text]
    results = model.translate_all([text for _, text in readable])
    with open(paths[1], "w", encoding="utf-8") as out:
        for (name, _), (product, probability) in zip(readable, results):
            out.write(f"{name}\t{probability:.6f}\t{product}\n")
    print(f"{len(rows)} rows, {len(readable)} readable")


if __name__ == "__main__":
    main()
