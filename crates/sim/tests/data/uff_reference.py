import sys, random
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as H
smiles = ["CC","CCO","C=CC","c1ccccc1","CC(N)=O","CC(=O)O","CN","CSC","C=CC=C","Cc1ccccc1","NCC(=O)O","c1ccncc1","CC(C)=O","CSSC","OO","C#CC","C[C@H](N)C(=O)O","COP(=O)(O)O","CS(C)=O","c1cc[nH]c1","C1CC1","CCl","N#CC","C[N+](C)(C)C","CC(=O)[O-]"]
out=[]
for smi in smiles:
    m=Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=7)
    # Knock every atom a little out of place, so that no term sits at its minimum.
    rng=random.Random(11)
    conf=m.GetConformer()
    for a in m.GetAtoms():
        p=conf.GetAtomPosition(a.GetIdx())
        conf.SetAtomPosition(a.GetIdx(), (p.x+rng.uniform(-.12,.12), p.y+rng.uniform(-.12,.12), p.z+rng.uniform(-.12,.12)))
    ff=H.UFFGetMoleculeForceField(m, vdwThresh=1000.0, ignoreInterfragInteractions=False)
    e=ff.CalcEnergy(); g=ff.CalcGrad()
    conf=m.GetConformer()
    out.append(f"molecule {smi} {m.GetNumAtoms()} {m.GetNumBonds()} {e!r}")
    for a in m.GetAtoms():
        p=conf.GetAtomPosition(a.GetIdx())
        out.append(f"atom {a.GetSymbol()} {a.GetFormalCharge()} {p.x!r} {p.y!r} {p.z!r} {g[3*a.GetIdx()]!r} {g[3*a.GetIdx()+1]!r} {g[3*a.GetIdx()+2]!r}")
    Chem.Kekulize(m, clearAromaticFlags=False)
    for b in m.GetBonds():
        out.append(f"bond {b.GetBeginAtomIdx()} {b.GetEndAtomIdx()} {int(b.GetBondTypeAsDouble())} {int(b.GetIsAromatic())}")
open(sys.argv[1],'w').write("\n".join(out)+"\n")
