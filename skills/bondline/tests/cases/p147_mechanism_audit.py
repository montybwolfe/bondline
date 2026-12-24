# The mechanism builder, audited (24 Dec 2026): an H that travels round a ring (mCPBA, an ene reaction, a decarboxylation),
# by-products and rings that close from an open chain, PPh3 as a label, a straight acylium, an ammonium's H clear of its
# bonds. The one-step ones are drawn again from another spelling, other map numbers and the arrows in another order and form (the
# aromatic Claisen, a ring of arrows with no first one, differed in the last digits): the pictures must be the same bytes.
import contextlib, io, random, re
from bondline import *
from rdkit import Chem
P3 = "(c1ccccc1)(c1ccccc1)c1ccccc1"
T = {"mcpba": ("C1CCC[CH:1]=[CH:2]1.[OH:3][O:4][C:5](=[O:6])c1cccc(Cl)c1", "2=1>3; 3-4>4-5; 5=6>H3; 3-H3>3-2"),
     "ene": ("[CH2:1]=[CH:2][CH3:3].[CH2:4]=[CH:5]C(=O)OC", "2=1>4; 4=5>H3; H3-3>3-2"),
     "decarboxylation": ("[O:1]=[C:2](C)[CH2:3][C:4](=[O:5])[OH:6]", "2=1>H6; H6-6>6-4; 4-3>3-2"),
     "cope_elimination": ("[O-:1][N+:2](C)(C)[CH2:3][CH2:4]CC", "1>H4; H4-4>4-3; 3-2>2"),
     "mpv": ("C[C:1](C)=[O:2].[OH:3][CH:4](C)C", "4-H4>1; 1=2>H3; H3-3>3-4"),
     "lactam": ("[NH2:1]CCCC[C:2](=[O:3])[O:4]C.[OH:5]C", "1>2; 2=3>3", "3>3-2; 2-4>4", "5>H1; H1-1>1"),
     "boc": ("C[NH2:1].CC(C)(C)O[C:2](=[O:3])[O:4]C(=O)OC(C)(C)C.[OH:5]C", "1>2; 2=3>3", "3>3-2; 2-4>4", "5>H1; H1-1>1"),
     "wittig": ("C[C:1](C)=[O:2].[CH2-:3][P+:4]" + P3, "3>1; 1=2>2", "2>4", "4-3>3-1; 2-1>2-4"),
     "wittig_ylene": ("C[C:1](C)=[O:2].[CH2:3]=[P:4]" + P3, "4=3>1; 1=2>4", "4-3>3-1; 2-1>2-4"),
     "appel": ("[P:1]" + P3 + ".[Br:2][C:3](Br)(Br)Br.C[OH:4]", "1>2; 2-3>3", "3>H4; H4-4>4", "4>1; 1-2>2"),
     "grignard": ("C[C:1](C)=[O:2].[CH3:3][Mg:4]Br", "3-4>1; 1=2>2"),
     "acylium": ("C[C:1](=[O:2])[Cl:3].[Al:4](Cl)(Cl)Cl", "3>4", "1-3>3", "2>2-1"),
     "methylation": ("C[NH:1]C.[CH3:2][I:3]", "1>2; 2-3>3"),
     "ring_ether": ("[O-:1]CC[CH2:7]c1cccc[c:2]1[CH2:8][Br:3]", "1>8; 8-3>3"),
     "aromatic_claisen": ("c1cc[cH:1][c:2]([O:3][CH2:4][CH:5]=[CH2:6])c1", "3-4>4-5; 5=6>1; 1=2>2-3")}

def rewrite(sp, st, seed):
    r = random.Random(seed); ps = Chem.SmilesParserParams(); ps.removeHs = False
    nums = sorted({int(x) for x in re.findall(r":(\d+)\]", sp)}); new = r.sample(range(1, 60), len(nums)); mp = dict(zip(nums, new)); fr = []
    for f in sp.split("."):
        m = Chem.MolFromSmiles(f, ps)
        for x in m.GetAtoms():
            if x.GetAtomMapNum(): x.SetAtomMapNum(mp[x.GetAtomMapNum()])
        o = list(range(m.GetNumAtoms())); r.shuffle(o); fr.append(Chem.MolToSmiles(Chem.RenumberAtoms(m, o), canonical=False))
    rest = fr[1:]; r.shuffle(rest); out = []
    for t in st:
        t = [re.sub(r"^(H?\d+)([-=])(H?\d+)>(\1|\3)$", r"\3\2\1>\4", a) for a in t.split("; ")]   # (3-4>4 as 4-3>4)
        r.shuffle(t); out.append(re.sub(r"\d+", lambda q: str(mp[int(q[0])]), "; ".join(t)))
    return ".".join(fr[:1] + rest), out

for nm, (sp, *st) in T.items():
    print("==", nm); S = Scene(Style()); S.mechanism(sp, *st); print(S.save(nm + ".png", dpi=170)); S.check(); a = open(nm + ".png", "rb").read()
    if len(st) > 1: continue
    s2, t2 = rewrite(sp, st, nm); S = Scene(Style()); S.mechanism(s2, *t2)
    with contextlib.redirect_stdout(io.StringIO()): S.save("_again.png", dpi=170)
    print("written another way, the same picture:", open("_again.png", "rb").read() == a)
print("== refusals")
for sp, st in (("[CH3:1][CH2:2][Br:3]", "H1-1>1-2; 2-3>H1"), ("[NH2:1][CH2:2][C:3](=[O:4])O", "2-H2>H1")):
    try: Scene(Style()).mechanism(sp, st); print("drawn", st)
    except ValueError as e: print("ValueError:", str(e)[:150])
print("== PPh3 in a scheme"); S = Scene(Style()); it = S.scheme(["CC=O", "C=P" + P3], "THF", ["CC=C", "O=P" + P3])
print(S.save("wittig_scheme.png", dpi=170)); S.check()
print("== an ammonium's H"); S = Scene(Style()); S.flow([from_smiles(s) for s in ("C[NH+](C)Cc1ccccc1", "CC[NH+](CC)CC", "OC(c1ccccc1)C[NH2+]C")], width_cm=12)
print(S.save("ammonium.png", dpi=170)); S.check()
