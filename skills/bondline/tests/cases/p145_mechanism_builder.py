# S.mechanism(): a mechanism from its species and curly arrows alone, so placement, lone pairs, H atoms, charges and
# by-products come from the engine (24 Dec 2026: carbonic acid drawn differently in every chat). The same mechanism with its
# atoms listed, numbered and its arrows written in another order must come out the same, pixel for pixel.
import contextlib, hashlib, io, random, re
from bondline import *
from rdkit import Chem
HY = dict(kind="<->")
T = {"carbonic_acid": ("O=[C:1]=[O:2].[OH2:3].[OH2:4]", "3>1; 1=2>2", "4>H3; H3-3>3", "2>H4; H4-4>4"),
     "saponification": ("C[C:1](=[O:2])[O:3]C.[OH-:4]", "4>1; 1=2>2", "2>2-1; 1-3>3", "3>H4; H4-4>4"),
     "sn1": ("C[C:1](C)(C)[Br:2].[OH2:3].[OH2:4]", "1-2>2", "3>1", "4>H3; H3-3>3"),
     "bromination": ("C[CH:1]=[CH2:2].[Br:3][Br:4]", "1=2>3; 3>1; 3-4>4", "4>1; 1-3>3"),
     "nitration": ("[cH:1]1[cH:2]cccc1.O=[N+:3]=[O:4].[OH2:5]", "2=1>3; 3=4>4", "5>H1; H1-1>1-2"),
     "diels_alder": ("[CH2:1]=[CH:2][CH:3]=[CH2:4].[CH2:5]=[CH:6]C(=O)OC", "1=2>2-3; 3=4>5; 5=6>1"),
     "claisen": ("[CH2:1]=[CH:2][O:3][CH2:4][CH:5]=[CH2:6]", ("3-4>4-5; 5=6>1; 1=2>2-3", dict(above="Δ"))),
     "dieckmann": ("COC(=O)[CH2:1]CCC[C:2](=[O:3])[O:4]C.[O-:5]C", "5>H1; H1-1>1", "1>2; 2=3>3", "3>3-2; 2-4>4"),
     "chlorination": ("[CH4:1].[Cl:2]", "2~>2-H1; 1-H1~>2-H1; 1-H1~>1"),
     "enolate": ("[CH2-:1][C:2](=[O:3])C", ("1>2; 2=3>3", HY)),
     "phenoxide": ("[O-:1][c:2]1[cH:3][cH:4][cH:5][cH:6][cH:7]1", ("1>2; 2=3>3", HY), ("3>4; 4=5>5", HY))}

def rewrite(sp, st, seed):
    r = random.Random(seed); ps = Chem.SmilesParserParams(); ps.removeHs = False
    nums = sorted({int(x) for x in re.findall(r":(\d+)\]", sp)}); new = nums[:]; r.shuffle(new); mp = dict(zip(nums, new)); fr = []
    for f in sp.split("."):
        m = Chem.MolFromSmiles(f, ps)
        for x in m.GetAtoms():
            if x.GetAtomMapNum(): x.SetAtomMapNum(mp[x.GetAtomMapNum()])
        o = list(range(m.GetNumAtoms())); r.shuffle(o); fr.append(Chem.MolToSmiles(Chem.RenumberAtoms(m, o), canonical=False))
    rest = fr[1:]; r.shuffle(rest)
    def arrows(t):
        t = t.split("; "); r.shuffle(t); return re.sub(r"\d+", lambda q: str(mp[int(q[0])]), "; ".join(t))
    return ".".join(fr[:1] + rest), [arrows(s) if isinstance(s, str) else (arrows(s[0]), s[1]) for s in st]

for nm, (sp, *st) in T.items():
    print("==", nm); S = Scene(Style()); its = S.mechanism(sp, *st); print(S.save(nm + ".png", dpi=200)); S.check(); hs = set()
    for seed in (0, 1):
        sp2, st2 = rewrite(sp, st, seed) if seed else (sp, st)
        with contextlib.redirect_stdout(io.StringIO()): S = Scene(Style()); S.mechanism(sp2, *st2); S.save("_again.png", dpi=80)
        hs.add(hashlib.md5(open("_again.png", "rb").read()).hexdigest())
    print("rewritten, the same picture:", len(hs) == 1)
os.remove("_again.png")

print("== lone pairs"); S = Scene(Style(lone_pairs="used")); it = S.mechanism(*T["carbonic_acid"]); S.check(quiet=True)
print("lone_pairs='used': pairs drawn in the first step:", sum(len(a.lps) for a in it[0].atoms), "| by default:", end=" ")
S = Scene(Style()); it = S.mechanism(*T["carbonic_acid"]); S.check(quiet=True); print(sum(len(a.lps) + sum(getattr(l, "fill", False) and 0 for l in a.lps) for a in it[0].atoms))

print("== what it says when the arrows are wrong")
for sp, *st in (("C[C:1](=[O:2])C.[OH-:3]", "3>1"), ("C[C:1](=[O:2])C.[OH-:3]", "3>1; 1=2>9"), ("C[C:1](=[O:2])C.[OH-:3]", "3->1"),
                ("C[C:1](=[O:2])C.[OH-:3].[NH3:4]", "3>1; 1=2>2"), ("C[C:1](=[O:2])C.[OH-:3]", "1>3"),
                ("[CH:1]1=[CH:2][CH:3]=[CH:4]C1.[CH2:5]=[CH2:6]", "1=2>2-3; 3=4>5; 5=6>1"),
                (r"[CH2:1]=[CH:2][CH:3]=[CH2:4].C/[CH:5]=[CH:6]/C", "1=2>2-3; 3=4>5; 5=6>1")):
    try: Scene(Style()).mechanism(sp, *st); print("  drawn:", st)
    except ValueError as e: print("  ValueError:", str(e)[:170])
