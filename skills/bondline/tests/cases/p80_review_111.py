# The independent review of 1.1.1's last-day fixes (chemistry, drawing, figures, arrows). A labelled donor of a dative
# bond (PPh3->Pd, Et3N->Pd, a pyridine N) exports as its atoms in to_rdkit() and the ChemDraw file: the dative bond uses
# none of its donor's valence, as RDKit and check() count it (it was read as a fifth bond and left a dummy *). A read
# carbene's pair that a dative bond took (NHC->Pd) is its own again when unbond() breaks that bond, so the freed carbene
# keeps its formula and exports as one (it came back as the CH2 of an imidazoline). An oxo atom's further O's go on the
# atom while it has room (PO3: P(=O)(O)O), so a phosphate or phosphonate dianion label exports (it read O=POO, a
# peroxide). The anion rule still leaves a label the rule cannot read unread (*), never a charged centre or a peroxide.
# Pinned here too, which no case held: a lone pair whose arrow goes into its own bond stays out of a bond angle under
# 180 deg while a wider side is free (the aryl diazohydroxide's N, as the lead kept it at 1.1.1), and label_formula()
# reads a D or T before an alkyl prefix (NDiPr). One line per fix, which changes if the fix is undone.
import re
from bondline import *
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
smi = lambda m: Chem.MolToSmiles(to_rdkit(m)[0])

print("== a labelled donor's dative bond takes none of its valence: the donor exports as its atoms (to_rdkit, CDXML)")
out = []
for d, acc in (("PPh3", "Pd"), ("NEt3", "Pd"), ("P(OMe)3", "Rh")):
    m = Mol(); D = m.atom(d, (0, 0)); A = m.atom(acc, (2.0, 0)); m.join(D, A, style="dative")
    S = Scene(Style()); S.row([m]); x = S.save_cdxml()
    out.append(f"{d}->{acc} {smi(m)} cdxml {'fragment' if 'NodeType=\"Fragment\"' in x else 'none'}")
py = from_smiles("c1ccncc1"); M = py.atom("Cu", (4, 0)); py.join(py[3], M, style="dative"); out.append(f"pyridine->Cu {smi(py)}")
print("  ", " | ".join(out))

print("== an NHC's pair given to a dative bond comes back when unbond() breaks it (ligand loss): formula and export kept")
m = from_smiles("CN1C=CN(C)[C]1"); pd = Mol(); P = pd.atom("Pd", (4, 0)); m.merge(pd); m.dock(P, m[6], 0)
x = m.copy(); X = next(a for a in x.atoms if a.label == "Pd"); x.join(x[6], X, style="dative")
y = x.copy(); y.unbond(y[6], next(a for a in y.atoms if a.label == "Pd"))
S = Scene(Style()); S.row([x, y]); S.curly((x[6], X), x[6])
print(f"   bound: pairs {len(x[6].lps)} {hill(formula(x)[0])} {smi(x)} | freed: pairs {len(y[6].lps)} {hill(formula(y)[0])} "
      f"{smi(y)} | validate {S.validate(x, y, quiet=True) or 'OK'}")
z = from_smiles("C[N]"); R = z.atom("Rh", (3, 0)); z.join(z[1], R, style="dative"); n0 = len(z[1].lps); z.unbond(z[1], R)
print(f"   nitrene->Rh pairs {n0}, freed {len(z[1].lps)} {smi(z)}")

print("== an oxo atom's other O's sit on it while it has room: phosphate and phosphonate labels read; the anion rule's")
print("   guards keep an unreadable one unread (sulfinate SO2-, CO2 2-), not a charged centre or a peroxide")
out = []
for lab, q in (("OPO3", -2), ("PO3", -2), ("OPO3H", -1), ("PO3H2", 0), ("OP(O)(OH)2", 0), ("CO3", -1), ("SO2", -1), ("CO2", -2)):
    m = Mol(); a = m.atom(lab, (1, 0)); a.charge = q; m.attach(a, 180, "C"); out.append(f"{lab}{q:+d} {smi(m)}")
print("  ", " | ".join(out))

print("== a pair into its own bond stays out of a bond angle under 180 deg (Ar-N=N-OH2+, N's pair into N=N), turned 0-180")
def azo(deg):
    S = Scene(Style()); e = from_smiles("[OH2+]/N=N/c1ccccc1", align=(3, 2, 30)); e.rotate(deg); n1, n2 = e[2], e[1]
    lp = n1.lp(); S.curly(lp, (n1, n2)); S.curly((n2, e[0]), e[0]); S.row([e]); S.save("azo.png", dpi=100)
    lo, hi = sorted(ang(x.xy - n1.xy) for x in e.nbrs(n1)); w = (hi - lo) % 360
    lo, w = (lo, w) if w < 180 else (hi, 360 - w)
    return (lp.angle - lo) % 360 < w
print("   pair inside the Ar-N=N angle:", [azo(d) for d in (0, 30, 90, 180)])
print("== label_formula(): a D before an alkyl prefix is deuterium:", {k: hill(label_formula(k)) for k in ("NDiPr", "ODtBu")})
