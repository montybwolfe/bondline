# Audit of from_smiles() and the Mol edit helpers on real molecules (1.2.0): an SN2 whose leaving group carries the
# wedge (the usual textbook drawing) keeps its stereo, inverted: release() remembers the wedge and join() in the same
# step puts the nucleophile on the other face (a ring carbon: where the group left, hash for wedge; a chain: on the
# Walden line, the rest mirrored); in a later step (an SN1's cation) nothing is remembered. A transition metal with
# four bonds in no ring is drawn square (cisplatin), cis or trans as an @SP1-3 tag says, unless that would tangle
# bulky ligands; CoordGen's note on a dative bond no longer reaches stderr.
from bondline import *
import os, tempfile

def cip(m, k):
    r = stereo_report(m, quiet=True); a = m[k]
    return r["atoms"].get(a, "unspecified" if a in r.get("unspecified", []) else "-")

def sn2(smi, c, lg, name):
    m = from_smiles(smi); st = m.copy(); oh = from_smiles("[OH-:1]"); st.attack(oh.map(1), st[c])
    S = Scene(Style()); S.curly(st.map(1).lp(), st[c]); S.curly((st[c], st[lg]), st[lg])
    p = st.copy(); br = p.release(p[lg], p[c]); br.atoms[0].charge = -1
    bd = p.join(p.map(1), p[c]); p.map(1).charge = 0
    S.row([st, S.arrow(), p, br]); S.save(name + ".png", dpi=150)
    print(f"{name}: {cip(m, c)} -> {cip(p, c)}; C-O {bd.style}, narrow end on C {bd.a is p[c]}; "
          f"C-O at {ang(p.map(1).xy - p[c].xy) % 360:.0f} deg, C-Br was at {ang(st[lg].xy - st[c].xy) % 360:.0f} deg")
    S.check(); S.validate(st, p)

print("== SN2, the wedge on the leaving group")
sn2("CC(C)C[C@@H](Br)C(=O)OC", 4, 5, "sn2_chain")          # chain: mirrored rest, the wedge kept on the new bond
sn2("C[C@H]1CC[C@@H](Br)CC1", 4, 5, "sn2_ring")              # ring: cis -> trans, OH hashed where Br was
sn2("CC[C@@H](C)Br", 2, 4, "sn2_plain_lg")                   # wedge on the methyl (unchanged: Walden mirror)
m = from_smiles("C[C@H]1CC[C@@H](Br)CC1"); st = m.copy(); oh = from_smiles("[OH-:1]"); st.attack(oh.map(1), st[4])
p = st.copy(); p.release(p[5], p[4]); bd = p.join(p.map(1), p[4], style="wedge")
print("asked style kept:", bd.style, "| an SN1's next step:", end=" ")
q = st.copy(); q.release(q[5], q[4]); q2 = q.copy(); bd = q2.join(q2.map(1), q2[4]); print(bd.style)

print("== four-coordinate metals")
def sq(smi):
    m = from_smiles(smi); M = next(a for a in m.atoms if a.label in ("Pt", "Pd", "Au", "Rh", "Ni"))
    th = sorted(round(ang(n.xy - M.xy)) % 360 for n in m.nbrs(M))
    cl = [round(ang(n.xy - M.xy)) % 360 for n in m.nbrs(M) if n.label == "Cl"]
    return m, f"{smi}: bonds at {th}" + (f", Cl-M-Cl {abs(adiff(*cl)):.0f} deg" if len(cl) == 2 else "")
S = Scene(Style()); ms = []
for smi in ("[NH3][Pt]([NH3])(Cl)Cl", "Cl[Pt@SP1](Cl)([NH3])[NH3]", "Cl[Pt@SP2](Cl)([NH3])[NH3]", "Cl[Au-](Cl)(Cl)Cl",
            "c1ccc(cc1)[Pd](Br)(<-P(C)(C)C)<-P(C)(C)C", "CC1=CC(C)=O[Cu]2(O1)OC(C)=CC(C)=O2"):
    m, s = sq(smi) if "Cu" not in smi else (from_smiles(smi), smi + ": a chelate, left to the layout"); ms.append(m); print(s)
w = from_smiles("Cl[Rh](<-P(c1ccccc1)(c1ccccc1)c1ccccc1)(<-P(c1ccccc1)(c1ccccc1)c1ccccc1)<-P(c1ccccc1)(c1ccccc1)c1ccccc1")
Rh = next(a for a in w.atoms if a.label == "Rh")
print("Wilkinson's, left as laid out (squared, its PPh3s would cross): bonds at", sorted(round(ang(n.xy - Rh.xy)) % 360 for n in w.nbrs(Rh)))
S.row(ms[:4]); S.save("metals.png", dpi=150); S.check()

fd, path = tempfile.mkstemp(); keep = os.dup(2); os.dup2(fd, 2)
try: from_smiles("[NH3][Pt]([NH3])(Cl)Cl")
finally: os.dup2(keep, 2); os.close(keep); os.close(fd)
print("stderr from a dative SMILES:", repr(open(path).read())); os.remove(path)
