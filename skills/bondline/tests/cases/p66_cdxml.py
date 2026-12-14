# ChemDraw export (save("fig.cdxml"), save_cdxml()): structures as ChemDraw fragments (elements, H counts, charges,
# radicals, wedges, double-bond sides, contracted labels with their atoms inside), charges, radicals and lone pairs as
# ChemDraw symbols tied to their atoms, curly arrows as arc arrows tied to their source and target (one whose shaft is
# not a single arc, such as the bond-to-O arrow and the fishhooks here, as a curve), reaction arrows as ChemDraw
# arrows, text as text and everything else as drawn. Checked: the file reads back (RDKit's ChemDraw
# reader) as the molecules to_molfile() writes, every reference points at an object in the file, nothing is drawn
# twice, the export is deterministic and leaves the PNG unchanged.
import io, re, contextlib, hashlib, os
import xml.etree.ElementTree as ET
from bondline import *
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

def png_sha(S, name):
    S.save(name); return hashlib.sha256(open(name, "rb").read()).hexdigest()

def read_back(x):
    """Molecules in the file (RDKit's ChemDraw reader where it has one), as sorted canonical SMILES of each piece."""
    with contextlib.redirect_stderr(io.StringIO()):
        try:
            from rdkit.Chem import rdChemDraw
            ms = rdChemDraw.MolsFromChemDrawBlock(x)
        except ImportError:
            ms = Chem.MolsFromCDXML(x)
    out = []
    for m in ms:
        if m is None: continue
        m = Chem.RWMol(m)                                                  # hydrogen bonds join no molecules
        for b in [b for b in m.GetBonds() if b.GetBondType() in (Chem.BondType.HYDROGEN, Chem.BondType.UNSPECIFIED, Chem.BondType.ZERO)][::-1]:
            m.RemoveBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        m = Chem.RemoveHs(m.GetMol(), sanitize=False); Chem.SanitizeMol(m)
        out += [Chem.MolToSmiles(f) for f in Chem.GetMolFrags(m, asMols=True)]
    return sorted(out)

def molfile_smiles(S):
    out = []
    for m in S.mols:
        rm = Chem.MolFromMolBlock(to_molfile(m), removeHs=True)
        out += [Chem.MolToSmiles(f) for f in Chem.GetMolFrags(rm, asMols=True)]
    return sorted(out)

def report(S, name):
    before = png_sha(S, name + ".png")
    wh = S.save(name + ".cdxml"); x = open(name + ".cdxml", encoding="utf-8").read()
    after = png_sha(S, name + ".png")
    root = ET.fromstring(x.encode())
    tags = {}
    for e in root.iter(): tags[e.tag] = tags.get(e.tag, 0) + 1
    ids = {e.get("id"): e.tag for e in root.iter() if e.get("id")}
    refs = [(e.tag, k, e.get(k)) for e in root.iter() for k in ("ArrowSource", "ArrowTarget", "B", "E", "object") if e.get(k)]
    dangling = [r for r in refs if r[2] not in ids]
    tied = sorted(f"{e.get('ArrowheadHead')}:{ids.get(e.get('ArrowSource'), '-')}->{ids.get(e.get('ArrowTarget'), '-')}"
                  for e in root.iter("arrow") if e.get("AngularSize"))
    print(f"== {name}: {wh[0]:.1f} x {wh[1]:.1f} pt (as the PNG), ids unique {len(ids) == sum(1 for e in root.iter() if e.get('id'))},"
          f" dangling references {len(dangling)}, same text as save_cdxml() {x == S.save_cdxml()}, PNG unchanged {before == after}")
    print("   objects:", ", ".join(f"{k} {tags[k]}" for k in sorted(tags) if k not in ("s", "color", "font")))
    print("   nodes:", ", ".join(sorted({f"{n.get('NodeType', 'Element')}" for n in root.iter("n")})),
          "| bonds:", ", ".join(sorted({f"{b.get('Order', '1')}/{b.get('Display', 'Solid')}" for b in root.iter("b")})))
    print("   symbols:", ", ".join(sorted(f"{g.get('SymbolType')}->{g.find('represent').get('attribute')}" for g in root.iter("graphic")
                                        if g.get("GraphicType") == "Symbol")) or "none")
    if tied: print("   curly arrows (head: source -> target):", ", ".join(tied))
    print("   reaction arrows:", ", ".join(sorted(" ".join(f"{k}={e.get(k)}" for k in ("ArrowheadHead", "ArrowheadTail", "NoGo", "ArrowShaftSpacing", "LineType") if e.get(k))
                                             for e in root.iter("arrow") if not e.get("AngularSize"))) or "none")
    print("   text:", " | ".join("".join(s.text or "" for s in t.iter("s")) for t in root.iter("t") if t.get("LabelJustification") is None))
    rb, mf = read_back(x), molfile_smiles(S)
    print("   read back:", rb)
    print("   same molecules as to_molfile():", rb == mf, "" if rb == mf else mf)

print("== a polar mechanism: lone pairs, charges, curly arrows from a pair and from a bond")
S = Scene(Style())
s1 = Mol(); c = s1.atom("C", (0, 0), name="C"); s1.attach(c, 210, "Me"); s1.attach(c, 90, "O", 2, name="Oc")
Or = s1.attach(c, 330, "O", name="Or"); s1.attach(Or, 30, "Me")
oh = hydroxide(explicit=True); s1.attack(oh, c); S.curly(oh.key.lp(), c); S.curly((c, s1["Oc"]), s1["Oc"])
s2 = s1.copy(); s2.join(s2["C"], s2.atoms[-2]); s2.atoms[-2].charge = 0; s2.find(s2["C"], s2["Oc"]).order = 1; s2["Oc"].charge = -1
s2["Oc"].add_lps(3)
S.row([s1, S.arrow(above="H_2O", below="20 °C"), s2])
report(S, "mechanism")

print("== a scheme: wedges, a contracted ester and amide, conditions, an equilibrium, a two-step and a crossed arrow")
S = Scene(Style())
a = from_smiles("C[C@H](N)C(=O)OC", abbrev=True); b = from_smiles("C[C@H](NC(=O)C)C(=O)OC", abbrev=True)
c3 = from_smiles("CC(=O)C"); d = from_smiles("CC(O)=C")
S.row([a, S.arrow(above="Ac_2O", below="Et_3N, CH_2Cl_2"), b], y=0)
S.row([c3, S.arrow(kind="<=>"), d, S.arrow(kind="->>"), from_smiles("CC(=O)CBr"), S.arrow(kind="-/->"), from_smiles("C=CC=O")], y=-4)
report(S, "scheme")

print("== radicals and fishhooks, a coloured structure, hetero colours, a dashed partial bond")
S = Scene(Style(hetero=True))
m = Mol(); br = m.atom("Br", (0, 0), name="Br1"); m.attach(br, 0, "Br", name="Br2", length=1.3, free=True)
S.fish((m["Br1"], m["Br2"]), m["Br1"]); S.fish((m["Br1"], m["Br2"]), m["Br2"])
r = Mol(); x = r.atom("CH3", (0, 0)); x.radical = True
ts = Mol(); o = ts.atom("O", (0, 0)); h = ts.attach(o, 0, "H"); n = ts.attach(h, 0, "N", style="dash")
r.color("#1F4FD1")
S.row([m, S.arrow(above="hν"), r, "+", ts])
report(S, "radicals")
