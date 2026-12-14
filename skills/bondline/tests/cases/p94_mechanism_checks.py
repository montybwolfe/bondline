# check() reads each mechanism step's chemistry by itself: an arrow from an atom with nothing to give (H+, a
# carbocation), an atom over its octet once the arrows have moved (with the next step drawn), an arrow into an atom
# that can take nothing (no next step), unpaired fishhooks, and against the next step (as the row reads, arrows
# pointing either way) the bonds, charges and radicals the arrows give. Conventions are warnings ("chemistry notes"):
# atoms that vanish or appear with no arrow and no reaction-arrow text, H+ shorthand. S.partial() marks a step drawn
# short on purpose and S.override() silences a step or the whole figure (the user's call); dashed arrows, ->> (several
# steps) and steps with a metal are not compared. S.findings holds each finding with its atoms and arrows. Catalytic
# cycles: a named step against its stations' oxidation states. SN2 at a stereocentre drawn in both steps must invert.
from bondline import *

def report(S, name):
    S._build(); iss = S.check(quiet=True); _, warns = S._mechanism()
    print(f"== {name}: {len(iss)} issue(s), {len(warns)} note(s)")
    for x in iss + warns: print("  ", x)
    for f in S.findings: print("   finding:", f["severity"], [repr(a) for a in f["atoms"]], [S.curlies.index(c) for c in f["arrows"]])

def acetone():
    m = Mol(); c = m.atom("C", (0, 0), name="c"); m.attach(c, 210, name="me1"); m.attach(c, 330, name="me2")
    m.attach(c, 90, "O", 2, name="o"); return m

def hplus(m, name="h"):
    p = Mol(); h = p.atom("H", (0, 0), name=name); h.charge = 1; m.merge(p); m.dock(m[name], m["o"], 30, 2.0); return m

def proton(wrong):
    S = Scene(Style()); s1 = hplus(acetone())
    S.curly(s1["h"], s1["o"]) if wrong else S.curly(s1["o"].lp(), s1["h"])
    s2 = s1.copy(); s2.join(s2["o"], s2["h"]); s2["o"].charge = 1; s2["h"].charge = 0
    S.flow([s1, S.arrow(), s2]); return S

report(proton(False), "protonation")
report(proton(True), "protonation, arrow from H+")

def sn2(leaving=True, next_step=True, br_charge=-1, rxn="->"):
    S = Scene(Style()); m = from_smiles("CBr"); C, Br = m.atoms[0], m.atoms[1]; C.name, Br.name = "c", "br"
    oh = hydroxide(); oh.key.name = "o"; m.attack(oh, C); S.curly(m["o"].lp(), m["c"])
    if leaving: S.curly((m["c"], m["br"]), m["br"])
    if not next_step: S.row([m]); return S
    m2 = m.copy(); m2.join(m2["c"], m2["o"]); m2["o"].charge = 0; br = m2.release(m2["br"], m2["c"]); br["br"].charge = br_charge
    S.row([m, S.arrow(kind=rxn), m2, "+", br]); return S

report(sn2(), "SN2")
report(sn2(leaving=False), "SN2, no leaving-group arrow")
report(sn2(leaving=False, next_step=False), "SN2 attack alone (the C-Br arrow implied)")
report(sn2(br_charge=0), "SN2, bromide drawn neutral")
report(sn2(br_charge=0, rxn="->>"), "SN2 under ->> (several steps): not compared")

S = Scene(Style()); m = from_smiles("CC"); oh = hydroxide(); m.attack(oh, m.atoms[0]); S.curly(oh.key.lp(), m.atoms[0]); S.row([m])
report(S, "attack on ethane")

S = Scene(Style()); m = Mol(); c = m.atom("C", (0, 0)); c.charge = 1; m.attach(c, 90); m.attach(c, 210); m.attach(c, 330)
w = water(); m.attack(w, c); S.curly(c, w.key); S.row([m])
report(S, "arrow from a carbocation")

def br2(n):
    S = Scene(Style()); b = from_smiles("BrBr"); x, y = b.atoms; S.fish((x, y), x)
    if n == 2: S.fish((x, y), y)
    b2 = b.copy(); b2.unbond(b2[x], b2[y]); y2 = b2.split(b2[y]); b2[x].radical = True; y2[y].radical = True
    S.row([b, S.arrow(), b2, "+", y2]); return S

report(br2(2), "homolysis")
report(br2(1), "homolysis, one fishhook")

def loses_h(text, partial=False):
    S = Scene(Style()); m = from_smiles("CO"); o = m.atoms[1]; o.name = "o"
    so = Mol(); s = so.atom("S", (0, 0), name="s"); so.attach(s, 90, "O", 2, name="os"); so.attach(s, -30, "Cl"); so.attach(s, 210, "Cl")
    m.merge(so); m.attack(m["o"], m["s"]); S.curly(m["o"].lp(), m["s"]); S.curly((m["s"], m["os"]), m["os"])
    m2 = m.copy(); m2.join(m2["o"], m2["s"]); m2["o"].label = "O"; m2.find(m2["s"], m2["os"]).order = 1; m2["os"].charge = -1
    S.row([m, S.arrow(below=text), m2])
    if partial: S.partial(m)
    return S

report(loses_h("−H⁺"), "OH to O with −H⁺ written")
report(loses_h(None), "OH to O, nothing written")
report(loses_h(None, partial=True), "OH to O, step marked partial")

def gone(text=None, partial=False):        # a methyl vanishes with no arrow breaking its bond
    S = Scene(Style()); m = from_smiles("CC(=O)OC"); o = [a for a in m.atoms if a.label == "O"][0]
    oh = hydroxide(); m.attack(oh, m.atoms[1]); S.curly(oh.key.lp(), m.atoms[1]); S.curly((m.atoms[1], o), o)
    m2 = m.copy(); m2.join(m2[m.atoms[1]], m2[oh.key]); m2[oh.key].charge = 0; m2.find(m2[m.atoms[1]], m2[o]).order = 1
    m2[o].charge = -1; m2.remove(m2[m.atoms[4]])
    S.row([m, S.arrow(below=text), m2])
    if partial: S.partial(m2)
    return S

report(gone(), "a methyl vanishes")
report(gone("−CH3"), "a methyl vanishes, written on the arrow")
report(gone(partial=True), "a methyl vanishes, next step marked partial")

S = Scene(Style()); m = from_smiles("CBr")   # read right to left: the product is to the left of a <- arrow
C, Br = m.atoms; oh = hydroxide(); m.attack(oh, C)
S.curly(oh.key.lp(), C); S.curly((C, Br), Br)
m2 = m.copy(); m2.join(m2[C], m2[oh.key]); m2[oh.key].charge = 0; br = m2.release(m2[Br], m2[C]); br[Br].charge = -1
S.caption(m, "start")                      # (added first: the scene's own order is not the reading order)
S.row([m2, "+", br, S.arrow(kind="<-"), m])
report(S, "read right to left")

S = Scene(Style()); m = from_smiles("CC(C)=O"); o = m.atoms[3]; c = m.atoms[1]
nu = base("Nu"); m.attack(nu, c); S.curly(nu.key.lps[0], c, dashed=True); S.row([m])
report(S, "a dashed arrow (a path not taken) is not checked")

S = Scene(Style()); m = from_smiles("CC(C)=O"); h = m.attach(m[0], None, "H")
naoet = from_smiles("CC[O-].[Na+]"); b_ = m.deprotonate(naoet, h); S.curly(b_.lp(), h); S.row([m])
report(S, "a deprotonation shown alone (the C-H bond's arrow implied)")

def ov(which):
    S = sn2(leaving=False)
    m = S.mols[0]
    if which == "step": S.override(m)
    elif which == "figure": S.override()
    return S
report(ov("step"), "SN2 with no leaving-group arrow, the step overridden")
report(ov("figure"), "the same, the whole figure overridden")
S = ov("figure"); S.check()

def cycle(names):
    S = Scene(Style())
    c = S.cycle([("L_{n}Pd^{0}", 90), ("L_{n}Pd^{II}(Ar)X", -30), ("L_{n}Pd^{II}(Ar)R", 210)])
    for i, nm in enumerate(names): S.branch(c, i, nm, kind="step")
    return S
report(cycle(("oxidative addition", "transmetalation", "reductive elimination")), "Suzuki cycle")
report(cycle(("reductive elimination", "transmetalation", "oxidative\naddition")), "Suzuki cycle, steps named the wrong way round")
S = Scene(Style()); c = S.cycle([("Ni^0", 140), ("Ni^IX", 35), ("Ni^{III}", -40)]); S.branch(c, 0, "oxidative addition", kind="step")
report(S, "a station whose state cannot be read (Ni^IX) is skipped")

def walden(retain):
    S = Scene(Style())
    s1 = Mol(); c = s1.atom("C", (0, 0), name="c", show=True)
    s1.attach(c, 120, "Et", name="r3", length=1.4, free=True); s1.attach(c, 0, "Br", name="br", length=1.4, free=True)
    s1.stereo(c, s1.attach(c, 240, "Me", name="r2", length=1.4, free=True), "hash")
    s1.stereo(c, s1.attach(c, 300, "Ph", name="r1", length=1.4, free=True), "wedge")
    ho = hydroxide(); ho.key.name = "o"; s1.attack(ho, s1["c"])
    S.curly(s1["o"].lp(), s1["c"]); S.curly((s1["c"], s1["br"]), s1["br"])
    s2 = s1.copy(); br = s2.release(s2["br"], s2["c"]); br["br"].charge = -1
    for nm, d in (("r3", -60), ("r2", 60), ("r1", -60)): s2.swing(s2[nm], s2["c"], d)
    s2.join(s2["c"], s2["o"], angle=180); s2["o"].charge = 0
    if retain:
        for b in s2.bonds:
            if b.style in ("wedge", "hash"): b.style = {"wedge": "hash", "hash": "wedge"}[b.style]
    S.row([s1, S.arrow(), s2, "+", br]); return S
report(walden(False), "SN2 with inversion")
report(walden(True), "SN2 drawn with retention")
