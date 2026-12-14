# Guards, text and labels, clean-up round: attach() refuses a bond style it cannot draw before it adds the atom (no stray
# atom after the ValueError), as pointer(side=) and wiggle(at=) refuse theirs at call time; rotate() turns the directions
# deprotonate(), protonate() and attack() remember; protonate() with its acceptor's standard direction blocked takes the
# nearest clear turn (as deprotonate() does) instead of laying the acid over the structure; a lone X2 (no bonds) is a
# dihalogen X₂ as in text, while a bonded X2 stays a numbered X²; a prime after a group (Ar', R', CO2R', R1') draws as a
# prime ′, in labels and in text, while an apostrophe in prose (Clayden's, 5'-) stays; a one-bond isotope label (¹³CH₃,
# H¹⁸O) whose mass number would take its bond from a bare vertex slides out along the bond until the bond shows.
from bondline import *
from bondline import _typo

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

print("== API guards")
def bad_style():
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 0)
    try: m.attach(c, None, "C", style="bold-ish")
    except ValueError as e: return f"{e}; atoms {len(m.atoms)}"
run("attach(style='bold-ish')", bad_style)
def guards():
    S = Scene(Style()); m = Mol(); a = m.atom("C", (0, 0)); b = m.attach(a, 0); out = []
    for f in (lambda: S.pointer(a, "x", side="up"), lambda: S.wiggle((a, b), at=1.5)):
        try: f(); out.append("accepted")
        except ValueError as e: out.append(str(e).split(":")[0])
    return out
run("pointer(side='up'), wiggle(at=1.5)", guards)
def turned():
    m = Mol(); o = m.atom("O", (0, 0)); m.attach(o, 90, "H"); m.attach(o, 210)
    m.protonate(acid("Cl"), o); t0 = o._prot_t; m.rotate(90)
    return f"{t0:.0f} -> {o._prot_t % 360:.0f} deg"
run("rotate(90) turns protonate()'s direction", turned)

print("== protonate(): the acceptor's standard direction blocked by its own chain")
S = Scene(Style())
m = Mol(); o = m.atom("O", (0, 0)); m.attach(o, 90, "H"); c = m.attach(o, 210)
for t in (270, 330, 30, 330, 30): c = m.attach(c, t)
ts = from_smiles("Cc1ccc(S(=O)(=O)O[H])cc1", labels={0: "Me"}, abbrev=False, explicit_h=True)
H = [x for x in ts.atoms if x.label == "H"][0]
m.protonate(H, o); S.curly(o.lp(), H); S.row([m])
print("acid H at", round(ang(H.xy - o.xy)) % 360, "deg from the O"); print(S.save("protonate.png", dpi=200)); S.check()

print("== text and labels: X2, primes")
t = lambda *ss: " | ".join(_typo(x, chem=True) for x in ss)
print("text:", t("X2", "R'", "Ar'", "R1'", "CO2R'", "NR'2", "R'CHO", "CO2R′", "pKa'", "Clayden's", "5'-OH"))
S = Scene(Style()); ms = []
x = Mol(); x.atom("X2", (0, 0)); ms.append(x)
x = Mol(); c = x.atom("C", (0, 0)); x.attach(c, 0, "X2"); x.attach(c, 180, "X1"); ms.append(x)
for lab in ("Ar'", "CO2R'", "R1'"):
    x = Mol(); c = x.atom("C", (0, 0)); x.attach(c, 150); x.attach(c, 30, lab); ms.append(x)
S.row(ms); print(S.save("labels.png", dpi=300)); S.check()

print("== isotope labels bonded from the mass number's side (a bare vertex above)")
S = Scene(Style()); ms = []
for lab in ("13CH3", "18OH", "18O"):
    x = Mol(); c = x.atom("C", (0, 0)); x.attach(c, 90); i = x.attach(c, -30, lab)
    if lab == "18O": x.attach(i, 30)                         # (in a chain it cannot slide: check() still says so)
    ms.append(x)
S.row(ms); print(S.save("isotopes.png", dpi=300))
print("bond lengths:", [f"{norm(x.atoms[2].xy - x.atoms[0].xy):.2f}" for x in ms]); S.check()
