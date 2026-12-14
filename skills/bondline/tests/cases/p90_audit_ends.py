# Audit of the 1.2.0 arrow ends, SN2 helpers and atom-map handles. An arrow end on a single bond at a centred C=O's
# carbon sits at the middle of the line as drawn (that line stops at the C=O's near line, a trim made after the arrows
# are placed); the t printed is along the drawn line (0.5 the middle). In an SN2 by attack()/release()/join(),
# attack() comes in anti to the better leaving group of two (CHFClBr: Br), so join() inverts the centre (it drew
# retention, R -> R, coming in anti to Cl). An [H:3] with a map number stays drawn, so map(3) is a handle for it.
import numpy as np
from bondline import *

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def t_on(b, X):
    p, q = b._vis; v = q - p; return round(float((np.asarray(X) - p) @ v / (v @ v)), 2)

print("== arrow ends at a centred C=O, on the drawn line")
def carbanion(deg):                   # the carbanion's pair into its own C-C(=O) bond: the head at the middle
    S = Scene(Style()); m = from_smiles("C[C:1](=[O:2])[CH-:3]C"); m.rotate(deg)
    c = S.curly(m.map(3), Mid(m.map(3), m.map(1))); S.curly((m.map(1), m.map(2)), m.map(2))
    S.row([m]); S.save(f"carbanion_{deg}.png", dpi=150)
    return f"head t {t_on(m.find(m.map(3), m.map(1)), c._P)}, check {len(S.check(quiet=True))}"
run("carbanion", lambda: carbanion(0))
def enolisation():                    # C-H into the CH2-C(=O) bond
    S = Scene(Style()); m = from_smiles("[H:3][CH2:1][C:4](=[O:2])C"); oh = m.deprotonate(hydroxide(), m.map(3))
    S.curly(oh.lp(), m.map(3)); c = S.curly((m.map(1), m.map(3)), (m.map(1), m.map(4))); S.curly((m.map(4), m.map(2)), m.map(2))
    S.row([m]); S.save("enolisation.png", dpi=150)
    return f"head t {t_on(m.find(m.map(1), m.map(4)), c._P)}, check {len(S.check(quiet=True))}"
run("enolisation", enolisation)
def acyl():                           # the C-Cl of an acyl chloride onto Cl: the tail from the middle
    S = Scene(Style()); m = from_smiles("C[C:1](=O)[Cl:2]"); c = S.curly((m.map(1), m.map(2)), m.map(2))
    S.row([m]); S.save("acyl.png", dpi=150)
    return f"tail t {t_on(m.find(m.map(1), m.map(2)), c._T)}, check {len(S.check(quiet=True))}"
run("acyl chloride C-Cl", acyl)

print("== SN2: inverted")
def cip(m, a):
    r = stereo_report(m, quiet=True); return r["atoms"].get(a, "unspecified")
def sn2(smi):
    m = from_smiles(smi); st = m.copy(); st.attack(from_smiles("[OH-:1]").map(1), st.map(2))
    off = abs(adiff(ang(st.map(1).xy - st.map(2).xy), ang(st.map(3).xy - st.map(2).xy) + 180))
    S = Scene(Style()); S.curly(st.map(1).lp(), st.map(2)); S.curly((st.map(2), st.map(3)), st.map(3))
    p = st.copy(); br = p.release(p.map(3), p.map(2)); br.atoms[0].charge = -1; p.join(p.map(1), p.map(2)); p.map(1).charge = 0
    S.row([st, S.arrow(), p, br]); S.save("sn2_" + str(len(smi)) + ".png", dpi=150)
    return f"{cip(m, m.map(2))} -> {cip(p, p.map(2))}; attack {off:.0f} deg off anti; check {len(S.check(quiet=True))}"
run("F[C@:2](Cl)([Br:3])C", lambda: sn2("F[C@:2](Cl)([Br:3])C"))      # Br and Cl: anti to Br
run("F[C@H:2](Cl)[Br:3]", lambda: sn2("F[C@H:2](Cl)[Br:3]"))          # two halides: anti to Br, not Cl

print("== a mapped H stays drawn")
run("[H:3][CH2:1]C(=O)C", lambda: [(a.label, a.mapno) for a in from_smiles("[H:3][CH2:1]C(=O)C").atoms])
run("[H][C@@](C)(O)CC (no map: implicit)", lambda: [a.label for a in from_smiles("[H][C@@](C)(O)CC").atoms])
run("[H:3]C with explicit_h=True", lambda: [(a.label, a.mapno) for a in from_smiles("[H:3]C([H])O", explicit_h=True).atoms])
