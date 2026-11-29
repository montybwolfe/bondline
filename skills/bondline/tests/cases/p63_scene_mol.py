# Scene and molecule fixes before 1.1.1: a curly arrow from a bare carbanion into its own C-C bond (the enolate's
# resonance arrow) keeps the charge in its usual place outside the chain's bend and arcs from it into the bond's middle
# (the charge was parked beside the bond and the arrow hooked from the vertex); its head, sent to Mid() of that bond, ends
# beside the bond as an arrow to the bond (a, b) does (it lay along the bond as for a new one, and at some turns the
# arrow left from the vertex across the other C-C bond), while an arrow to another molecule's atom
# still turns the charge to it; a cycle with branches inside that grows
# step by step is built in well under a second per save() again (each crowded build spent seconds testing the branch's
# curve against the arc's head point by point); protonate() takes the D or T of an acid from SMILES ([2H]O[2H], [3H]Cl)
# as it takes an H (it refused it: not a proton), docked with the acid's bond in line, as an H, also when the acid is
# passed whole ([2H]Cl); attack() with a D of BD4- keeps the B-D bond in line; deprotonate() of a D;
# check() holds only from_smiles()'s own drawing to the SMILES's E/Z, not a copy() redrawn as a later step (an E -> Z
# isomerisation drawn from copies was told to turn the product back into the E isomer); p49's Davis oxaziridine is the
# real (+)-(2R,8aS) isomer (O endo; its SMILES had the cage's C1 inverted, which no 3D structure has), and its drawing's
# wedges read back as that isomer; tidy() folds an H beside a D or T in the label (O(D)-H is HOD, drawn HOD, exported
# [2H]O; MeOD is read and exported too), and check()'s "fold it into the label (Mol.tidy())" note speaks only where
# tidy() folds (not on a protonated ether's MeO-H+).
import contextlib, io, time
import numpy as np
from bondline import *

def run(name, f):
    """One line per check; an exception prints as its own line, so one regression cannot hide the others."""
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

print("== a bare carbanion's arrow into its own bond: the charge stays outside the bend, the tail leaves the charge")
def enolate(smi, deg, png=None):
    S = Scene(Style()); m = from_smiles(smi); m.rotate(deg)
    ca = [a for a in m.atoms if a.charge == -1][0]
    c1 = [n for n in m.nbrs(ca) if any(x.label == "O" for x in m.nbrs(n))][0]
    o = [x for x in m.nbrs(c1) if x.label == "O"][0]
    cur = S.curly(ca, Mid(ca, c1)); S.curly((c1, o), o)
    S.row([m]); S.save(png or "enolate.png", dpi=150); iss = S.check(quiet=True)
    nb = sorted(ang(n.xy - ca.xy) % 360 for n in m.nbrs(ca)); t = ca._chg[2] % 360
    g = (nb[1] - nb[0]) % 360; lo, span = (nb[0], g) if g <= 180 else (nb[1], 360 - g)
    tail = np.linalg.norm(cur._pts[0] - S.P(ca)) / S.st.bond
    edge = (np.linalg.norm(cur._pts[0] - ca._chg[0]) - ca._chg[1]) / S.st.bond     # from the charge's circle
    if png == "enolate_sweep.png": return edge < 0.15, not iss
    return f"charge {'inside' if (t - lo) % 360 < span else 'outside'} the bend, tail {tail:.2f} BU from the vertex, " \
           f"{edge:.2f} BU off the charge, {len(iss)} check() issues"
run("CC(=O)[CH-]C at 0 deg", lambda: enolate("CC(=O)[CH-]C", 0, "enolate_res.png"))
run("CC(=O)[CH-]C at 90 deg", lambda: enolate("CC(=O)[CH-]C", 90))
def sweep():
    r = [enolate("CC(=O)[CH-]C", d, "enolate_sweep.png") for d in range(0, 360, 30)]
    return f"tail at the charge {sum(a for a, b in r)}/12, check() OK {sum(b for a, b in r)}/12"
run("CC(=O)[CH-]C turned 0-330 deg in 30 deg steps", sweep)
def inter():    # an arrow to another molecule's atom is no arrow into the carbanion's own bond: the charge turns to it
    S = Scene(Style()); m = from_smiles("[CH2-]C(=O)C"); m.rotate(90); e = from_smiles("O=CC"); ca = m[0]
    cur = S.curly(ca, Mid(ca, e[1])); S.curly((e[1], e[0]), e[0]); S.row([m, e]); S.save("enolate_inter.png", dpi=100)
    return f"charge at {ca._chg[2] % 360:.0f} deg, tail {np.linalg.norm(cur._pts[0] - S.P(ca)) / S.st.bond:.2f} BU from the vertex"
run("[CH2-]C(=O)C at 90 deg onto O=CC", inter)

print("== a cycle grown for its inside branches: the same radius, built quickly")
def inside_cycle():
    S = Scene(Style())
    cy = S.cycle([("[M]", 90), ("[M]–H", 0), ("[M]–R", -90), ("[M]–X", 180)], radius=3.5)
    S.branch(cy, 0, "H_2", kind="in", side="in"); S.branch(cy, 1, "alkene", kind="in", side="in")
    S.branch(cy, 2, "R–H", kind="out", side="in"); S.branch(cy, 3, "HX", kind="out")
    t = time.time(); S.save("inside_cycle.png", dpi=100); t = time.time() - t
    return f"r {cy['r']:.2f} (fit {cy['rfit']:.2f}), save under 2.5 s {t < 2.5}, check {S.check(quiet=True)}"
run("four stations, three branches inside", inside_cycle)

print("== protonate() and deprotonate() with D and T: placed as H is")
def dock(acid):
    s = from_smiles("C=C(C)[O-]").copy(); c = s[0]; D = s.protonate(from_smiles(acid)[0], c); x = s.nbrs(D)[0]
    return f"{D.label} at {norm(D.xy - c.xy):.2f} BU from the C, its {x.label} {abs(adiff(ang(x.xy - D.xy), ang(D.xy - c.xy))):.0f} deg off the line"
run("protonate(D of [2H]O[2H], C)", lambda: dock("[2H]O[2H]"))
run("protonate(T of [3H]Cl, C)", lambda: dock("[3H]Cl"))
def dock_mol():     # the acid passed whole: its D is found as its proton
    s = from_smiles("C=C(C)[O-]").copy(); c = s[0]; D = s.protonate(from_smiles("[2H]Cl"), c); x = s.nbrs(D)[0]
    return f"{D.label} at {norm(D.xy - c.xy):.2f} BU from the C, its {x.label} {abs(adiff(ang(x.xy - D.xy), ang(D.xy - c.xy))):.0f} deg off the line"
run("protonate([2H]Cl, C)", dock_mol)
def dock_key():     # D2O passed whole: it has two D, so .key says which one it gives up
    s = from_smiles("C=C(C)[O-]").copy(); c = s[0]; w = from_smiles("[2H]O[2H]"); w.key = w[0]; D = s.protonate(w, c)
    x = s.nbrs(D)[0]
    return f"{D.label} at {norm(D.xy - c.xy):.2f} BU from the C, its {x.label} {abs(adiff(ang(x.xy - D.xy), ang(D.xy - c.xy))):.0f} deg off the line"
run("protonate([2H]O[2H] with .key, C)", dock_key)
def deuteride():   # attack() keeps a D's bond in line, as an H's
    s = from_smiles("CC(C)=O").copy(); c = s[1]; D = s.attack(from_smiles("[2H][B-]([2H])([2H])[2H]")[0], c); x = s.nbrs(D)[0]
    return f"{D.label} at {norm(D.xy - c.xy):.2f} BU from the C, its {x.label} {abs(adiff(ang(x.xy - D.xy), ang(D.xy - c.xy))):.0f} deg off the line"
run("attack(D of BD4-, C=O carbon)", deuteride)
def pull_d():
    s = from_smiles("[2H]C([2H])([2H])C(=O)C").copy(); D = s[0]; c = s.nbrs(D)[0]; b = s.deprotonate(hydroxide(), D)
    return f"base {b.label} {abs(adiff(ang(b.xy - D.xy), ang(D.xy - c.xy))):.0f} deg off the C-D line"
run("deprotonate(hydroxide(), D of CD3COCH3)", pull_d)

print("== the SMILES's E/Z is held for from_smiles()'s drawing, not for a step copied from it")
def ez_record():
    s1 = from_smiles("C/C=C/c1ccccc1"); b = [b for b in s1.bonds if b.order == 2 and not s1.ring_of(b)][0]
    s2 = s1.copy(); b2 = s2.find(s2[s1.atoms.index(b.a)], s2[s1.atoms.index(b.b)])
    return f"from_smiles {getattr(b, '_ez', None) is not None}, copy {getattr(b2, '_ez', None) is not None}"
run("record kept on", ez_record)
def isomerised():
    s1 = from_smiles("C/C=C/c1ccccc1"); b = [b for b in s1.bonds if b.order == 2 and not s1.ring_of(b)][0]
    i, j = s1.atoms.index(b.a), s1.atoms.index(b.b)
    s2 = s1.copy(); s2.find(s2[i], s2[j]).order = 1
    s3 = s2.copy(); a3, b3 = s3[i], s3[j]; me = [n for n in s3.nbrs(a3) if n is not b3][0]
    s3.swing(me, a3, -2 * adiff(ang(me.xy - a3.xy), ang(b3.xy - a3.xy))); s3.find(a3, b3).order = 2
    S = Scene(Style()); S.row([s1, S.arrow(), s3]); S.save("ez_steps.png", dpi=100); return S.check(quiet=True)
run("E -> Z drawn from copies, check()", isomerised)
def wrong_z():
    S = Scene(Style()); m = from_smiles("C/C=C/c1ccccc1"); a = m[0]; c = m.nbrs(a)[0]; d = [n for n in m.nbrs(c) if n is not a][0]
    m.swing(a, c, -2 * adiff(ang(a.xy - c.xy), ang(d.xy - c.xy))); S.row([m]); S.save("ez_wrong.png", dpi=100)
    return "E/Z noted" if any("SMILES has it E" in x for x in S.check(quiet=True)) else "not noted"
run("from_smiles's own E alkene drawn Z, check()", wrong_z)

print("== the (+)-(camphorsulfonyl)oxaziridine of p49: its wedges read back as an isomer that exists")
def davis():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    smi = "CC1(C)[C@@H]2CC[C@]13CS(=O)(=O)N4O[C@@]34C2"           # (as in p49_depiction)
    m = from_smiles(smi); r = to_rdkit(m)[0]; Chem.AssignChiralTypesFromBondDirs(r); Chem.AssignStereochemistry(r, cleanIt=True, force=True)
    back = Chem.MolToSmiles(Chem.RemoveHs(r)); emb = AllChem.EmbedMolecule(Chem.AddHs(Chem.MolFromSmiles(back)), randomSeed=1) == 0
    return f"stereo {''.join(stereo_report(m, quiet=True)['atoms'].values())}, wedges as the SMILES {back == Chem.CanonSmiles(smi)}, embeds {emb}"
run("Davis oxaziridine", davis)

print("== tidy() folds an H beside a D (HOD), and check() asks for tidy() only where it folds")
def hod():
    m = Mol(); o = m.atom("OD", (0, 0)); m.attach(o, 30, "H"); m.tidy(); S = Scene(Style()); S._prep_mol(m)
    drawn = "".join(t for x, t in sorted((x, t) for g in o._g for t, x, *_ in g["runs"]))
    from rdkit import Chem
    return f"labels {[a.label for a in m.atoms]} drawn {drawn} export {Chem.MolToSmiles(to_rdkit(m)[0])} formula {hill(formula(m)[0])}"
run("HOD", hod)
def tidy_note(lab):
    S = Scene(Style()); m = Mol(); c = m.atom("C", (0, 0)); o = m.attach(c, 0, lab); o.charge = 1 if lab == "OMe" else 0
    m.attach(o, 60, "H"); m.attach(c, 120, "C"); nu = Mol(); n = nu.atom("NH3", (0, 0)); S.row([m, nu]); S.curly(n.lp(), c)
    f = io.StringIO()
    with contextlib.redirect_stdout(f): S.check()
    return sum("Mol.tidy()" in x for x in f.getvalue().splitlines())
run("tidy() notes on O-H, MeO-H+", lambda: (tidy_note("O"), tidy_note("OMe")))
from rdkit import Chem
run("MeOD export", lambda: Chem.MolToSmiles(to_rdkit((lambda m: (m.atom("MeOD", (0, 0)), m)[1])(Mol()))[0]))
