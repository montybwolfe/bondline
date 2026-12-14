# Audit of robustness (1.2.0): bad input a chemist could plausibly type raises a ValueError or TypeError that names the
# fix, before anything is drawn, instead of a traceback from deep inside RDKit, numpy or matplotlib, or a figure that is
# silently wrong. from_smiles() refuses a non-string, an empty SMILES, a malformed align= or rotate= and a like= that is
# not a Mol, and says why RDKit refused a SMILES (a five-valent carbon); Mol.bond() and attach() refuse an atom of another
# molecule and a bond to itself; a bond order is 1, 2 or 3; ring() needs n >= 3; a colour must be one matplotlib reads;
# an atom's label is text; row() and flow() take a list, cycle() two or more (species, angle) pairs; scope() refuses an
# R column its core has no site for (it drew the bare core) and cols=0; dot(), dipole(), wiggle() and text() check their
# arguments; save() wants a known extension (none, or .xyz, wrote elsewhere or failed in matplotlib) and a path for
# layout= (an int opened that file descriptor); to_molfile() and stereo_report() take a Mol, to_molfile() one with atoms;
# validate(), balance() and continuity() take a step as Mols or row items (a Group: its structures) and refuse anything else
# (an AttributeError before). check() names a curly arrow
# drawn from one step across a reaction arrow into the next (it passed). check()'s far-pair skip and _free_cands' batched
# candidates are speed-ups with unchanged output (pinned by every other case's text and hashes).
import io, contextlib
from bondline import *
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

def t(name, f):
    try: f(); print(f"  {name}: no error")
    except (ValueError, TypeError, KeyError) as e: print(f"  {name}: {type(e).__name__}: {e}")

print("== from_smiles()")
t("None", lambda: from_smiles(None))
t("a Mol", lambda: from_smiles(from_smiles("CC")))
t("empty", lambda: from_smiles("  "))
t("five-valent C", lambda: from_smiles("C(C)(C)(C)(C)C"))
t("unclosed ring", lambda: from_smiles("C1CC"))
t("align='up'", lambda: from_smiles("CCO", align="up"))
t("rotate='90'", lambda: from_smiles("CCO", rotate="90"))
t("like='CC'", lambda: from_smiles("CCO", like="CC"))

print("== Mol building")
m = from_smiles("CCO"); o = from_smiles("CN")
t("bond to another Mol's atom", lambda: m.bond(m[2], o[1]))
t("attach to another Mol's atom", lambda: m.attach(o[1], label="Cl"))
t("bond an atom to itself", lambda: m.bond(m[0], m[0]))
t("order 5", lambda: m.bond(m[0], m[2], order=5))
t("order '2'", lambda: m.bond(m[0], m[1], order="2"))
t("ring(2)", lambda: Mol().ring(2))
t("colour 'reddish'", lambda: m.color("reddish", [m[0]]))
t("bond.color", lambda: setattr(m.find(m[0], m[1]), "color", "notacolour"))
t("label 5", lambda: m.attach(m[0], label=5))
print("  unchanged:", len(m.atoms), "atoms,", [(b.order, b.color) for b in m.bonds])
m.bond(m[0], m[1], order=2.0); print("  order 2.0 reads as", repr(m.find(m[0], m[1]).order))

print("== Scene layout")
S = Scene(Style())
t("row(a Mol)", lambda: S.row(from_smiles("CC")))
t("row([5])", lambda: S.row([5]))
t("cycle([])", lambda: S.cycle([]))
t("cycle without angles", lambda: S.cycle([from_smiles("C"), from_smiles("O")]))
t("scope: R1 with no site", lambda: Scene(Style()).scope([{"R1": "Me", "yield": 50}], core="c1ccccc1"))
t("scope: R3 not in core", lambda: Scene(Style()).scope([{"R1": "Me", "R2": "H", "R3": "Et"}], core="[*:1]c1ccc([*:2])cc1"))
t("scope cols=0", lambda: Scene(Style()).scope([{"R1": "Me"}], core="c1ccccc1[*:1]", cols=0))
k = from_smiles("CC(=O)Cl"); S.row([k])
t("dot('C')", lambda: S.dot("C"))
t("dipole(atom)", lambda: S.dipole(k[0]))
t("wiggle(unbonded)", lambda: S.wiggle((k[0], k[3])))
t("text(at='top')", lambda: S.text("x", "top"))

print("== save()")
t("no extension", lambda: S.save("figure"))
t(".xyz", lambda: S.save("figure.xyz"))
t("layout=5", lambda: S.save("figure.png", layout=5))
t("to_molfile(5)", lambda: to_molfile(5))
t("stereo_report('CCO')", lambda: stereo_report("CCO"))
print("  .PNG:", S.save("upper.PNG"))
t("to_molfile(Mol())", lambda: to_molfile(Mol()))

print("== validate(), balance(), continuity(): a step as row items")
S = Scene(Style()); a = from_smiles("C[O-]"); b = from_smiles("CBr"); r = S.row([a, "+", b])
p = a.copy(); q = b.copy(); S.curly(a[1], b[0]); S.curly((b[0], b[1]), b[1])
t("validate(row with '+')", lambda: S.validate(r, [p, q]))
t("balance('x')", lambda: S.balance("x", [p, q]))
t("continuity(atoms)", lambda: Scene.continuity(a.atoms, [p, q]))
print("  validate(row structures):", S.validate([r[0], r[2]], [p, q], quiet=True))

print("== check(): a curly arrow across a reaction arrow")
S = Scene(Style()); a = from_smiles("C[O-]"); b = from_smiles("CBr")
S.row([a, S.arrow(), b]); S.curly(a[1], b[0]); S.check(); S.save("across.png")
S = Scene(Style()); a = from_smiles("C[O-]"); b = from_smiles("CBr")             # beside each other with '+': fine
S.row([a, "+", b]); S.curly(a[1], b[0]); S.check()
