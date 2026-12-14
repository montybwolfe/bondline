# Text and labels audit (1.2.0): a metal's bracketed oxidation state stays after the metal when its label reads
# leftwards (Ni(II), L2Pd(0), ClPd(II), not (II)Ni, L2(0)Pd) and the bond then meets the label's end; an alkyl formula
# with its prefix (n-C6H13, nC6H13) reads as one block leftwards (not H13n-C6); protecting-group acronyms the label reader
# did not know (MIDA, DMT, DMTr, MMTr, DNB, TDS) stay whole (BMIDA leftwards is MIDAB, not ADIMB); formula() no longer
# counts an oxidation state as iodine (PdII, Pd(II), Pd^{II} were PdI2); a diazonium label N2+ is N2 with a + (ArN₂⁺,
# exported N#[N+]), not an N²⁺ dication; a primed carbon locant in text (C3′, C2'-OH) stays as typed.
from bondline import *
from bondline import _typo, label_formula

def printed(S, a):
    """The label as drawn, left to right: _x a subscript, ^x a superscript, `x an italic prefix."""
    out = []
    for g in a._g:
        for t, x, y, sz, it, bd in g["runs"]:
            mark = "" if sz >= S.st.size - 1e-6 else ("`" if it else "^" if y > g["y"] + 0.01 else "_")
            out.append((round(x, 2), mark + t))
    return "".join(t for x, t in sorted(out))

print("== labels read leftwards (bond from the right) and rightwards")
S = Scene(Style()); ms, xs = [], []
for lab in ["Ni(II)", "L2Pd(0)", "Pd(II)Cl", "Fe(III)Cl2", "n-C6H13", "nC6H13", "BMIDA", "ODMT"]:
    for ang in (0, 180):
        m = Mol(); a = m.atom("C", (0, 0)); b = m.attach(a, ang + 120); x = m.attach(a, ang, lab); ms.append(m); xs.append((lab, ang, x, a))
r1 = S.row(ms[:8]); S.row(ms[8:], under=r1); print(S.save("labels.png", dpi=300))
for lab, ang, x, a in xs:
    P, A = S.P(x), S.P(a); d = float(((A - P) ** 2).sum()) ** 0.5; end = round(d - S._exit(x, (A - P) / d), 1)
    print(f"  {lab:10} {'right' if ang == 0 else 'left '}: {printed(S, x):22} bond shows {end} pt")
S.check()

print("== formula(): an oxidation state is no iodine")
for lab in ["PdII", "Pd(II)", "Pd^{II}", "L2Pd(0)", "Ni(II)Cl2", "CuI", "AgI", "Cu(I)"]:
    print(f"  {lab:10}", dict(sorted(label_formula(lab).items())))

print("== diazonium label N2+")
m = Mol(); r = m.ring(6, (0, 0), kekule=True); n2 = m.attach(r[0], None, "N2+")
print("  stored", repr(n2.label), "formula", formula(m))
S = Scene(Style()); S.row([m]); print(S.save("diazonium.png", dpi=300)); S.check()

print("== text")
for s in ["ArN2+ Cl−", "N2+", "C3′-endo", "C2'-OH", "CO2, C60", "BMIDA, Pd(II)"]:
    print(f"  {s!r:16} -> {_typo(s, chem=True)}")

print("== dipole arrows keep 0.45 BU from the bond's outer line on their side (pt from the bond's centre line)")
S = Scene(Style())
nit = from_smiles("CC#N"); ene = from_smiles("C1CCCC=C1"); ene2 = from_smiles("C1CCCC=C1"); cl = from_smiles("CCl")
for m, (i, j), sd in ((nit, (1, 2), None), (ene, (4, 5), "right"), (ene2, (4, 5), "left"), (cl, (0, 1), None)):
    S.dipole((m[i], m[j]), side=sd)
S.row([nit, ene, ene2, cl]); print(S.save("dipoles.png", dpi=300)); S.check()
for ex in [e for e in S.extras if e[0] == "dipole"]:
    sh = S._dipole_prims(ex)[0][1]; A, B = S.P(ex[1]), S.P(ex[2]); u = (B - A) / float(((B - A) ** 2).sum()) ** 0.5
    d = abs(float((sh[0] - A)[0] * u[1] - (sh[0] - A)[1] * u[0]))
    print(f"  {ex[1].mol.find(ex[1], ex[2]).order}-bond, side {ex[4]}: {d:.2f}")
