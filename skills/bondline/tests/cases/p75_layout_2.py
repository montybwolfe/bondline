# Structures and layout, clean-up round: kekule=True on a 6-ring that cannot alternate all round (a CH2 labelled in
# it, or a C=O outside it at a ring_at() vertex) reads its heteroatoms' labels too, so 1,4-dihydropyridine, 4H-pyran,
# 2-pyridone and 4-pyranone build with labels=, while a 6-ring that alternates all round keeps the -ium pattern
# (NH+, O+: the charge is set afterwards).
from bondline import *

def pattern(m, seq):
    return "".join(x.label + ("=" if m.find(x, seq[(i + 1) % len(seq)]).order == 2 else "-") for i, x in enumerate(seq))

print("== kekule=True: dihydro rings")
ms = []
for nm, labs in (("1,4-dihydropyridine", {0: "NH", 3: "CH2"}), ("4H-pyran", {0: "O", 3: "CH2"}),
                 ("1,4-cyclohexadiene", {0: "CH2", 3: "CH2"}), ("pyridinium (charge set after)", {0: "NH"}),
                 ("pyrylium (charge set after)", {0: "O"})):
    m = Mol(); r = m.ring(6, labels=labs, kekule=True); print(f"  {nm:30}", pattern(m, r)); ms.append(m)
    if "after" in nm: r[0].charge = 1
for nm, lab in (("2-pyridone", {1: "NH"}), ("4-pyranone", {3: "O"})):
    m = Mol(); c = m.atom("C", (0, 0)); m.attach(c, 90, "O", 2); r = m.ring_at(c, 270, 6, labels=lab, kekule=True)
    print(f"  {nm:30}", pattern(m, r)); ms.append(m)
S = Scene(Style()); S.row(ms, gap=1.2); print(S.save("kekule_dihydro.png", dpi=300)); print("check:", S.check(quiet=True))
