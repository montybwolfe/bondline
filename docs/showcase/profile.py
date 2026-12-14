# SN1 solvolysis of tert-butyl bromide in ethanol as a free-energy profile: each stationary point drawn as a structure,
# both transition states bracketed with ‡ and their partial charges shown, ΔG‡ for ionisation and for capture of the
# cation, and ΔG° overall. S.profile() spaces the points and places the arrows; the energies are illustrative.
from bondline import *
S = Scene(Style())
ts1 = from_smiles("CC(C)(C)Br"); br = ts1[4]; ts1.bond(ts1[1], br, style="dash"); ts1[1].partial = "+"; br.partial = "-"
ts2 = from_smiles("CC(C)(C)OCC"); o = ts2[4]; ts2.bond(ts2[1], o, style="dash"); ts2[1].partial = "+"; o.partial = "+"
ts2.attach(o, label="H")
S.profile([(from_smiles("CC(C)(C)Br"), 0), (ts1, 95), (from_smiles("C[C+](C)C"), 60), (ts2, 70), (from_smiles("CC(C)(C)OCC"), -15)],
          deltas=[(0, 1), (2, 3), (0, 4)])
print(S.save("profile.png", dpi=260)); S.check()
