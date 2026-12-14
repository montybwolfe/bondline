# Sweep 2, lecture corpus regression check (1.1.1 -> 1.2.0):
# 1. a homolysis drawn as two fishhooks from an aryl C-X bond: no clean mirror pair fits on either side (the ring C end
#    has no room to turn back onto its atom), and the pair was left with the C arrow looping 246 deg across a ring bond;
#    the two are now placed alone, as any other fishhook (one each side, from the middle of the bond)
# 2. ring_fuse() took any atom lying where a new vertex lands as that vertex (meant for a ring fused into a bay), also an
#    atom of another part (a chelate's far ligand), joining the two into a 5- or 6-bond carbon; only an atom bonded to the
#    ring's atom before it is taken now (pyrene by hand still shares its bay atoms: p115)
from bondline import *
import io, contextlib
def issues(S):
    with contextlib.redirect_stdout(io.StringIO()): return S.check(quiet=True)

out = []
for name, smi in [("4-iodoanisole C-I", "Ic1ccc(OC)cc1"), ("4-bromotoluene C-Br", "Brc1ccc(C)cc1")]:
    m = from_smiles(smi, align=(1, 0, 30)); S = Scene(Style())
    S.fish((m[1], m[0]), m[0]); S.fish((m[1], m[0]), m[1]); S.add(m); iss = issues(S)
    bad = [i for i in iss if "loops back" in i or "touches" in i]
    print(f"{name}: turns {[round(c._sweep) for c in S.curlies]} deg, all clean {all(c._ok for c in S.curlies)}, "
          f"loop/touch findings {len(bad)}")
    out.append(m)
S.save("sweep2_homolysis.png", dpi=300)

m = Mol(); r = m.ring(6, (0, 0), kekule=True)
t = m.copy(); land = t.ring_fuse(t.atoms[0], t.atoms[1], 6)[1].xy      # where the fused ring's second vertex lands
x = m.atom("C", land); y = m.atom("C", land + np.array([1.0, 0.0])); m.bond(x, y)   # another part's atom lying there
n0 = len(m.atoms); new = m.ring_fuse(r[0], r[1], 6)
print(f"ring_fuse onto a spot another part's atom holds: {len(m.atoms) - n0} atoms added, that atom has "
      f"{len(m.nbrs(x))} bond(s), most bonds at one carbon {max(len(m.nbrs(a)) for a in m.atoms)}")
p = Mol(); q = p.ring(6, (0, 0), kekule=True); p.ring_fuse(q[0], q[1], 6, kekule=True); n1 = len(p.atoms)
p.ring_fuse(q[1], q[2], 6); print(f"phenalene by ring_fuse into the bay: {len(p.atoms) - n1} atoms added (3 expected)")
S = Scene(Style()); S.row([m, p], gap=1.5); print(S.save("sweep2_fuse.png", dpi=300))
