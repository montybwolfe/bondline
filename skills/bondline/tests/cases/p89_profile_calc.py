# Energy profiles from quantum-chemistry output (S.profile_calc, read_calc; 1.2.0). Real files in tests/data/qm (MIT, see
# its NOTICE): F⁻ + CH3Cl → CH3F + Cl⁻ in Gaussian 09 (PBE0-D3BJ/def2-SVP frequencies, def2-TZVP single points, SMD
# water) and two ORCA 6.1 jobs. G is read from the thermochemistry, fragments at a stage are summed, a single point
# replaces E and keeps the thermal correction, standard_state="1 M" adds RT ln(RT/P°) per species. Checked: normal
# termination, one imaginary frequency at a TS and none at a minimum, the same atoms and charge at every point, one
# program, temperature and level; the problems go to check().
import os, gzip, shutil
from bondline import *

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "..", "data", "qm")
q = lambda f: os.path.join(D, f)
def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, str(e).replace(D + os.sep, "").replace(HERE + os.sep, ""))

print("== read_calc: Gaussian and ORCA, energies in hartree")
for f in ("sn2_F-.log.gz", "sn2_TS.log.gz", "sn2_CH3Cl.log.gz", "orca_water.out.gz", "orca_sn2_identity_ts.out.gz"):
    def rd(f=f):
        c = read_calc(q(f))
        return (f"{c.program} E {c.E:.6f} H {c.H:.6f} G {c.G:.6f} imag {c.imag} normal {c.normal} T {c.T} P {c.P} "
                f"charge {c.charge} {hill(c.atoms)} level {c.level} notes {c.notes}")
    run(f, rd)
def sp():
    c = read_calc(q("sn2_TS.log.gz"), sp=q("sn2_TS_sp.log.gz")); f = read_calc(q("sn2_TS.log.gz"))
    return f"E {c.E:.6f}, G {c.G:.6f} (correction kept: {abs((c.G - c.E) - (f.G - f.E)) < 1e-9}), level {c.level}"
run("single point on frequencies", sp)

def chk(pts, **kw):
    S = Scene(Style()); S.profile_calc(pts, style="levels", **kw); return S.check(quiet=True)
calc = lambda n: read_calc(q(f"sn2_{n}.log.gz"), sp=q(f"sn2_{n}_sp.log.gz"))
SN2 = lambda: [("F^{−} + CH_{3}Cl", [calc("F-"), calc("CH3Cl")]), ("TS", calc("TS")), ("CH_{3}F + Cl^{−}", [calc("CH3F"), calc("Cl-")])]

print("== F⁻ + CH3Cl, levels style, G at 1 M (kinds from the frequencies)")
def lv():
    S = Scene(Style()); pf = S.profile_calc(SN2(), style="levels", standard_state="1 M", deltas=[(0, 1), (0, 2)])
    S.save("sn2_levels.png", dpi=200)
    return f"{pf['calc']['points']}; deltas {[d['text'].s for d in pf['deltas']]}; ylabel {pf['ylabel'].s!r}; check {S.check(quiet=True)}"
run("levels", lv)
print("== the curve, ΔE in kcal (the symbol follows energy=), labels from the files (formulas, TS)")
def cv():
    S = Scene(Style())
    pf = S.profile_calc([(None, [calc("F-"), calc("CH3Cl")]), (None, calc("TS")), (None, [calc("CH3F"), calc("Cl-")])],
                        energy="E", unit="kcal", deltas=[(0, 1), (0, 2)])
    S.save("sn2_curve_E.png", dpi=200)
    return f"{pf['calc']['points']}; deltas {[d['text'].s for d in pf['deltas']]}; check {S.check(quiet=True)}"
run("curve, E", cv)
print("== ΔH from the frequency files alone: the TS lies below the separated reactants")
run("submerged barrier", lambda: chk([(None, [q("sn2_F-.log.gz"), q("sn2_CH3Cl.log.gz")]), (None, q("sn2_TS.log.gz")),
                                      (None, [q("sn2_CH3F.log.gz"), q("sn2_Cl-.log.gz")])], energy="H"))
for e in ("E", "G"):
    run(f"energies, {e}, 1 atm", lambda e=e: calc_energies(SN2(), energy=e, standard_state="1 atm")[:2])

print("== what check() catches")
run("solvent G at 1 atm, species count changes", lambda: chk(SN2()))
run("a missing product", lambda: chk([("R", [q("sn2_F-.log.gz"), q("sn2_CH3Cl.log.gz")]), ("TS", q("sn2_TS.log.gz")),
                                      ("P", q("sn2_CH3F.log.gz"))], standard_state="1 M"))
run("a minimum called a TS, a TS called a minimum", lambda: chk(
    [("R", [q("sn2_F-.log.gz"), q("sn2_CH3Cl.log.gz")], "ts"), ("TS", q("sn2_TS.log.gz"), "min"),
     ("P", [q("sn2_CH3F.log.gz"), q("sn2_Cl-.log.gz")])], standard_state="1 M"))
run("mixed programs", lambda: chk([("A", q("orca_water.out.gz")), ("B", q("sn2_F-.log.gz"))], energy="E"))
def cut():                                    # a job killed mid-run: the end of a real file cut off
    os.makedirs("cut", exist_ok=True); p = os.path.join("cut", "TS_killed.log")
    with gzip.open(q("sn2_TS.log.gz"), "rt") as f: s = f.read()
    open(p, "w").write(s[:s.rfind("Normal termination")])
    return chk([("R", [q("sn2_F-.log.gz"), q("sn2_CH3Cl.log.gz")]), ("TS", p), ("P", [q("sn2_CH3F.log.gz"), q("sn2_Cl-.log.gz")])],
               standard_state="1 M")
run("a job that did not finish", cut)
print("== errors")
run("not output", lambda: read_calc(os.path.join(HERE, "p89_profile_calc.py")))
run("no frequencies for G", lambda: calc_energies([("A", q("sn2_F-_sp.log.gz")), ("B", q("sn2_Cl-_sp.log.gz"))]))
run("energy", lambda: calc_energies(SN2(), energy="S"))
run("unit", lambda: calc_energies(SN2(), unit="eV"))
run("standard state", lambda: calc_energies(SN2(), standard_state="1 bar"))
run("ref", lambda: calc_energies(SN2(), ref=5))
run("sp of another molecule", lambda: read_calc(q("sn2_TS.log.gz"), sp=q("sn2_F-_sp.log.gz")))
run("profile quantity", lambda: Scene(Style()).profile([("A", 0), ("B", 1)], quantity="S"))
