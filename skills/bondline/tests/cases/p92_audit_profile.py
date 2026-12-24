# Audit of energy profiles and the Gaussian/ORCA reader (1.2.0). Small made-up output files in the programs' own line
# formats: a gas-phase opt+freq (whose second step says SCRF=Check) is not a solvent model; a minimum with a small
# imaginary mode (noise) stays a minimum and check() names the mode; a counterpoise job's energy is the corrected
# complex, not its last fragment; ORCA's charge from the input line when the SCF block has none. Profiles: a barrier
# is G(TS) − G(min) whichever end comes first, two TSs give ΔΔG‡; an arrow that room can't make clean gives the room back.
import os
from bondline import *

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

def glog(name, formula, q, E, gcorr=None, freqs=(), route="B3LYP/6-31G(d) Opt Freq", cp=None):
    s = [" Entering Gaussian System, Link 0=g16", " Entering Link 1 = l1.exe PID=      1.", " ------", f" #p {route}",
         " ------", f" Charge = {q:2d} Multiplicity = 1", " Standard basis: 6-31G(d) (6D, 7F)",
         f" SCF Done:  E(RB3LYP) =  {E:.9f}     A.U. after   10 cycles", f" Stoichiometry    {formula}"]
    if cp is not None: s += [f" SCF Done:  E(RB3LYP) =  {E / 2:.9f}     A.U. after    9 cycles", f" Counterpoise corrected energy =   {cp:.12f}"]
    if gcorr is not None:
        s += [" Normal termination of Gaussian 16 at Sat Dec 12 10:00:00 2026.", " Link1:  Proceeding to internal job step number  2.",
              " ------", " #P Geom=AllCheck Guess=TCheck SCRF=Check GenChk RB3LYP/6-31G(d) Freq", " ------",
              f" SCF Done:  E(RB3LYP) =  {E:.9f}     A.U. after    1 cycles",
              " Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering",
              " Frequencies --" + "".join(f"{v:12.4f}" for v in (list(freqs) + [300.0, 900.0])[:3]),
              " Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.",
              f" Thermal correction to Gibbs Free Energy=        {gcorr:.6f}",
              f" Sum of electronic and thermal Enthalpies=           {E + gcorr + 0.03:.6f}",
              f" Sum of electronic and thermal Free Energies=        {E + gcorr:.6f}"]
    s += [" Normal termination of Gaussian 16 at Sat Dec 12 10:00:01 2026."]
    open(name, "w").write("\n".join(s) + "\n"); return name

print("== reader")
a = glog("A.log", "C2H4", 0, -78.5, 0.03); b = glog("B.log", "H2", 0, -1.17, 0.0)
ab = glog("AB.log", "C2H6", 0, -79.73, 0.05); ts = glog("TS.log", "C2H6", 0, -79.60, 0.045, freqs=[-1450.2])
soft = glog("soft.log", "C2H6", 0, -79.73, 0.05, freqs=[-12.3])
run("gas-phase opt+freq: solvent", lambda: [read_calc(f).solvent for f in (a, ab)])
run("SCRF=(SMD,Solvent=Water) opt+freq: solvent", lambda: read_calc(glog("S.log", "C2H4", 0, -78.5, 0.03,
    route="B3LYP/6-31G(d) Opt Freq SCRF=(SMD,Solvent=Water)")).solvent)
def wrapped():                                 # (Gaussian prints its route 70 characters to a line: scrf split over two)
    r = "#p B3LYP/6-31G(d,p) Opt Freq Int=UltraFine EmpiricalDispersion=GD3BJ SCRF=(SMD,Solvent=Water)"
    return read_calc(glog("W.log", "C2H4", 0, -78.5, 0.03, route=(r[:70] + "\n " + r[70:])[3:])).solvent
run("the same with its route wrapped inside the word", wrapped)
def killed():
    s = open(glog("K.log", "C2H4", 0, -78.5, 0.03)).read(); open("K.log", "w").write(s[:s.index(" Harmonic frequencies")]); return read_calc("K.log").normal
run("opt+freq stopped in its freq step: ended normally", killed)
run("species count changes in the gas phase: issues", lambda: calc_energies([("A + B", [a, b]), (None, ts), (None, ab)])[1])
run("a minimum with a -12 cm-1 mode", lambda: calc_energies([("A + B", [a, b]), (None, ts), (None, soft)])[:2])
run("a TS with a small second mode", lambda: calc_energies([("A + B", [a, b]), (None, glog("TS2.log", "C2H6", 0, -79.6, 0.045,
    freqs=[-1450.2, -20.0])), (None, ab)])[0][1])
def cp():                                      # (an anion-water complex: the charge of the whole, not fragment 2's)
    s = open(glog("cp.log", "H2ClO", -1, -536.2, cp=-536.1987)).read().replace(" Multiplicity = 1\n",
        " Multiplicity = 1 in supermolecule\n Charge = -1 Multiplicity = 1 in fragment      1.\n"
        " Charge =  0 Multiplicity = 1 in fragment      2.\n", 1)
    open("cp.log", "w").write(s); c = read_calc("cp.log"); return f"E {c.E:.4f}, charge {c.charge}"
run("counterpoise job", cp)
def orca():
    s = ["                                 * O   R   C   A *", "|  1> ! B3LYP def2-SVP", "|  2> * xyz -1 1",
         "FINAL SINGLE POINT ENERGY      -460.123456789012", "CARTESIAN COORDINATES (ANGSTROEM)", "---------------------------------",
         "  Cl     0.000000    0.000000    0.000000", "", "                             ****ORCA TERMINATED NORMALLY****"]
    open("cl.out", "w").write("\n".join(s) + "\n"); c = read_calc("cl.out"); return f"charge {c.charge}, {hill(c.atoms)}"
run("ORCA charge from the input line", orca)
def corr(extra):
    s = open(glog("c.log", "H2O", 0, -75.0)).read().replace(" Normal termination", extra + "\n Normal termination")
    open("c.log", "w").write(s); c = read_calc("c.log"); return f"E {c.E:.6f}, level {c.level}"
run("an MP2 job", lambda: corr(" E2 =    -0.3795333610D-01 EUMP2 =    -0.75002282127453D+02"))
run("a CCSD(T) job", lambda: corr(" E2 =    -0.3795333610D-01 EUMP2 =    -0.75002282127453D+02\n E(CORR)=     -75.017683639\n"
                                   " CCSD(T)= -0.75017760400D+02"))
run("a CCSD job (it prints its MP2 first)", lambda: corr(" E2 =    -0.3795333610D-01 EUMP2 =    -0.75002282127453D+02\n"
                                                          " DE(Corr)= -0.53354848E-01 E(CORR)=     -75.017683639     Delta=-3.61D-08"))
def temps():                                   # ORCA's %freq Temp 298, 450: the last block is read, and said
    s = ["                                 * O   R   C   A *", "|  1> ! B3LYP def2-SVP Freq", "|  2> * xyz 0 1",
         "FINAL SINGLE POINT ENERGY       -40.500000000000"]
    for T, G in ((298.0, -40.47), (450.0, -40.49)):
        s += [f"Temperature         ...   {T:.2f} K", "Pressure            ...     1.00 atm", "Electronic energy                ...    -40.50000000 Eh",
              "Total Enthalpy                    ...    -40.45000000 Eh", f"Final Gibbs free energy         ...    {G:.8f} Eh"]
    open("t.out", "w").write("\n".join(s + ["****ORCA TERMINATED NORMALLY****"]) + "\n"); c = read_calc("t.out")
    return f"T {c.T}, G {c.G}, notes {c.notes}"
run("ORCA thermochemistry at two temperatures", temps)

print("== profiles")
def lab(pts, ds, **kw):
    S = Scene(Style()); pf = S.profile(pts, deltas=ds, **kw); return [d["text"].s for d in pf["deltas"]]
run("barrier either way round", lambda: lab([("R", 0), ("TS", 96), ("P", -75)], [(0, 1), (1, 0), (1, 2), (2, 1)]))
run("two TSs", lambda: lab([("R", 0), ("TS1", 96), ("I", 30), ("TS2", 80), ("P", -75)], [(1, 3)], style="levels"))
def room():                                    # ΔG° from 1 to 5: both guides meet labels, so no room is grown for it
    S = Scene(Style()); pf = S.profile([("1", 0.0), ("TS1", 12.0), ("2", 3.0), ("3", -19.0), ("4", -24.0)], style="levels",
                                       deltas=[(0, 4)]); S.save("room.png", dpi=150)
    return (f"width {pf['xs'][-1] / S.st.bond:.1f} BU over 4 gaps (start 2.8 each; 41.4 before), arrow clean "
            f"{bool(pf['dgeo'][0]['clean'])}; check names it: {any('points 0 and 4' in i for i in S.check(quiet=True))}")
run("an arrow with no clean place", room)

def dec0():                                    # decimals=0 prints whole numbers
    a, ts, ab = "A.log", "TS.log", "AB.log"; b = "B.log"
    S = Scene(Style()); pf = S.profile_calc([("R", [a, b]), (None, ts), (None, ab)], style="levels", decimals=0, deltas=[(0, 1)])
    return f"{pf['calc']['points']}, {[v.s for v in pf['vals']]}, {pf['deltas'][0]['text'].s}"
run("profile_calc decimals=0", dec0)
