"""bondline engine: energies from Gaussian and ORCA output, and S.profile_calc, an energy profile drawn straight from
those files. (cclib was tried as a reader for other programs and left out, Dec 2026: 1.8.1 fails on ORCA 6.1 output and
returns Q-Chem's thermal corrections as total H and G, a silently wrong profile.)"""
# Part of the bondline engine (see __init__.py): the package's modules share one namespace, so names
# defined in any of them are visible here at call time, as in a single module.
from ._core import *  # noqa: F401,F403
import gzip

HARTREE = {"kJ": 2625.4996394799, "kcal": 627.5094740631}    # per hartree, CODATA 2018
_R = 8.314462618                                             # J mol⁻¹ K⁻¹
IMAG_SMALL = 50.0                                            # cm⁻¹: an imaginary mode smaller than this doesn't make a TS
_F = r"(-?\d+\.\d*(?:[EeDd][-+]?\d+)?)"                     # a Fortran float


class Calc:
    """One calculation, read by read_calc(): energies in hartree (E electronic, H and G with the thermal corrections;
    None where the file has no frequencies), imag (the imaginary frequencies, cm⁻¹, negative; None without
    frequencies), normal (the job terminated normally), T (K) and P (atm) of the thermochemistry, charge, atoms
    ({element: count}), program, level (functional/basis where the file says, else None) and notes (what the reader
    could not trust, as text)."""
    def __init__(self, path, program):
        self.path, self.program = path, program
        self.E = self.H = self.G = self.imag = self.T = self.P = self.charge = self.level = None
        self.normal, self.atoms, self.notes = False, {}, []
        self.solvent = False                                 # (an implicit solvent model in the input)
        self._final = lambda: self.E                         # (the energy of the file's last job, for sp=)
    @property
    def name(self):
        b = os.path.basename(self.path)
        for ext in (".gz", ".log", ".out", ".LOG", ".OUT"): b = b[:-len(ext)] if b.endswith(ext) else b
        return b
    def __repr__(self):
        f = lambda v: "None" if v is None else f"{v:.6f}"
        return (f"Calc({self.name!r}, {self.program}, E={f(self.E)}, H={f(self.H)}, G={f(self.G)}, "
                f"imag={self.imag}, normal={self.normal})")


def _text(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace") as f: return f.read()

def _last(pat, s, cast=float):
    m = None
    for m in re.finditer(pat, s, re.M): pass
    if not m: return None
    return cast(m.group(1).replace("D", "E").replace("d", "e")) if cast is float else cast(m.group(1))

def _formula_counts(s):
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", s): out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out

def _temps(c, found):
    """Note thermochemistry at several temperatures (ORCA's %freq Temp list): only the last is read."""
    Ts = sorted({float(t) for t in found})
    if len(Ts) > 1:
        c.notes.append(f"its thermochemistry is given at {len(Ts)} temperatures ({', '.join(f'{t:g}' for t in Ts)} K): "
                       f"the last, {c.T:g} K, is used")

def _g_final(path, s):
    """Gaussian: the energy of the file's last job (counterpoise-corrected, CCSD(T), a double hybrid, MP2, else SCF)."""
    v = _last(r"Counterpoise corrected energy =\s*" + _F, s)      # (its last SCF is a fragment's)
    if v is not None: return v
    for pat in (r"CCSD\(T\)=\s*", r"E2\([^)]*\)\s*=\s*\S+\s+E\([^)]*\)\s*=\s*"):
        v = _last(pat + _F, s)
        if v is not None: return v
    if re.search(r"E\(CORR\)=|QCISD|EUMP3|EUMP4", s, re.I):  # (before MP2: a CCSD or MP4 job prints its MP2 on the way)
        raise ValueError(f"read_calc(): {path}: a correlated energy bondline doesn't read (it reads SCF, MP2, CCSD(T), "
                         "double hybrids and Gaussian's thermochemistry): give this energy by hand")
    v = _last(r"EUMP2\s*=\s*" + _F, s)
    if v is not None: return v
    return _last(r"SCF Done:\s+E\([^)]*\)\s*=\s*" + _F, s)

def _gaussian(path, s):
    c = Calc(path, "Gaussian")
    last_job = max(s.rfind(" Entering Link 1 "), 0)
    step = s.rfind("Proceeding to internal job step number")  # (opt+freq's second step: the first ended normally before it)
    c.normal = s.rfind("Normal termination of Gaussian") > max(last_job, step, s.rfind("Error termination"))
    c._final = lambda: _g_final(path, s[last_job:])
    th = s.rfind("Sum of electronic and thermal Free Energies=")
    if th >= 0:
        c.G = _last(r"Sum of electronic and thermal Free Energies=\s*" + _F, s)
        c.H = _last(r"Sum of electronic and thermal Enthalpies=\s*" + _F, s)
        c.E = c.G - _last(r"Thermal correction to Gibbs Free Energy=\s*" + _F, s)
        c.T = _last(r"^ Temperature\s+" + _F + r" Kelvin", s); c.P = _last(r"Kelvin\.\s+Pressure\s+" + _F + r" Atm", s)
        _temps(c, re.findall(r"^ Temperature\s+" + _F + r" Kelvin", s, re.M))
        hf = s.rfind(" Harmonic frequencies (cm**-1)")
        c.imag = [float(v) for ln in re.findall(r"^\s*Frequencies --(.*)$", s[hf:th], re.M)
                  for v in re.findall(r"-?\d+\.\d+", ln) if float(v) < 0]
        if s.rfind("SCF Done:") > th:
            c.notes.append("a later job in the file (a single point?) is not used: pass the file as sp= as well to use it")
    else: c.E = c._final()
    def level(t):
        m = list(re.finditer(r"SCF Done:\s+E\((?:RO|R|U)?([^)]*)\)", t)); b = _last(r"Standard basis:\s+(\S+)", t, str)
        if not (m and b): return None             # (the method of the energy read: CCSD(T) or MP2 on top of HF)
        meth = "CCSD(T)" if re.search(r"CCSD\(T\)=", t) else "MP2" if re.search(r"EUMP2\s*=", t) else m[-1].group(1)
        return f"{meth}/{b}"
    c.level = level(s[:th] if th >= 0 else s); c._flevel = level(s[last_job:]) or level(s)
    c.charge = _last(r"Charge =\s*(-?\d+) Multiplicity = \d+(?! in fragment)(?!.*model system)", s, int)   # (the whole: not a
                                                                                       # counterpoise fragment, ONIOM model)
    routes = ["".join(ln[1:].ljust(70) for ln in t.split("\n")) for t in re.findall(r"^ #.*(?:\n (?!---).*){0,9}", s, re.M)]   # (wrapped
    c.solvent = any(re.search(r"\bscrf\b(?!\s*=\s*\(?\s*check\b)", t, re.I) for t in routes)   # at column 70, mid-word too; not
                                                         # opt+freq's own second step, SCRF=Check: there even in the gas phase)
    st = _last(r"^ Stoichiometry\s+(\S+)", s, str)
    if st: c.atoms = _formula_counts(st.split("(")[0])
    return c

def _orca(path, s):
    c = Calc(path, "ORCA")
    c.normal = "****ORCA TERMINATED NORMALLY****" in s
    if "The optimization did not converge" in s:
        c.normal = False; c.notes.append("its geometry optimisation did not converge")
    c.E = _last(r"^FINAL SINGLE POINT ENERGY\s+" + _F, s); fin = c.E; c._final = lambda: fin
    gi = s.rfind("Final Gibbs free energy")
    if gi >= 0:
        c.G = _last(r"^Final Gibbs free energy\s+\.\.\.\s+" + _F, s)
        c.H = _last(r"^Total Enthalpy\s+\.\.\.\s+" + _F, s)
        c.E = _last(r"^Electronic energy\s+\.\.\.\s+" + _F, s)
        c.T = _last(r"^Temperature\s+\.\.\.\s+" + _F + " K", s); c.P = _last(r"^Pressure\s+\.\.\.\s+" + _F + " atm", s)
        _temps(c, re.findall(r"^Temperature\s+\.\.\.\s+" + _F + " K", s, re.M))
        vf = s.rfind("VIBRATIONAL FREQUENCIES", 0, gi)
        c.imag = [float(v) for v in re.findall(r"^\s*\d+:\s+(-\d+\.\d+) cm\*\*-1", s[vf:gi], re.M)]
        if s.rfind("FINAL SINGLE POINT ENERGY") > gi:
            c.notes.append("a later job in the file (a single point?) is not used: pass the file as sp= as well to use it")
    c.solvent = bool(re.search(r"^\|\s*\d+>\s*!.*\b(?:CPCM|SMD|COSMO)\b", s, re.M | re.I))
    c.charge = _last(r"Total Charge\s+Charge\s+\.+\s+(-?\d+)", s, int)
    if c.charge is None: c.charge = _last(r"^\|\s*\d+>\s*\*\s*(?:xyz|int|gzmt|xyzfile|pdbfile)\s+(-?\d+)\s+\d+", s, int)   # (the input's
                                                                                                     # * xyz 0 1 line)
    k = s.rfind("CARTESIAN COORDINATES (ANGSTROEM)")
    if k >= 0:
        blk = s[k:].split("\n\n")[0].splitlines()[2:]
        for ln in blk:
            el = re.sub(r"[^A-Za-z].*", "", ln.split()[0]) if ln.split() else ""
            if el: el = el[0].upper() + el[1:].lower(); c.atoms[el] = c.atoms.get(el, 0) + 1
    return c

def read_calc(path, sp=None):
    """Read one quantum-chemistry output: Gaussian (.log/.out) or ORCA (.out), gzipped or not. sp=: a single-point file at a higher level for the same structure; its energy
    replaces E, and H and G keep the frequency file's thermal corrections (G = E_sp + G − E). Returns a Calc."""
    path = os.fspath(path); s = _text(path)
    if "Entering Gaussian System" in s or "Gaussian, Inc." in s[:20000]: c = _gaussian(path, s)
    elif "O   R   C   A" in s[:20000] or "* O   R   C   A *" in s[:20000]: c = _orca(path, s)
    else: raise ValueError(f"read_calc(): {path} is not Gaussian or ORCA output, the two programs bondline reads")
    if c.E is None and c.G is None: raise ValueError(f"read_calc(): {path}: no energy found")
    if sp is not None:
        p = read_calc(sp)
        if p.atoms and c.atoms and p.atoms != c.atoms:
            raise ValueError(f"read_calc(): {sp} is not the same molecule as {path} ({hill(p.atoms)} vs {hill(c.atoms)})")
        if not p.normal: c.notes.append(f"its single point {p.name} did not terminate normally")
        Esp = p._final()
        if Esp is None: raise ValueError(f"read_calc(): {sp}: no energy found")
        if c.G is not None: c.G += Esp - c.E
        if c.H is not None: c.H += Esp - c.E
        c.E = Esp; c.sp = p; c.notes = [n for n in c.notes if not n.startswith("a later job")]
        pl = getattr(p, "_flevel", None); c.level = f"{pl or '?'}//{c.level or '?'}" if (pl or c.level) else None
    return c


def _formula_label(c):
    """A species' formula as label markup, with its charge: CH_{3}Cl, F^{−}."""
    f = re.sub(r"(\d+)", r"_{\1}", hill(c.atoms)) if c.atoms else c.name.replace("_", " ")
    q = c.charge or 0
    return f + ("" if not q else "^{" + (str(abs(q)) if abs(q) > 1 else "") + ("−" if q < 0 else "+") + "}")

def calc_energies(points, energy="G", ref=0, unit="kJ", standard_state=None, decimals=1, _ref=None):
    """Turn [(label, files[, kind]), ...] into [(label, value, kind), ...] relative to point `ref` (in kJ or kcal mol⁻¹),
    with the problems found (a list of text). files: a path, a Calc (read_calc with sp=), or a list of them, summed (the
    species present together at that stage). kind ("ts" or "min") is checked against the frequencies; left out, it
    comes from them. standard_state="1 M" moves each species' G from the 1 atm ideal gas to 1 mol L⁻¹ (RT ln(RT/P°))."""
    if energy not in ("E", "H", "G"): raise ValueError(f"profile_calc(): energy {energy!r}: use 'E', 'H' or 'G'")
    if unit not in HARTREE: raise ValueError(f"profile_calc(): unit {unit!r}: use 'kJ' or 'kcal'")
    if standard_state not in (None, "1 atm", "1 M"): raise ValueError(f"profile_calc(): standard_state {standard_state!r}: use '1 M' or None")
    issues, rows, cache = [], [], {}
    def calc(f):
        if isinstance(f, Calc): return f
        if not isinstance(f, (str, os.PathLike)): raise ValueError(f"profile_calc(): {f!r}: give a file path or a read_calc() result")
        k = os.fspath(f)
        if k not in cache: cache[k] = read_calc(k)
        return cache[k]
    for k, p in enumerate(points):
        if p is None or (isinstance(p, str) and p == "skip"): rows.append(None); continue   # (path2's "skip": as None here)
        if not isinstance(p, (list, tuple)) or len(p) not in (2, 3):
            raise ValueError(f"profile_calc(): point {k} is {p!r}: give (label, files) or (label, files, kind)")
        lab, fs, kind = p[0], p[1], (p[2] if len(p) == 3 else None)
        if kind not in (None, "ts", "min"): raise ValueError(f"profile_calc(): point {k}'s kind {kind!r}: use 'ts' or 'min'")
        cs = [calc(f) for f in (fs if isinstance(fs, (list, tuple)) else [fs])]
        if not cs: raise ValueError(f"profile_calc(): point {k} has no files")
        nm = f"point {k} ({' + '.join(c.name for c in cs)})"
        for c in cs:
            if getattr(c, energy) is None:
                raise ValueError(f"profile_calc(): {c.name} has no {energy} (no frequency calculation in it): use energy='E' or "
                                 "give a frequency job")
            if not c.normal: issues.append(f"{c.name} did not terminate normally: its energy may not be final")
            issues += [f"{c.name}: {n}" for n in c.notes]
        imag = [v for c in cs for v in (c.imag or [])]; known = all(c.imag is not None for c in cs)
        if known:
            want = {"ts": 1, "min": 0}.get(kind)
            big = [v for v in imag if v <= -IMAG_SMALL]   # (a reaction coordinate; smaller ones are noise or a loose opt)
            if want is None and len(big) > 1:
                issues.append(f"{nm} has {len(imag)} imaginary frequencies ({', '.join(f'{v:.0f}' for v in imag)} cm⁻¹): "
                              "a higher-order saddle point, neither a minimum nor a transition state")
            elif want is not None and len(imag) != want:
                issues.append(f"{nm} is given as a {'transition state' if kind == 'ts' else 'minimum'} but has "
                              f"{len(imag)} imaginary frequenc{'y' if len(imag) == 1 else 'ies'}"
                              + (f" ({', '.join(f'{v:.0f}' for v in imag)} cm⁻¹)" if imag else "")
                              + (": a transition state has exactly one" if kind == "ts" else ": a minimum has none"))
            if kind is None:
                kind = "ts" if len(big) == 1 else "min" if not big else None
                if kind and len(imag) > len(big):
                    sm = [v for v in imag if v > -IMAG_SMALL]
                    issues.append(f"{nm} has {'a ' if len(sm) == 1 else ''}small imaginary frequenc{'y' if len(sm) == 1 else 'ies'} "
                                  f"({', '.join(f'{v:.0f}' for v in sm)} cm⁻¹){' besides its large one' if kind == 'ts' else ''}: "
                                  f"taken as a {'transition state' if kind == 'ts' else 'minimum'} (a mode this small is usually a "
                                  "loose optimisation or numerical noise: tighten it, or give the kind)")
        elif kind is None and energy == "E":
            issues.append(f"{nm} has no frequencies, so whether it is a minimum or a transition state is not checked")
        Eh = sum(getattr(c, energy) for c in cs)
        if standard_state == "1 M" and energy == "G":
            Eh += sum(_R * (c.T or 298.15) * math.log(_R * (c.T or 298.15) / ((c.P or 1.0) * 101325.0) * 1000.0)
                      for c in cs) / 1000.0 / HARTREE["kJ"]
        atoms = {}
        for c in cs:
            for el, n in c.atoms.items(): atoms[el] = atoms.get(el, 0) + n
        q = sum(c.charge for c in cs) if all(c.charge is not None for c in cs) else None
        rows.append({"k": k, "lab": lab, "Eh": Eh, "kind": kind, "ts1": known and kind == "ts" and len(big) == 1, "atoms": atoms, "q": q, "cs": cs, "nm": nm})
    real = [r for r in rows if r]
    if not real: raise ValueError("profile_calc(): no points")
    nts = sum(r["kind"] == "ts" for r in real); its = 0
    for r in real:                                # (unnamed points: TS, TS1, TS2...; minima by their formulas)
        its += r["kind"] == "ts"
        if r["lab"] is None:
            r["lab"] = (f"TS{its}" if nts > 1 else "TS") if r["kind"] == "ts" else " + ".join(_formula_label(c) for c in r["cs"])
    main = _ref is None
    if main:
        if not (isinstance(ref, int) and not isinstance(ref, bool) and -len(rows) <= ref < len(rows) and rows[ref]):
            raise ValueError(f"profile_calc(): ref {ref!r}: give the index of the point that is zero")
        _ref = rows[ref]
    r0 = _ref
    for r in real:
        if r is r0: continue
        if r["atoms"] and r0["atoms"] and r["atoms"] != r0["atoms"]:
            issues.append(f"{r['nm']} has {hill(r['atoms'])} but the reference has {hill(r0['atoms'])}: every point needs "
                          "the same atoms (add the missing species to its list)")
        if r["q"] is not None and r0["q"] is not None and r["q"] != r0["q"]:
            issues.append(f"{r['nm']} has total charge {r['q']:+d} but the reference has {r0['q']:+d}")
    bal = all(r["atoms"] == r0["atoms"] for r in real if r["atoms"] and r0["atoms"])
    for k, r in enumerate(rows):                  # (main path: a TS below a neighbour hides a well between them)
        if r and r["ts1"] and main and bal and any(
                0 <= j < len(rows) and rows[j] and rows[j]["Eh"] > r["Eh"] for j in (k - 1, k + 1)):
            j = next(j for j in (k - 1, k + 1) if 0 <= j < len(rows) and rows[j] and rows[j]["Eh"] > r["Eh"])
            issues.append(f"{r['nm']} is a transition state but lies below {rows[j]['nm']} in {energy}: a submerged barrier, so a "
                          "minimum (a complex or intermediate) lies between them: add it, or the profile misleads")
    allc = [c for r in real + [r0] for c in r["cs"]]
    for attr, what in (("program", "programs"), ("T", "temperatures"), ("P", "pressures")):
        vals = sorted({getattr(c, attr) for c in allc if getattr(c, attr) is not None}, key=str)
        if len(vals) > 1 and (attr == "program" or energy != "E"):
            issues.append(f"the files mix {what} ({', '.join(str(v) for v in vals)}): compare like with like")
    if energy == "G" and standard_state is None and any(c.solvent for c in allc) and len({len(r["cs"]) for r in real + [r0]}) > 1:
        issues.append("solvent-model G with the programs' 1 atm standard state, and the number of species changes along the "
                      "profile: give standard_state='1 M' for the solution values (or standard_state='1 atm' to keep these)")
    lv = sorted({c.level for c in allc if c.level})
    if len(lv) > 1: issues.append(f"the files mix levels of theory ({', '.join(lv)}): compare like with like")
    f = HARTREE[unit]
    rnd = (lambda v: int(round(v))) if decimals == 0 else (lambda v: round(v, decimals) + 0.0)   # (an int prints no decimals)
    out = [None if r is None else (r["lab"], rnd((r["Eh"] - r0["Eh"]) * f), r["kind"]) for r in rows]
    return out, issues, r0


class _SceneCalc:
    def profile_calc(self, points, energy="G", ref=0, unit="kJ", standard_state=None, decimals=1, path2=None, **kw):
        """S.profile() from quantum-chemistry output. points: [(label, files), ...] or (label, files, kind) in reaction
        order; files: an output path, read_calc(path, sp=...) for a single point on top of a frequency job, or a list of
        them summed (the species present together: [reactant A, reactant B]). label: as in profile(); None names it from
        the files. energy: "G" (Gibbs free energy, default), "H" or "E" (electronic), relative to point `ref`, in kJ mol⁻¹
        (unit="kcal" for kcal mol⁻¹), rounded to `decimals`. standard_state="1 M": G for 1 mol L⁻¹ in solution, not
        the programs' 1 atm gas. Checked: normal termination, one imaginary frequency at a transition state and none at
        a minimum (kind comes from the frequencies unless given), the same atoms and charge at every point, one program,
        temperature and level of theory; the problems go to check(). path2: a second pathway, as in profile() but with
        files, relative to the same reference. Other keywords go to profile() (style="levels" is the usual computed
        look). Returns the profile, with pf["calc"] the energies drawn and pf["calc_issues"]."""
        pts, issues, r0 = calc_energies(points, energy, ref, unit, standard_state, decimals)
        p2 = None
        if path2 is not None:
            if not isinstance(path2, (list, tuple)) or len(path2) != len(points):
                raise ValueError(f"profile_calc(): path2: give one entry per point ({len(points)}), None where it runs "
                                 "through the main path's point, \"skip\" where it has none")
            p2, is2, _ = calc_energies(path2, energy, ref, unit, standard_state, decimals, _ref=r0)
            p2 = ["skip" if isinstance(q, str) and q == "skip" else r for q, r in zip(path2, p2)]
            issues += [i for i in is2 if i not in issues]
        u = {"kJ": "kJ mol^{−1}", "kcal": "kcal mol^{−1}"}[unit]
        pf = self.profile(pts, unit=u, path2=p2, quantity=energy, **kw)
        pf["calc"] = {"points": pts, "path2": p2, "energy": energy, "unit": unit}; pf["calc_issues"] = issues
        return pf


__all__ = ["Calc", "read_calc", "calc_energies", "HARTREE"]
