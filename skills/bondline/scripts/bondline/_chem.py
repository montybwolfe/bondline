"""bondline engine: label chemistry (formulas of labels, what a label stands for: GROUPS ... label_mol, _read_label,
_read_units), RDKit and molfile conversion (to_rdkit, from_molfile, to_molfile, _fill_generic) and stereo
perception (stereo_report, _ez_wrong)."""
# Part of the bondline engine (see __init__.py): the package's modules share one namespace, so names
# defined in any of them are visible here at call time, as in a single module.
from ._smiles import *  # noqa: F401,F403


GROUPS = {"Me": "C", "Et": "CC", "Pr": "CCC", "nPr": "CCC", "iPr": "C(C)C", "Bu": "CCCC", "nBu": "CCCC", "iBu": "CC(C)C",
          "sBu": "C(C)CC", "tBu": "C(C)(C)C", "Ph": "c1ccccc1", "C6H5": "c1ccccc1", "Bn": "Cc1ccccc1", "Ar": "c1ccccc1", "PMP": "c1ccc(OC)cc1",
          "Ac": "C(C)=O", "Bz": "C(=O)c1ccccc1", "Boc": "C(=O)OC(C)(C)C", "Cbz": "C(=O)OCc1ccccc1", "Ts": "S(=O)(=O)c1ccc(C)cc1",
          "Ms": "S(=O)(=O)C", "Tf": "S(=O)(=O)C(F)(F)F", "TMS": "[Si](C)(C)C", "TBS": "[Si](C)(C)C(C)(C)C",
          "OMe": "OC", "OEt": "OCC", "OAc": "OC(C)=O", "OTf": "OS(=O)(=O)C(F)(F)F", "OTs": "OS(=O)(=O)c1ccc(C)cc1",
          "OBn": "OCc1ccccc1", "OtBu": "OC(C)(C)C", "CO2H": "C(=O)O", "CO2Me": "C(=O)OC", "CO2Et": "C(=O)OCC",
          "CO2tBu": "C(=O)OC(C)(C)C", "CO2R": "C(=O)O*", "CHO": "C=O", "CN": "C#N", "NO2": "[N+](=O)[O-]",
          "NHMe": "NC", "NMe2": "N(C)C", "NHAc": "NC(C)=O", "NHBoc": "NC(=O)OC(C)(C)C", "SMe": "SC", "SiMe3": "[Si](C)(C)C",
          "CF3": "C(F)(F)F", "CCl3": "C(Cl)(Cl)Cl", "OH": "O", "NH2": "N", "NH": "N", "SH": "S",
          "TBDMS": "[Si](C)(C)C(C)(C)C", "TBDPS": "[Si](c1ccccc1)(c1ccccc1)C(C)(C)C", "TIPS": "[Si](C(C)C)(C(C)C)C(C)C",
          "TES": "[Si](CC)(CC)CC", "PMB": "Cc1ccc(OC)cc1", "MOM": "COC", "Cy": "C1CCCCC1", "THP": "C1CCCCO1", "Piv": "C(=O)C(C)(C)C",
          "Bpin": "B1OC(C)(C)C(C)(C)O1", "ONf": "OS(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "NC": "[N+]#[C-]",
          "Nf": "S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "Ns": "S(=O)(=O)c1ccccc1[N+](=O)[O-]", "Dec": "CCCCCCCCCC",
          "Cp": "C1C=CC=C1", "Cp*": "C1(C)C(C)=C(C)C(C)=C1C", "NPhth": "N1C(=O)c2ccccc2C1=O",
          "Phth": "[C](=O)c1ccccc1[C]=O",                  # (phthaloyl: two bonds, both its C=O's)
          "IMes": "[C]1N(c2c(C)cc(C)cc2C)C=CN1c1c(C)cc(C)cc1C", "SIMes": "[C]1N(c2c(C)cc(C)cc2C)CCN1c1c(C)cc(C)cc1C",
          "IPr": "[C]1N(c2c(C(C)C)cccc2C(C)C)C=CN1c1c(C(C)C)cccc1C(C)C",   # (an NHC: its carbene C bonded to the metal)
          "SIPr": "[C]1N(c2c(C(C)C)cccc2C(C)C)CCN1c1c(C(C)C)cccc1C(C)C",
          "Mes": "c1c(C)cc(C)cc1C", "Tol": "c1ccc(C)cc1", "Tr": "C(c1ccccc1)(c1ccccc1)c1ccccc1", "Ad": "C12CC3CC(CC(C3)C1)C2",
          "Pent": "CCCCC", "Hex": "CCCCCC", "Hept": "CCCCCCC", "Oct": "CCCCCCCC", "DMB": "Cc1ccc(OC)cc1OC",
          "Fmoc": "C(=O)OCC1c2ccccc2-c2ccccc21", "Troc": "C(=O)OCC(Cl)(Cl)Cl", "Alloc": "C(=O)OCC=C", "Teoc": "C(=O)OCC[Si](C)(C)C",
          "MEM": "COCCOC", "SEM": "COCC[Si](C)(C)C", "BOM": "COCc1ccccc1", "POM": "COC(=O)C(C)(C)C"}

_SUBST = {}
ONE_BOND = (set(GROUPS) - {"NH", "Phth"}) | {"R", "R'", "R''", "Ar", "Hal"}   # labels that take exactly one bond (X is a halide
                                                                          # or a generic heteroatom in a ring or C=X)
GENERIC = {"R", "Ar", "X", "Y", "Z", "Nu", "E", "L", "LG", "M", "Hal", "PG", "Base", "A"}
def _subst(g):
    """Formula (Counter) of an abbreviation as a substituent: Et = C2H5, Ac = C2H3O, OTs = C7H7O3S."""
    if g not in _SUBST:
        from rdkit import Chem
        from collections import Counter
        rm = Chem.AddHs(Chem.MolFromSmiles("*" + GROUPS[g])); c = Counter()
        for A in rm.GetAtoms():
            if A.GetSymbol() != "*": c[A.GetSymbol()] += 1
        _SUBST[g] = c
    return _SUBST[g]
ELEM1 = set("H B C N O F P S K V Y I W U".split())
ACRONYMS = set("LDA DBU DBN DMAP NBS NIS mCPBA MCPBA DIBAL DIBAL-H TBAF PCC PDC DMP DCC EDC HOBt DIAD DEAD TEMPO AIBN "
               "DDQ CSA PPTS TFA TFAA THF DMF DMSO DCM HMPA TMEDA KHMDS NaHMDS LiHMDS LHMDS BINAP dppf dppe dba acac cod "
               "COD NMO TPAP IBX".split())       # (not NCS: as a label it is the isothiocyanate N=C=S, as label_mol reads it)
_SOLVENTS = set("MeOH EtOH iPrOH tBuOH Et2O MeCN CH3CN EtOAc AcOH CH2Cl2 CHCl3 CDCl3 CCl4 DCE DME DMA NMP MTBE TFE HFIP "
                "PhMe PhH C6H6 PhCl PhCF3".split())   # with
                                                  # ACRONYMS: a colon after one is a colon, not a lone pair (_chemtext)
_ORGANIC = {"H", "B", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I", "Si"}
def _mass_ok(m, el):                              # (for _label_units in _text) a number before an element is its mass
    z = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca".split()   # number only if it could be one (2H, 13C, 18O;
    return el in ELEMENTS and el != "D" and m >= (z.index(el) + 1 if el in z else 21)   # not the 2 of 2NaCl, 2Na+)
def _plain_label(v):                              # (for Atom.label in _mol)
    """A typed label as plain text and markup: a subscript figure is a count, other scripts markup, a Unicode prime a
    prime (CO₂Me, R¹, OR′ as CO2Me, R^{1}, OR'); a trailing sign a raised charge, its size the figure before it where
    text reads it so (NMe3+, Ca2+, SO42- as NMe3^{+}, Ca^{2+}, SO4^{2−}; not NH4+)."""
    v = re.sub("[ᵗⁱⁿˢᶜ](?=%s|C\\d)" % "|".join(ALKYL), lambda m: "tinsc"["ᵗⁱⁿˢᶜ".index(m.group())], v)   # ᵗBu, ⁱPr: tBu, iPr
    v = _typo(re.sub("[₀-₉]", lambda m: SUBCH[m.group()], v), minus=False).replace("′", "'").replace("″", "''")
    q = re.search(r"(?<=[\w)\]])(\d*)([+−-])$", v)
    if q:
        n = re.search(r"\^\{(\d*)[+−]\}$", _formula_markup(v) or ""); n = n.group(1) if n else ""
        v = v[:q.start(2) - len(n)] + "^{" + n + q.group(2).replace("-", "−") + "}"
    return v
def _leftwards(units):                            # (for _anchor in _text)
    """A label typed as it reads leftwards, bonded at its last atom (R1R2N, (MeO)2P, tBuMe2SiO, PhCH2O, MeOCH2, H2NOC,
    MeCO, H2^{18}O), anchor-first (NR1R2, P(OMe)2, OSiMe2tBu, OCH2Ph, CH2OMe, CONH2, COMe, ^{18}OH2), or None. It
    starts with a part that hangs from something (H, a group, a halide, a bracket); an H belongs to the C before it
    (CH2), else to the atom after it (H2N); an O right after a C with two bonds to spare is its oxo (MeCO, MeCOCH2)."""
    hyd = lambda u: _ucore(u) in ("H", "D") and u[:1] != "("
    atom = lambda u: bool(re.fullmatch(r"(?:\^\{\d+\})?(?:C|N|O|S|P|Se|Si|B)\d*", u)) or u in METALS_T   # (BrMgO)
    nr = sum(_ucore(u) in ("R", "Ar") for u in units) > 1                  # R1R2: numbers, not counts
    num = lambda u: 1 if nr and _ucore(u) in ("R", "Ar") else int(re.search(r"\d*$", u).group() or 1)
    def spare(i):                                  # bonds block i's C has left, its chain bond and groups taken
        j = max([x for x in range(i) if atom(bl[x][0])] or [-1])
        return (3 if _ucore(bl[i][0]) == "N" else 4) - sum(num(h) for h in bl[i][1:] if hyd(h)) - sum(num(b[0]) for b in bl[j + 1:i]) - (j >= 0)
    units = [x for u in units for x in (("C", u[1:]) if re.fullmatch(r"CH\d*", u) else (u,))]   # (P(O)CH2: its CH2 one unit)
    if tuple(units[:2]) == ("N", "C") and len(units) > 2 and _ucore(units[2]) == "C": units = ["CN"] + units[2:]   # NCCH2
    if len(units) < 2 or not (hyd(units[0]) or _sub_unit(units[0]) or units[0] == "CN"): return None
    bl, hs = [], []                                # blocks [atom, its H's, oxo] or [group]; H's waiting for their atom
    for k, u in enumerate(units):
        c = k and atom(units[k - 1]) and _ucore(units[k - 1])
        if hyd(u) and c == "C": bl[-1].append(u)
        elif hyd(u) and k + 1 < len(units) and atom(units[k + 1]): hs.append(u)
        elif c in ("S", "P", "Se") and _ucore(u) in ("O", "(O)"):              # SO2, SO, PO, P(O), SeO: its oxo O's
            if u not in (("O", "O2", "(O)") if c == "S" else ("O", "(O)")): return None
            bl[-1].append(u)
        elif c == "C" and re.fullmatch(r"(?:\^\{\d+\})?O", u) and spare(len(bl) - 1) >= 3: bl[-1].append(u)
        elif atom(u): bl.append([u] + hs); hs = []
        elif (_sub_unit(u) or u == "CN") and not hyd(u) and not hs: bl.append([u])
        else: return None
    if any(_ucore(b[0]) in ("C", "N") and spare(i) - 2 * (b[-1][-1:] == "O") != 1 for i, b in enumerate(bl[:-1])):
        return None                                # a C or N mid-chain with more bonds to give: MeCN, PhCHO, Me2CO,
    if len(bl) > 1 and bl[-1] == ["C"] and (_ucore(bl[-2][0]) != "O" or len(bl[-2]) > 1 and num(bl[-2][0]) == 1):
        return None                                # a bare C after anything but its oxo: MeSC, PhSC, HOC (unread)
    if hs or not atom(bl[-1][0]) or re.search(r"\d$", bl[-1][0]) or \
            _ucore(bl[-1][0]) == "C" and bl[-1][-1][-1:] != "O" and spare(len(bl) - 1) < 1: return None
    ox = sum(2 * num(o) for o in bl[-1][1:] if _ucore(o) in ("O", "(O)")) if _ucore(bl[-1][0]) in ("S", "P", "Se") else 0
    if ox and 5 - spare(len(bl) - 1) + ox not in ((3, 5) if _ucore(bl[-1][0]) == "P" else (2, 4, 6)):
        return None                                # an S or P oxo anchor with no valence for its bond: Me2SO
    out, run = [], []                              # numbered groups keep their order (R1R2N -> NR1R2)
    for b in reversed(bl):
        if re.fullmatch(r"(?:R|Ar)(?:\d+|\^\{\d+\})?'*", b[0]) and b[0] not in ("R", "Ar"): run.insert(0, b[0]); continue
        m = re.fullmatch(r"\((.+)\)(\d*'*)", b[0]); out += run; run = []
        out.append("(" + anchor_first(m.group(1))[0] + ")" + m.group(2) if m else "".join(b))
    s = "".join(out + run)
    if ox: s = re.sub(r"^(P|Se|S)O(?!\d)", r"\1(O)", s)   # an oxo as P(O), S(O), Se(O): POPh2, SOPh would read as esters
    return s
def label_formula(label):
    """Atoms a condensed label stands for, as a Counter: 'Et3N' -> C6H15N, 'CO2Me' -> C2H3O2, 'OH' -> HO, 'BF3' -> BF3,
    'PPh3' -> C18H15P, 'LiAlH4' -> AlH4Li, 'R1' -> R. Element symbols take their written count; abbreviations (Me, Ph,
    Ts, Boc...) count as the group; generic symbols (R, X, Nu, L...) count as themselves. At each point the longest
    match wins, an abbreviation or generic symbol before an element of the same length (Ac acetyl, Ar aryl, Pr propyl)."""
    from collections import Counter
    lab = re.sub(r"(?:\^\{([23])\}|([²³])|^([23]))H(?![a-z])", lambda m_: "DT"[int(m_.group(1) or m_.group(3) or "²³".index(m_.group(2)) + 2) - 2],
                 label or "")                              # (a typed mass number too, as _label_units reads it: 2H, 3H)
    lab = re.sub(r"<[^>]*>|\^\{\d+\}(?=[A-Z])|\^\{\d*[+−-]\}$|[_^{}/]", "", lab)   # (^{2}H is D; another mass number,
                                                           # and a charge, Ca^{2+}, SO4^{2−}, count nothing)
    if lab in ACRONYMS: return Counter({lab: 1})          # a reagent named by its acronym counts as itself (LDA, NBS)
    lab = lab.translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹ᵗⁱⁿˢ", "01234567890123456789tins"))
    lab = re.sub(r"['′″]+", "", lab); lab = re.sub(r"^(tert|sec|iso|n|i|t|s)-", lambda m_: {"tert": "t", "sec": "s", "iso": "i"}.get(m_.group(1), m_.group(1)), lab)
    literal = lambda k: all(t in _ORGANIC for t in re.findall(r"[A-Z][a-z]?", k)) and re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", k)
    abbr = {k for k in GROUPS if not literal(k)}
    def at(t, i):
        best = None
        for nm in abbr | GENERIC:
            if t.startswith(nm, i) and (best is None or len(nm) > len(best[0])): best = (nm, "abbr" if nm in abbr else "gen")
        two = t[i:i + 2]
        if len(two) == 2 and two in ELEM2 and (best is None or len(best[0]) < 2): best = (two, "el")
        if best is None and (t[i] in ELEM1 or re.match(r"[DT](?![a-z])|[DT](?=[intsc][A-Z])", t[i:])): best = (t[i], "el")   # (D, T:
                                                                                   # 2H, 3H, ODiPr; not Tol, Tr)
        return best
    def parse(t, i=0, depth=0):
        c = Counter()
        while i < len(t):
            if t[i] == "(":
                sub, i = parse(t, i + 1, depth + 1); m_ = re.match(r"\d+", t[i:]); k = int(m_.group()) if m_ else 1
                i += len(m_.group()) if m_ else 0
                for e, v in sub.items(): c[e] += v * k
                continue
            if t[i] == ")" and depth: return c, i + 1
            hit = at(t, i)
            if hit is None: i += 1; continue
            nm, kind = hit; i += len(nm); m_ = re.match(r"\d+", t[i:]); k = int(m_.group()) if m_ else 1
            i += len(m_.group()) if m_ else 0
            if kind == "abbr":
                if GROUPS[nm] == "c1ccccc1" and nm == "Ar": c["Ar"] += k
                else:
                    for e, v in _subst(nm).items(): c[e] += v * k
            elif kind == "gen": c["X" if nm == "Hal" else nm] += k
            else: c[nm] += k
        return c, i
    return parse(lab)[0]
def formulas_in(text):
    """Every formula written in a piece of text (arrow conditions such as '-H2O', 'Et3N, CH2Cl2'), as Counters."""
    t = re.sub(r"<[^>]*>|[_^{}]", "", str(text)).translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
    return [label_formula(re.sub(r"^\d+", "", w)) for w in re.findall(r"[A-Za-z0-9()]+", t) if re.search(r"[A-Z]", w)]   # (2H2O:
                                                           # two waters, not a label's mass number)
def hill(c):
    """A Counter of atoms as a Hill formula: C first, then H, then the rest alphabetically (generic R, X... last). Small
    hydrides are written as chemists write them: HBr, HCl, H2O, H2S, OH, NH3, PH3, BH3."""
    c = {k: v for k, v in c.items() if v > 0}
    if not c.get("C") and c.get("H") and len(c) == 2:
        (x, n), = [(k, v) for k, v in c.items() if k != "H"]; h = c["H"]
        if x in ("F", "Cl", "Br", "I", "O", "S", "Se", "Te") and n == 1:
            return ("OH" if (x == "O" and h == 1) else "H" + (str(h) if h > 1 else "") + x)
    gen = sorted(k for k in c if k in GENERIC); el = sorted(k for k in c if k not in GENERIC and k not in ("C", "H"))
    order = (["C", "H"] if c.get("C") else []) + (el if c.get("C") else sorted(el + ["H"] * bool(c.get("H")))) + gen
    if not c.get("C") and c.get("H") and len(c) == 2 and order[0] == "H":
        order = order[1:] + ["H"]                         # NH3, PH3, BH3, SiH4: the element first
    return "".join(k + (str(c[k]) if c[k] != 1 else "") for k in order if c.get(k, 0) > 0)
def _bsum(m, a):
    """Bond orders at atom a as the valence checks count them: dative, dashed and dotted bonds count nothing."""
    return sum({"dative": 0, "dash": 0, "dot": 0}.get(b.style, b.order) for b in m.bonds if a in (b.a, b.b))
def _dv(m, a):
    """Dative bonds atom a donates (it is the bond's narrow end, b.a): each is made of one of its pairs."""
    return sum(1 for b in m.bonds if b.style == "dative" and b.a is a)
def formula(ms):
    """Atoms of a Mol (or list of Mols), as (Counter, net charge): skeletal carbons take the hydrogens their valence
    leaves (one fewer for a charge, a radical or a share in a delocalised system, two fewer for a lone pair drawn on a
    neutral carbon, a carbene); labels count as written (label_formula); hidden centroids and partial bonds count
    nothing."""
    from collections import Counter
    c, q = Counter(), 0
    for m in (ms if isinstance(ms, (list, tuple)) else [ms]):
        deloc = {id(a) for d in getattr(m, "_deloc", []) for a in d["atoms"]}
        q += sum(d.get("charge", 0) for d in getattr(m, "_deloc", []))
        cen = lambda x: getattr(x, "hidden", False) and getattr(x, "_newman_pair", None) is None   # (a Newman projection's
        for a in m.atoms:                                                                      # back carbon is an atom)
            if cen(a):
                if getattr(a, "_float", None): c["H"] -= 1         # a floating substituent stands in for a ring H
                continue
            q += a.charge
            lab = a.label if a.drawn else "C"
            if _iso_split(lab)[1] == "C":                         # (a skeletal carbon, or a labelled one: ^{13}C)
                bo = sum(b.order for b in m.bonds if a in (b.a, b.b) and b.style not in ("dash", "dot", "dative")
                         and not (cen(b.a) or cen(b.b)))
                lx = max(0, len(a.lps) + (_dv(m, a) if hasattr(a, "_nb_h") else 0) + bool(getattr(a, "ambi", False))
                         - (1 if a.charge < 0 else 0))   # pairs beyond a (a read carbene's dative bond is its pair)
                                                                                    # carbanion's own (a carbene's, its + -)
                c["C"] += 1; c["H"] += max(0, 4 - bo - abs(a.charge) - (1 if a.radical else 0) - (1 if id(a) in deloc else 0) - 2 * lx)
            elif getattr(a, "generic", False): c[lab] += 1                 # a generic base B: is not boron
            else:
                for e, v in label_formula(lab).items(): c[e] += v
    return c, q
_VAL = dict(VALENCE, H=1, F=1, Cl=1, Br=1, I=1, Li=1, Na=1, K=1, Cs=1, Cu=1, Ag=1, Mg=2, Zn=2, Hg=2, Ca=2, Cd=2)
_OXO = {"C": 1, "N": 1, "S": 2, "Se": 1, "P": 1}            # oxo O's written straight after the atom: COMe, SO2Ph, PO(OEt)2
_GENFAM = {"R": "R", "R'": "R", "R''": "R", "X": "X", "Hal": "X"}   # generic labels stereo_report reads as a family
_LMOL = {}
def _iso_label(sym, iso, h=0, deg=0):
    """The label of an isotope-labelled atom, as the label code draws it: D (T) for 2H (3H), else ^{15}NH2, ^{13}CH3 at a
    chain end and ^{13}C inside a chain (its H's implied, as a skeletal carbon's)."""
    if sym == "H" and iso in (2, 3): return "DT"[iso - 2]
    if sym == "C" and deg >= 2: h = 0
    return f"^{{{iso}}}{sym}" + ("H" if h == 1 else f"H{h}" if h else "")
def _iso_split(lab):
    """(mass number, the label without it) of an isotope label: 'D' -> (2, 'H'), '^{13}CH3' or '13CH3' -> (13, 'CH3');
    else (0, lab). A typed number is a mass number where _label_units reads it so (not the 2 of 2NaCl)."""
    if lab in ("D", "T"): return (2 if lab == "D" else 3), "H"
    mi = re.match(r"\^\{(\d+)\}(?=[A-Z])", lab) or re.match(r"(\d+)(?=[A-Z])", lab)
    ok = mi and (lab[0] == "^" or _mass_ok(int(mi.group(1)), _group(lab, mi.end())))
    return (int(mi.group(1)), lab[mi.end():]) if ok else (0, lab)
def _iso_face(m):
    """m as drawn, mirrored or turned (a mirror or half-turn first, then 30- and 15-degree steps, the least first), the
    first way that hides fewest bonds under a label led by a superscript (^{13}C, ^{15}NH2), and then leaves the most room
    round it. The superscript stands up and to the left of its atom (box _ISO_SUP, the letter's _ISO_LET, in BU, bonds
    trimmed _ISO_MG off them, as the label code sets them): a bond leaving there (115-185 deg) starts beyond it, all but
    hidden; so is one between two such labels whose boxes meet, or one running into a superscript. A ring atom's is best
    outside the ring, clear of its double bonds' inner lines."""
    ups = [k for k, a in enumerate(m.atoms) if a.drawn and a.label.startswith("^")]
    if not ups: return m
    A = m.atoms; P0 = np.array([a.xy for a in A], float); P0 -= P0.mean(0); ix = {id(a): k for k, a in enumerate(A)}
    E = [(ix[id(b.a)], ix[id(b.b)]) for b in m.bonds]; T = np.linspace(0, 1, 101)[:, None]
    def boxes(k): return (_ISO_LET, _ISO_SUP) if k in ups else (_ISO_LET,) if A[k].drawn else ()
    def near(p, bs): return np.min([np.hypot(np.maximum(np.maximum(b[0] - p[:, 0], p[:, 0] - b[2]), 0),
                                             np.maximum(np.maximum(b[1] - p[:, 1], p[:, 1] - b[3]), 0)) for b in bs], 0) <= _ISO_MG
    def trim(k, u, sup=True):                               # how far along u (BU) the bond from atom k is under its label
        bs = boxes(k)[:None if sup else 1]
        return float(T[near(T * u, bs)].max()) if bs else 0.0
    def cost(f, r):
        P = rotv((P0 * (1, -1 if f else 1)).T, r).T if r else P0 * (1, -1 if f else 1)
        hid = 0; gap = 0
        for i, j in E:
            if i in ups or j in ups:                        # (the length the superscripts take off the bond)
                u = P[j] - P[i]; d = [max(0.0, 1 - trim(i, u, s) - trim(j, -u, s)) for s in (False, True)]
                hid += d[0] - d[1] > 0.2
            for k in ups:                                   # (a bond not its own running into a superscript)
                hid += k not in (i, j) and bool(near(P[i] + T * (P[j] - P[i]) - P[k], (_ISO_SUP,)).any())
        for k in ups:
            for n in range(len(A)):                         # (another label's letters within its box)
                if n != k and boxes(n) and norm(P[n] - P[k]) < 1.6:
                    b1 = (_ISO_SUP[0], _ISO_LET[1], _ISO_LET[2], _ISO_SUP[3]); b2 = b1 if n in ups else _ISO_LET; d = P[n] - P[k]
                    hid += b1[0] < d[0] + b2[2] + 0.035 and d[0] + b2[0] < b1[2] + 0.035 and b1[1] < d[1] + b2[3] + 0.035 and d[1] + b2[1] < b1[3] + 0.035
            t = sorted((ang(P[j if i == k else i] - P[k]) - 150) % 360 for i, j in E if k in (i, j))
            if t: gap += t[0] + 360 - t[-1]
        return hid, -round(gap)
    cand = [(0, 0), (1, 0), (1, 180), (0, 180)] + sorted(((f, r) for r in range(15, 360, 15) if r != 180 for f in (0, 1)),
                                                       key=lambda c: (c[1] % 30 != 0, min(c[1], 360 - c[1]), c[1]))
    def key(c):
        h, g = cost(*c); tier = 0 if c[1] in (0, 180) else 1 if c[1] % 30 == 0 else 2
        return (h, tier, min(c[1], 360 - c[1]) if tier else 0, g)
    f, r = min(cand, key=key)
    if f: m.flip(vertical=True)
    return m.rotate(r) if r else m
_ISO_SUP, _ISO_LET, _ISO_MG = (-0.757, 0.104, -0.271, 0.444), (-0.215, -0.243, 0.215, 0.243), 0.146
def label_mol(lab, bonds=1, charge=0):
    """What a label stands for, as an RDKit Mol with the label's own (bonded) atom first, or None if it cannot be read
    (R, Nu, a name): an abbreviation (GROUPS), or a condensed label read left to right, each group on the last atom
    with a free valence and an O straight after C, S or P an oxo (OMs, OTBS, OSiMe3, OCH2Ph, CH2OH, CO2Bn, COMe, SO2Ph,
    B(OH)2, PO(OEt)2). bonds: bond orders from the drawing into the label's atom; charge: its formal charge."""
    if lab and not lab.isascii(): lab = _plain_label(lab)   # (CO₂Me, ᵗBu as CO2Me, tBu)
    lab = re.sub(r"(tert|sec|iso|[tinsc])-(?=%s)" % "|".join(ALKYL), lambda g: {"tert": "t", "sec": "s", "iso": "i"}.get(g.group(1), g.group(1)),
                 lab or "")                                # (t-Bu, Ot-Bu, sec-Bu as ACS writes them: tBu, OtBu, sBu)
    key = (lab, bonds, charge)
    if key not in _LMOL:
        try: _LMOL[key] = _read_label(lab, bonds, charge)
        except Exception: _LMOL[key] = None                # (RDKit's sanitisation errors included)
    return _LMOL[key]
def _read_label(lab, bonds, charge):
    from rdkit import Chem
    pp = Chem.SmilesParserParams(); pp.removeHs = False
    smi = GROUPS.get(lab) or {"N3": "N=[N+]=[N-]", "NCO": "N=C=O", "NCS": "N=C=S", "OCN": "OC#N", "SCN": "SC#N"}.get(lab)
    if lab == "N2" and charge == 1: smi = "N#N"              # a diazonium (to_rdkit sets the +)
    if smi: return Chem.MolFromSmiles(smi, pp)
    try: return _read_units(label_units(lab), lab, bonds, charge)
    except Exception: pass
    try: el = label_units(lab)[0]
    except Exception: el = ""
    for v in {"P": (5,), "S": (4, 6)}.get(el, ()) if not charge else (4,) if charge == -1 and el in ("B", "Al") else ():
        try: return _read_units(label_units(lab), lab, bonds, charge, v)   # hypervalent P, S (Ph3P=O, an oxaphosphetane's
        except Exception: pass                                            # P, SF5) and a borate's B- (BF3-): filled exactly
    if charge < 0:
        try: return _read_units(label_units(lab), lab, bonds, 0, anion=-charge)   # an anion's charge on its end O or S:
        except Exception: pass                                                    # CO2- C(=O)[O-], SO3- S(=O)(=O)[O-]
    hd = re.fullmatch(r"([A-Z][a-z]?)(H\d*)?([A-Z][A-Za-z]+)", lab)   # one atom and one group the units do not split
    if hd and hd.group(3) in GROUPS:                                  # out: OMOM, OTHP, NHPMB
        return _read_units([hd.group(1)] + ([hd.group(2)] if hd.group(2) else []) + [hd.group(3)], lab, bonds, charge)
    return None
def _read_units(units, lab, bonds, charge, val=None, anion=0):
    """label_mol()'s reading of a condensed label's units. val: the first atom's valence, raised (charge included), which
    its groups must fill exactly; anion: a negative charge read neutral and set on the end O, S, Se or N atoms left one
    bond short (the Mol then has prop 'qset': to_rdkit adds no charge to its first atom)."""
    from rdkit import Chem
    if len(units) > 2 and tuple(units[-2:]) == ("C", "N"): units = list(units[:-2]) + ["CN"]   # CH2CN: a nitrile
    pp = Chem.SmilesParserParams(); pp.removeHs = False
    rw = Chem.RWMol(); st = []                               # [index, element, free valence] of atoms that take more
    def use(n):
        if not st or st[-1][2] < n: raise ValueError(lab)
        st[-1][2] -= n
        if st[-1][2] == 0: st.pop()
    def put(sub, n=1):                                       # n copies of a terminal group on the last atom with room
        for _ in range(n):
            if not st: raise ValueError(lab)
            k = rw.GetNumAtoms(); rw.InsertMol(sub); rw.AddBond(st[-1][0], k, Chem.BondType.SINGLE); use(1)
    def new(el, order=1):
        if not st: raise ValueError(lab)
        k = rw.AddAtom(Chem.Atom(el)); rw.AddBond(st[-1][0], k, Chem.BondType.DOUBLE if order == 2 else Chem.BondType.SINGLE)
        if order == 1: use(1)
        elif st[-1][1] == "C" or st[-1][1] == "N": use(2)   # (S, Se and P take their oxo O's on top of their valence)
        if order == 1 and _VAL.get(el, 1) > 1: st.append([k, el, _VAL[el] - 1])
    prev = None
    for k, u in enumerate(units):
        mm = re.fullmatch(r"(.*?)(\d*)'*", u); core, n = mm.group(1), int(mm.group(2) or 1)
        nxt = units[k + 1] if k + 1 < len(units) else ""
        if k == 0:
            if core not in ELEM1 | ELEM2 or mm.group(2) or core not in _VAL: raise ValueError(lab)
            free = val - bonds if val else _VAL[core] - bonds + (charge if core in ("N", "P", "O", "S", "Se") else -abs(charge))
            if free < 0: raise ValueError(lab)
            rw.AddAtom(Chem.Atom(core))
            if free: st.append([0, core, free])
        elif core == "H": use(n)                             # H's written on the last atom
        elif core in ("D", "T"):                             # 2H, 3H written there (CD3, OD): atoms, as to_rdkit reads a D
            for _ in range(n): new("H"); rw.GetAtomWithIdx(rw.GetNumAtoms() - 1).SetIsotope(2 if core == "D" else 3)
        elif core in ("O", "(O)", "(=O)") and prev in _OXO and st and st[-1][1] == prev and not (n == 1 and nxt.startswith("H")):
            dbl = min(n, _OXO[prev]) if core == "O" else 1
            for _ in range(dbl): new("O", 2)
            for _ in range(n - dbl): new("O")
        elif core.startswith("(") and core.endswith(")"):
            sub = label_mol(core[1:-1]) or label_mol(anchor_first(core[1:-1])[0])   # (EtO)2 of a pivot-stored
            if sub is None: raise ValueError(lab)                                      # P(O)(EtO)2: as OEt
            put(sub, n)
        elif core in GROUPS: put(Chem.MolFromSmiles(GROUPS[core], pp), n)
        elif core in GENERIC or core in ("R'", "R''"):
            d = Chem.MolFromSmiles("*"); d.GetAtomWithIdx(0).SetProp("generic", _GENFAM.get(core, core))
            d.GetAtomWithIdx(0).SetProp("gname", u.rstrip("0123456789") if not r_ident(units, k, bonds) else u)
            put(d, 1 if r_ident(units, k, bonds) else n)
        elif core in ELEM1 | ELEM2 and core in _VAL:
            if n > 1 and _VAL[core] > 1: raise ValueError(lab)
            for _ in range(n): new(core)
        else: raise ValueError(lab)
        prev = core if core in _OXO and n == 1 else None
    if val and any(e[0] == 0 for e in st): raise ValueError(lab)
    if anion:
        if sum(e[2] for e in st) != anion or any(e[0] == 0 or e[2] != 1 or e[1] not in ("O", "S", "Se", "N") for e in st):
            raise ValueError(lab)
        for e in st: rw.GetAtomWithIdx(e[0]).SetFormalCharge(-1)
    mol = rw.GetMol(); Chem.SanitizeMol(mol)
    if anion: mol.SetBoolProp("qset", True)
    return mol


def to_rdkit(m):
    """RDKit molecule (with 2D conformer and wedge directions) for a drawn Mol; returns (rdmol, {uid: rd index}). Labels
    become the atoms they stand for (label_mol); a label that cannot be read is a dummy atom with property 'unread'."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    rw = Chem.RWMol(); idx = {}; pos = []; dk, dq, dr = _deloc_kek(m)   # (a deloc() ring: its Kekule form and charge)
    for a in m.atoms:
        if a.hidden: continue                              # an eta centroid is not an atom
        iso, lab = _iso_split(a.label if a.drawn else "C")   # (13C, D: the isotope set on the atom below)
        qs = re.search(r"\^\{(\d*)([+−-])\}$", lab); q = a.charge   # a sign typed on the label (OH-: OH^{−}) is its
        if qs:                                                           # charge, unless the atom carries one
            lab = lab[:qs.start()]; q = q or int(qs.group(1) or 1) * (1 if qs.group(2) == "+" else -1)
        lab = re.sub(r"</?[ib]>|[_^<>{}/]", "", lab)
        frag = fm = None
        u = label_units(lab) or ["C"]; el = re.sub(r"\d+'*$", "", u[0]); gen = el in GENERIC or el in ("R'", "R''")
        if lab in GROUPS: frag = GROUPS[lab]
        elif len(u) == 1 and u[0] == el and el in ELEM2 | set("H B C N O F P S K V Y I W U".split()): frag = "[" + el + "]" if el not in ("C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B") else el
        elif len(u) == 2 and u[0] == el and u[1].startswith("H") and el in ("C", "N", "O", "S", "P", "B", "Si"):
            frag = el if el != "Si" else "[" + el + u[1] + "]"   # (Si is no SMILES atom outside brackets: [SiH3])
                                                           # (a count on the atom, N3, is no single atom: label_mol)
        elif gen: frag = "*"
        else:                                              # a condensed label: OMs, OTBS, CH2OH, CO2Bn ...
            bo = sum(b.order for b in m.bonds if a in (b.a, b.b) and b.style not in ("dash", "dot"))
            fm = label_mol(lab, bo, q); frag = "*" if fm is None else None
        pp = Chem.SmilesParserParams(); pp.removeHs = False     # an explicit H is kept (and RDKit stays quiet about it)
        if fm is None: fm = Chem.MolFromSmiles(frag, pp) if frag != "*" else Chem.MolFromSmiles("*")
        if fm is None: fm = Chem.MolFromSmiles("*")
        base = rw.GetNumAtoms(); rw.InsertMol(fm)
        first = rw.GetAtomWithIdx(base)
        if q or dq.get(a.uid): first.SetFormalCharge(first.GetFormalCharge() + q * (not fm.HasProp("qset")) + dq.get(a.uid, 0))
        if iso: first.SetIsotope(iso)
        el0 = first.GetSymbol() if fm.GetNumAtoms() == 1 else ""   # a carbene's or nitrene's pair: drawn beyond the atom's own
        if _nb_rad(a, el0) or a.uid in dr: first.SetNumRadicalElectrons(_nb_rad(a, el0) + (a.uid in dr))   # (RDKit then counts
                                                           # H fewer: C[CH2], [CH2], C[N]; a neutral Cp's odd carbon [CH])
        if _nb_rad(a, el0) and el0 not in ("", "C"):    # a heteroatom's label says its H's: [O], [NH], not [OH], [NH2]
            first.SetNumExplicitHs(int(u[1][1:] or 1) if len(u) == 2 and u[1][:1] == "H" else 0); first.SetNoImplicit(True)
        if first.GetAtomicNum() == 0 and a.drawn:          # read as a dummy: R, X, Nu as meant, anything else unread
            first.SetProp("molFileAlias", lab)
            if not gen: first.SetProp("unread", lab)
            elif el in _GENFAM: first.SetProp("generic", _GENFAM[el]); first.SetProp("gname", lab)
        for k in range(1, fm.GetNumAtoms()):               # the R of CO2R
            x = rw.GetAtomWithIdx(base + k)
            if x.GetAtomicNum() == 0 and not x.HasProp("generic"): x.SetProp("generic", "R"); x.SetProp("gname", "R")
        idx[a.uid] = base
        for k in range(fm.GetNumAtoms()):
            pos.append(a.xy + (dirv(37 * k) * 0.3 * k if k else 0))
            if fm.GetNumAtoms() > 1:                       # an abbreviation drawn out: remembered, so a molfile can
                rw.GetAtomWithIdx(base + k).SetProp("cd_group", f"{base}:{lab}")   # store it as a contracted group
    BT = Chem.BondType
    for b in m.bonds:
        if b.style in ("dash", "dot") or b.a.uid not in idx or b.b.uid not in idx: continue
        t = {1: BT.SINGLE, 2: BT.DOUBLE, 3: BT.TRIPLE}.get(dk.get(id(b), b.order), BT.SINGLE)
        if b.style == "dative": t = BT.DATIVE
        i, j = idx[b.a.uid], idx[b.b.uid]; rw.AddBond(i, j, t); bd = rw.GetBondBetweenAtoms(i, j)
        if bd.GetBeginAtomIdx() != i: bd = rw.GetBondBetweenAtoms(i, j)
        if b.style == "wedge": bd.SetBondDir(Chem.BondDir.BEGINWEDGE)
        elif b.style == "hash": bd.SetBondDir(Chem.BondDir.BEGINDASH)
        elif b.style == "wavy": bd.SetBondDir(Chem.BondDir.UNKNOWN)
    mol = rw.GetMol(); conf = Chem.Conformer(mol.GetNumAtoms())
    for k, p in enumerate(pos): conf.SetAtomPosition(k, Point3D(float(p[0]), float(p[1]), 0.0))
    mol.AddConformer(conf, assignId=True)
    try: Chem.SanitizeMol(mol)
    except Exception: mol.UpdatePropertyCache(strict=False)
    return mol, idx

def from_molfile(src, labels=None, rotate=0.0, flip=False, align=None, at=(0, 0), contract=True):
    """Mol from a MDL molfile (a path, or the text itself; V2000 or V3000), as exported by ChemDraw: the drawing's own
    layout kept (scaled so the median bond is 1 BU), wedges, hashes and wavy bonds (narrow end at the bond's first atom),
    charges, radicals, heteroatom labels with their hydrogens (OH, NH2), explicit H atoms kept as drawn, atom aliases
    (OMe, Boc...) as labels, and abbreviations stored as contracted superatoms (SUP groups) collapsed back into one label
    (contract=False draws them out). Atom names are the molfile's atom indices from 0; labels={i: 'R'} relabels;
    align=(i, j, deg) or (i, j, deg, k) turns the drawing as from_smiles does. A 3D file (an SDF conformer) or a 0D one
    (no coordinates) has no drawing to keep: it is laid out afresh as from_smiles lays it out (a note says so), without
    its H atoms, its stereo read from the 3D shape or the 0D file's parity flags, its aliases and SUP groups kept."""
    from rdkit import Chem
    text = src
    if "\n" not in str(src) and os.path.exists(str(src)): text = open(src).read()
    rm = Chem.MolFromMolBlock(text, sanitize=False, removeHs=False, strictParsing=False)
    if rm is None: raise ValueError("not a molfile that RDKit can read")
    BT = Chem.BondType
    if any(b.GetBondType() == BT.AROMATIC for b in rm.GetBonds()):
        Chem.FastFindRings(rm)
        try: Chem.Kekulize(rm, clearAromaticFlags=True)
        except Exception: pass
    try: Chem.SanitizeMol(rm, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    except Exception: rm.UpdatePropertyCache(strict=False)
    n = rm.GetNumAtoms(); P = rm.GetConformer().GetPositions() if n else np.zeros((0, 3))
    drop, relab, place, grp = set(), {}, {}, {}
    if contract:
        for sg in Chem.GetMolSubstanceGroups(rm):
            if not sg.HasProp("TYPE") or sg.GetProp("TYPE") != "SUP" or not sg.HasProp("LABEL"): continue
            inside = set(sg.GetAtoms())
            cross = [b for b in rm.GetBonds() if (b.GetBeginAtomIdx() in inside) != (b.GetEndAtomIdx() in inside)]
            if len(cross) > 1: continue                    # a group bonded twice stays drawn out
            keep = (cross[0].GetBeginAtomIdx() if cross[0].GetBeginAtomIdx() in inside else cross[0].GetEndAtomIdx()) if cross \
                else min(inside)
            relab[keep] = sg.GetProp("LABEL"); grp[keep] = inside; drop |= inside - {keep}
            if not cross: place[keep] = list(inside)
    dim = "" if n < 2 else "3D" if np.ptp(P[:, 2]) > 0.01 else "0D" if np.ptp(P[:, :2], axis=0).max() < 1e-4 else ""
    if dim:                                                 # a 3D conformer (an SDF download) or no layout at all (0D):
        if dim == "0D": Chem.AssignAtomChiralTagsFromMolParity(rm)   # laid out as from_smiles lays it out, names kept,
                                                            # its stereo read from the 0D file's parity flags (from a 3D
                                                            # shape, RDKit's reader has read it already)
        for at_ in rm.GetAtoms(): at_.SetIntProp("_mi", at_.GetIdx())
        hv = Chem.RemoveHs(rm, sanitize=False); smi = Chem.MolToSmiles(hv, canonical=False)
        nm = [hv.GetAtomWithIdx(k).GetIntProp("_mi") for k in hv.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"]]
        ix = {k: s for s, k in enumerate(nm)}
        for k in tuple(align or ())[:2] + tuple(align or ())[3:4]:
            if k not in ix: raise ValueError(f"from_molfile align: atom {k} is not drawn " + (f"(a {dim} molfile is drawn "
                                             f"without its H atoms)" if k in range(n) else f"(the file's atoms are 0 to {n - 1})"))
        print(f"bondline: a {dim} molfile, laid out afresh as from_smiles({smi!r}) lays it out")
        m = from_smiles(smi, rotate, flip, align and tuple(ix[k] if t != 2 else k for t, k in enumerate(align)), at,
                        explicit_h=True, abbrev=False)
        pos = {}
        for a in list(m.atoms):
            a.name = nm[a.name] if a.name < len(nm) else n + a.name - len(nm)   # (an H it adds: after the file's atoms)
            pos[a.name] = np.array(a.xy, float)
            if a.name in drop: m.remove(a); continue        # its SUP groups contracted and its aliases written, as a 2D
            if a.name in relab:                             # file's are
                a.label = relab[a.name]; a.charge = sum(rm.GetAtomWithIdx(k).GetFormalCharge() for k in grp[a.name])
            elif a.name < n and rm.GetAtomWithIdx(a.name).HasProp("molFileAlias"): a.label = rm.GetAtomWithIdx(a.name).GetProp("molFileAlias")
            if labels and a.name in labels: a.label = labels[a.name]
        for k, ins in place.items():                        # (a group bonded to nothing: from where its atoms were, drawn
            a = next(a for a in m.atoms if a.name == k); a.xy = np.mean([pos[i] for i in ins if i in pos], 0)   # out,
            rest = [y for y in m.atoms if y is not a and not y.hidden]   # in to 2 BU from the nearest atom, as a 2D
            if not rest: continue                                         # file sets it, clear of the others by 1.6)
            c = min(rest, key=lambda y: norm(y.xy - a.xy)); d = unit(a.xy - c.xy)
            for r in (2.0, 2.5, 3.0):
                if r < norm(a.xy - c.xy) and all(norm(c.xy + d * r - y.xy) >= 1.6 for y in rest): a.xy = c.xy + d * r; break
        return m
    cf = rm.GetConformer()
    xy = np.array([[cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y] for i in range(n)], float)
    if rm.GetNumBonds():
        xy /= np.median([norm(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()]) for b in rm.GetBonds()]) or 1.0
    m = Mol(); A = {}
    for at_ in rm.GetAtoms():
        i = at_.GetIdx()
        if i in drop: continue
        s = at_.GetSymbol(); h = at_.GetTotalNumHs()
        if i in relab: lab = relab[i]
        elif at_.HasProp("molFileAlias"): lab = at_.GetProp("molFileAlias")
        elif s == "C" and not at_.GetIsotope(): lab = "C"
        elif at_.HasProp("_MolFileRLabel"): lab = "R" + at_.GetProp("_MolFileRLabel")   # R# (M  RGP): R1, R2 (its
        elif s in ("*", "R", "R#"): lab = "R"                                            # number is no isotope)
        elif at_.GetIsotope(): lab = _iso_label(s, at_.GetIsotope(), h, at_.GetDegree())
        else: lab = s + ("H" if h == 1 else f"H{h}" if h else "")
        q = None; g = [rm.GetAtomWithIdx(k) for k in grp.get(i, (i,))]; net = sum(x.GetFormalCharge() for x in g)
        if labels and i in labels: lab = labels[i]
        elif mq := re.fullmatch(r"(.*\w)([-+−])(\d*)", lab):  # a sign the file's label writes (NMe3+, SO3-) is its charge
            lab, q = mq.group(1), int(mq.group(3) or 1) * (1 if mq.group(2) == "+" else -1)
            if net:                                         # unless its atoms carry one: Fe2+ on Fe(2+) is Fe at +2
                q = net; n_ = str(abs(net))
                if abs(net) > 1 and not mq.group(3) and lab.endswith(n_): lab = lab[:-len(n_)]
        a = m.atom(lab, xy[place[i]].mean(0) if i in place else xy[i], name=i)
        if not re.search(r"[-+−]\d*$", lab):                # a SUP group's net charge and radical on its label (NMe3+), an
            a.charge = net if q is None else q; a.radical = any(x.GetNumRadicalElectrons() for x in g)   # alias its atom's,
            if len(g) == 1 and _iso_split(lab)[1] == s + ("H" if h == 1 else f"H{h}" if h else "") or lab == "C":   # unless the user's label
                _nb_read(a, s, at_.GetNumRadicalElectrons(), h)   # writes it; a carbene's pair (13C too) as from_smiles has it
        A[i] = a
    either = []
    for b in rm.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i not in A or j not in A: continue
        t = b.GetBondType(); pr = b.GetPropsAsDict()     # V2000 stereo 1/6/4, V3000 CFG 1/3/2: wedge, hash, wavy
        v2, v3 = int(pr.get("_MolFileBondStereo", 0)), int(pr.get("_MolFileBondCfg", 0))
        sty = {1: "wedge", 6: "hash", 4: "wavy"}.get(v2) or {1: "wedge", 3: "hash", 2: "wavy"}.get(v3, "plain")
        if t == BT.DATIVE: sty = "dative"
        order = {BT.DOUBLE: 2, BT.TRIPLE: 3}.get(t, 1)
        if order > 1:
            if order == 2 and (v2 == 3 or v3 == 2): either.append((i, j))   # a crossed (either) double bond
            sty = "plain"
        m.bond(A[i], A[j], order, sty)
    far = lambda c, b: b.b if b.a is c else b.a
    for i, j in either:                                     # its unknown E/Z drawn as IUPAC draws it: a wavy bond to one
        cb = [(c, b) for c in (A[i], A[j]) for b in m.bonds if c in (b.a, b.b) and b.order == 1 and b.style == "plain"]
        if cb:                                              # of its substituents, one without a double bond of its own if
            c, b = min(cb, key=lambda t: (any(o.order > 1 for o in m.bonds if far(*t) in (o.a, o.b)), bool(m.ring_of(t[1]))))
            m.bond(c, far(c, b), 1, "wavy")                 # (it can: a wavy bond there would unsettle that one too; a chain
                                                            # bond before a ring bond; restyled in place, narrow end at c: no
                                                            # unbond(), which would swing a gem pair)
    if align:                                               # as from_smiles: (i, j, deg), and k to the left of i->j
        for k in (*align[:2], *align[3:4]):            # (a list as well as a tuple)
            if k not in A: raise ValueError(f"from_molfile align: atom {k} " + ("is inside an abbreviation (SUP group) here; pass "
                                            "contract=False" if k in drop else f"is not in the file (atoms 0 to {n - 1})"))
        i, j, deg = align[:3]; m.rotate(-ang(A[j].xy - A[i].xy))              # i->j pointing right, k above it,
        if len(align) > 3 and A[align[3]].xy[1] < A[i].xy[1]: m.flip(vertical=True)   # then turned to deg
        m.rotate(deg)
    if rotate: m.rotate(rotate)
    if flip: m.flip()
    return m.move(*(np.array(at, float) - m.center()))
def to_molfile(m, path=None, expand=True):
    """The drawing as an MDL molfile (V2000; returns the text, and writes it to `path` if given), for ChemDraw or any
    other program: the layout as drawn (1 BU = 1.5 molfile units, RDKit's bond length), wedges and hashes, charges and
    radicals. Abbreviations (OMe, Ph, Boc...) are drawn out as real atoms, laid out around the atom they hang from
    while every drawn atom keeps its place; expand=False writes them as labelled pseudo-atoms (aliases) instead.
    Partial bonds and eta centroids are left out."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point2D
    if expand:
        rm, idx = to_rdkit(m)
        fixed = {idx[a.uid]: Point2D(*(a.xy * 1.5)) for a in m.atoms if a.uid in idx}
        rdDepictor.Compute2DCoords(rm, coordMap=fixed)
        # RDKit may not honour the fixed coordinates exactly in a bridged ring system (it can even return the mirror
        # image, which with the wedges written as drawn would be the enantiomer): fit its layout onto the drawing
        # (rotation, shift, reflection if that fits better), then put every drawn atom back exactly where it is drawn
        cf = rm.GetConformer(); ks = sorted(fixed)
        Q = np.array([[cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y] for i in range(rm.GetNumAtoms())])
        T = np.array([[fixed[i].x, fixed[i].y] for i in ks]); Pk = Q[ks]
        best = None
        for refl in (False, True):
            P = Pk * ([-1, 1] if refl else [1, 1]); pc, tc = P.mean(0), T.mean(0)
            U, _, Vt = np.linalg.svd((P - pc).T @ (T - tc)); R = U @ Vt
            if np.linalg.det(R) < 0: U[:, -1] *= -1; R = U @ Vt
            err = float(np.sqrt((((P - pc) @ R + tc - T) ** 2).sum(1).mean()))
            if best is None or err < best[0]: best = (err, refl, R, pc, tc)
        _, refl, R, pc, tc = best
        Q = (Q * ([-1, 1] if refl else [1, 1]) - pc) @ R + tc
        for i in range(rm.GetNumAtoms()):
            x, y = (fixed[i].x, fixed[i].y) if i in fixed else Q[i]
            cf.SetAtomPosition(i, (float(x), float(y), 0.0))
        rm = Chem.RWMol(rm); Chem.Kekulize(rm, clearAromaticFlags=True); BT = Chem.BondType; dk = _deloc_kek(m)[0]
        for b in m.bonds:                                   # the drawn double bonds stay where they were drawn (a deloc()
            if b.style in ("dash", "dot") or b.a.uid not in idx or b.b.uid not in idx: continue   # ring's: its Kekule form)
            bd = rm.GetBondBetweenAtoms(idx[b.a.uid], idx[b.b.uid]); o = dk.get(id(b), b.order)
            if bd is not None and b.style != "dative": bd.SetBondType({1: BT.SINGLE, 2: BT.DOUBLE, 3: BT.TRIPLE}.get(o, BT.SINGLE))
        rm = rm.GetMol()
    else:
        rw = Chem.RWMol(); idx = {}; BT = Chem.BondType; dk, dq, dr = _deloc_kek(m)
        for a in m.atoms:
            if a.hidden: continue
            iso, lab = _iso_split(a.label if a.drawn else "C"); u = label_units(lab)
            el = re.sub(r"\d+'*$", "", u[0]) if u else "C"
            if len(u) <= 2 and u[0] == el and el in ELEM2 | ELEM1 and (len(u) == 1 or u[1].startswith("H")): A_ = Chem.Atom(el); A_.SetIsotope(iso)
            else: A_ = Chem.Atom(0); A_.SetProp("molFileAlias", a.label)
            A_.SetFormalCharge(a.charge + dq.get(a.uid, 0))
            if _nb_rad(a, A_.GetSymbol()) or a.uid in dr:     # (a carbene's pair too; a neutral Cp's odd carbon)
                A_.SetNumRadicalElectrons(_nb_rad(a, A_.GetSymbol()) + (a.uid in dr))
            idx[a.uid] = rw.AddAtom(A_)
        for b in m.bonds:
            if b.style in ("dash", "dot") or b.a.uid not in idx or b.b.uid not in idx: continue
            t = BT.DATIVE if b.style == "dative" else {1: BT.SINGLE, 2: BT.DOUBLE, 3: BT.TRIPLE}.get(dk.get(id(b), b.order), BT.SINGLE)
            k = rw.AddBond(idx[b.a.uid], idx[b.b.uid], t) - 1; bd = rw.GetBondWithIdx(k)
            if b.style == "wedge": bd.SetBondDir(Chem.BondDir.BEGINWEDGE)
            elif b.style == "hash": bd.SetBondDir(Chem.BondDir.BEGINDASH)
            elif b.style == "wavy": bd.SetBondDir(Chem.BondDir.UNKNOWN)
        rm = rw.GetMol(); rm.UpdatePropertyCache(strict=False)
        cf = Chem.Conformer(rm.GetNumAtoms())
        for a in m.atoms:
            if a.uid in idx: cf.SetAtomPosition(idx[a.uid], (float(a.xy[0] * 1.5), float(a.xy[1] * 1.5), 0.0))
        rm.AddConformer(cf, assignId=True)
    if expand:                                              # abbreviations drawn out become contracted SUP groups,
        groups = {}                                         # as ChemDraw writes them (from_molfile collapses them)
        for at_ in rm.GetAtoms():
            if at_.HasProp("cd_group"): groups.setdefault(at_.GetProp("cd_group"), []).append(at_.GetIdx())
        for key, ids in groups.items():
            sg = Chem.CreateMolSubstanceGroup(rm, "SUP")
            for i in ids: sg.AddAtomWithIdx(i)
            for bd in rm.GetBonds():
                if (bd.GetBeginAtomIdx() in ids) != (bd.GetEndAtomIdx() in ids): sg.AddBondWithIdx(bd.GetIdx())
            sg.SetProp("LABEL", key.split(":", 1)[1])
    dirs = {}
    for b in m.bonds:                                       # the wedges as drawn, narrow end first
        if b.style in ("wedge", "hash", "wavy") and b.a.uid in idx and b.b.uid in idx:
            dirs[(idx[b.a.uid], idx[b.b.uid])] = {"wedge": 1, "hash": 6, "wavy": 4}[b.style]
    txt = Chem.MolToMolBlock(rm, kekulize=False)
    lines = txt.split("\n"); na, nb = int(lines[3][:3]), int(lines[3][3:6])
    for k in range(4 + na, 4 + na + nb):                    # write the stereo flags ourselves, in the drawn direction
        i, j = int(lines[k][:3]) - 1, int(lines[k][3:6]) - 1
        if (i, j) in dirs: lines[k] = lines[k][:9] + f"{dirs[(i, j)]:3d}" + lines[k][12:]
        elif (j, i) in dirs: lines[k] = f"{j + 1:3d}{i + 1:3d}" + lines[k][6:9] + f"{dirs[(j, i)]:3d}" + lines[k][12:]
        else: lines[k] = lines[k][:9] + "  0" + lines[k][12:]
    txt = "\n".join(lines)
    if path: open(path, "w").write(txt)
    return txt
# what a generic group is read as, at both ends of its range: R the lowest-ranking alkyl other than methyl (ethyl) and
# a very high one, X fluoride and iodide, and two different names (R, R') told apart by isotopes, first one way round,
# then the other; a descriptor that differs between the two readings depends on what the groups stand for
_FILL = ({"R": "CC", "X": "F"}, {"R": "C(C(C)(C)C)(C(C)(C)C)C(C)(C)C", "X": "I"})
def _fill_generic(mol, fill, rev=False):
    """A copy of a to_rdkit molecule with each generic dummy (R, X) turned into the group `fill` gives for its family."""
    from rdkit import Chem
    rw = Chem.RWMol(mol); cf = rw.GetConformer()
    names = sorted({a.GetProp("gname") for a in rw.GetAtoms() if a.HasProp("gname")}, reverse=rev)
    for at in list(rw.GetAtoms()):
        fam = at.GetProp("generic") if at.HasProp("generic") else None
        if at.GetAtomicNum() or fam not in fill: continue
        f = Chem.MolFromSmiles(fill[fam]); i = at.GetIdx(); p = cf.GetAtomPosition(i); mp = {0: i}
        at.SetAtomicNum(f.GetAtomWithIdx(0).GetAtomicNum()); at.SetNoImplicit(False); at.ClearProp("molFileAlias")
        g = at.GetProp("gname") if at.HasProp("gname") else fam
        if len(names) > 1 and g in names: at.SetIsotope(100 + names.index(g))
        for x in f.GetAtoms():
            if x.GetIdx(): mp[x.GetIdx()] = rw.AddAtom(Chem.Atom(x.GetAtomicNum())); cf.SetAtomPosition(mp[x.GetIdx()], p)
        for b in f.GetBonds(): rw.AddBond(mp[b.GetBeginAtomIdx()], mp[b.GetEndAtomIdx()], b.GetBondType())
    out = rw.GetMol()
    try: Chem.SanitizeMol(out)
    except Exception: out.UpdatePropertyCache(strict=False)
    return out
def stereo_report(m, quiet=False):
    """CIP labels read back from the drawing: {'atoms': {Atom: 'R'/'S'}, 'bonds': {(a, b): 'E'/'Z'}}. Labels count as the
    atoms they stand for (OMs, OTBS, CH2OH...); a generic R counts as an alkyl group and X as a halogen, and a descriptor
    that depends on which one they are is '?'. Stereocentres drawn with no wedge or hash are listed under 'unspecified'
    (a key there only when there are any) and printed as such. A label that cannot be read is named in the printed line."""
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    mol, idx = to_rdkit(m); inv = {v: k for k, v in idx.items()}; ua = {a.uid: a for a in m.atoms}
    def lin(at):                                              # the middle atom of an allene, ketene, isocyanate or azide:
        return sum(x.GetBondTypeAsDouble() >= 2 for x in at.GetBonds()) >= 2 and Chem.GetPeriodicTable().GetNOuterElecs(
            at.GetAtomicNum()) - at.GetFormalCharge() - at.GetTotalValence() <= 0   # no lone pair (a sulfine's S is bent)
    def cip(mol):
        Chem.AssignChiralTypesFromBondDirs(mol); Chem.DetectBondStereochemistry(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        P = mol.GetConformer().GetPositions()[:, :2]
        for bd in mol.GetBonds():
            if bd.GetBondType() != Chem.BondType.DOUBLE: continue
            a0, a1 = bd.GetBeginAtom(), bd.GetEndAtom(); i, j = a0.GetIdx(), a1.GetIdx()
            ni = [x.GetIdx() for x in a0.GetNeighbors() if x.GetIdx() != j and x.GetIdx() in inv]   # drawn atoms only: a
            nj = [x.GetIdx() for x in a1.GetNeighbors() if x.GetIdx() != i and x.GetIdx() in inv]   # label's own (C=NOH's O)
            if not ni or not nj or lin(a0) or lin(a1):        # sit anywhere; and no E/Z through a cumulated centre
                bd.SetStereo(Chem.BondStereo.STEREONONE); continue
            if bd.GetStereo() != Chem.BondStereo.STEREONONE: continue   # a double bond whose only neighbour bond on one side
            if any(bd.IsInRingSize(k) for k in range(3, 8)): continue   # carries a stereocentre's wedge (RDKit keeps one
            u = P[j] - P[i]; c0, c1 = cross(u, P[ni[0]] - P[i]), cross(u, P[nj[0]] - P[i])   # direction a bond) is read
            v0, v1 = norm(P[ni[0]] - P[i]), norm(P[nj[0]] - P[i])                             # straight off the drawing,
            if abs(c0) < 0.02 * norm(u) * v0 or abs(c1) < 0.02 * norm(u) * v1: continue      # unless one lies on its line
            bd.SetStereoAtoms(ni[0], nj[0])
            bd.SetStereo(Chem.BondStereo.STEREOCIS if (c0 > 0) == (c1 > 0) else Chem.BondStereo.STEREOTRANS)
        try: rdCIPLabeler.AssignCIPLabels(mol)
        except Exception: pass
        A = {at.GetIdx(): at.GetProp("_CIPCode") for at in mol.GetAtoms() if at.HasProp("_CIPCode") and at.GetIdx() in inv}
        B = {(bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()): bd.GetProp("_CIPCode") for bd in mol.GetBonds()
             if bd.HasProp("_CIPCode") and bd.GetBeginAtomIdx() in inv and bd.GetEndAtomIdx() in inv}
        U = {k for k, c in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=True)   # a
             if c == "?" and k in inv and (mol.GetAtomWithIdx(k).GetSymbol() != "N" or not mol.GetAtomWithIdx(k).GetTotalNumHs()
                                           and mol.GetAtomWithIdx(k).GetFormalCharge() > 0)}   # stereocentre with no wedge (not
                                                     # an aziridine N, fixed and never wedged, or an R3NH+; an R4N+ is one)
        return A, B, U
    gen = any(at.HasProp("generic") and at.GetProp("generic") in _FILL[0] for at in mol.GetAtoms())
    runs = [cip(_fill_generic(mol, f, rev=k > 0)) for k, f in enumerate(_FILL)] if gen else [cip(mol)]
    out = {"atoms": {}, "bonds": {}}
    for kind, key in ((0, "atoms"), (1, "bonds")):
        for k in sorted(set().union(*(r[kind] for r in runs))):
            vs = {r[kind].get(k) for r in runs}
            lab = vs.pop() if len(vs) == 1 else "?"
            if kind == 0: out["atoms"][ua[inv[k]]] = lab
            else: out["bonds"][(ua[inv[k[0]]], ua[inv[k[1]]])] = lab
    un_ = [ua[inv[k]] for k in sorted(set().union(*(r[2] for r in runs)) - set().union(*(r[0] for r in runs)))]
    if un_: out["unspecified"] = un_                          # (only when there are any: the dict reads as before)
    if not quiet:
        s = ", ".join([f"{a!r}={c}" for a, c in out["atoms"].items()] + [f"{a!r}=unspecified" for a in un_]) or "no stereocentres"
        e = ", ".join(f"{a!r}={b!r}:{c}" for (a, b), c in out["bonds"].items())
        notes = []
        if "?" in list(out["atoms"].values()) + list(out["bonds"].values()):
            notes.append("? depends on what the R or X group stands for")
        un = sorted({at.GetProp("unread") for at in mol.GetAtoms() if at.HasProp("unread")})
        if un and (out["atoms"] or out["bonds"]):
            notes.append("label" + "s" * (len(un) > 1) + " " + ", ".join(repr(u) for u in un) + " not read as atoms: check "
                         "descriptors near " + ("them" if len(un) > 1 else "it") + " by hand")
        print("stereo:", s + (("; " + e) if e else "") + "".join(f" ({n})" for n in notes))
    return out
def _ez_wrong(rm):
    """How many E/Z double bonds of the SMILES rm's 2D layout draws the other way round (or with a substituent in line):
    CoordGen draws trans-cyclooctene's E bond Z."""
    from rdkit import Chem
    BS = Chem.BondStereo; P = rm.GetConformer().GetPositions()[:, :2]; n = 0
    for b in rm.GetBonds():
        st = b.GetStereo()
        if st not in (BS.STEREOE, BS.STEREOZ, BS.STEREOCIS, BS.STEREOTRANS) or len(b.GetStereoAtoms()) != 2: continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); s0, s1 = b.GetStereoAtoms()
        u = P[j] - P[i]; c0, c1 = cross(u, P[s0] - P[i]), cross(u, P[s1] - P[i])
        n += abs(c0) < 1e-6 or abs(c1) < 1e-6 or ((c0 > 0) == (c1 > 0)) != (st in (BS.STEREOZ, BS.STEREOCIS))
    return n

def _deloc_kek(m):
    """The pi system of each ring drawn with deloc()'s circle (its bonds drawn single), for the export: ({id(bond): order}
    of a Kekule form, _kek()'s, each ring after the ones before it, a double bond they gave a shared bond kept;
    {uid: charge}, a charged ring's charge on atoms chosen with the Kekule form by _deloc_q(), as in Cp-, C7H7+,
    pyrylium's O+ and indenyl-, else on an atom left without a double bond, else the ring's first; {uid}, the carbon a
    neutral odd ring leaves without a double bond, which takes one radical electron: a sandwich's Cp is C5H5, as
    formula() counts it, not a cyclopentadiene)."""
    rs = [d for d in getattr(m, "_deloc", []) if d["ring"]]
    if not rs: return {}, {}, set()
    old = {id(b): b.order for b in m.bonds}; q = {}
    for d in rs:
        at = list(d["atoms"]); n = len(at); bs = [m.find(at[i], at[(i + 1) % n]) for i in range(n)]
        if any(b is None for b in bs): continue
        k = next((i for i, b in enumerate(bs) if b.order > 1), None)   # (fused: the shared double bond closes the ring)
        if k is not None: at = at[k + 1:] + at[:k + 1]; bs = bs[k + 1:] + bs[:k + 1]
        for b, o in zip(bs, _kek(m, at, True)): b.order = max(b.order, o)
    kek = {id(b): b.order for b in m.bonds if b.order != old[id(b)]}
    for d in rs:
        if d["charge"]:
            x = next((a for a in d["atoms"] if all(b.order == 1 for b in m.bonds if a in (b.a, b.b))), d["atoms"][0])
            q[x.uid] = q.get(x.uid, 0) + d["charge"]
    for b in m.bonds: b.order = old[id(b)]
    kek, q = (_deloc_q(m, rs, kek) if q or any(a.charge for d in rs for a in d["atoms"]) else None) or (kek, q)
    rad = {a.uid for d in rs if not d["charge"] for a in d["atoms"] if m._elem(a) == "C" and not a.charge and a.uid not in q
           and not a.radical and all(kek.get(id(b), b.order) == 1 for b in m.bonds if a in (b.a, b.b))}
    return kek, q, rad
def _deloc_q(m, rs, kek):
    """_deloc_kek() for deloc() rings with a charge: the charge sites and a Kekule form found together, after every ring
    is known (so neither the deloc() order nor the atom a ring starts at matters). Each ring's charge goes on |charge|
    of its atoms, a heteroatom first (pyrylium's O+, an imidazolium's N+, a pyrrolide's N-), then one in no other
    ring, no two sites bonded if it can be helped: a C+ or C- (or N-, O-) site keeps no double bond, an N+ or O+ one
    takes one more. Accepted if every other ring atom with room for a double bond gets exactly one (a perfect matching
    on the ring bonds, kek's double bonds tried first). None if no choice of sites works."""
    import itertools
    E = []; U = []; inr = {}
    for d in rs:
        at = d["atoms"]; n = len(at); bs = [m.find(at[i], at[(i + 1) % n]) for i in range(n)]
        if any(b is None for b in bs): continue
        E += [b for b in bs if all(b is not y for y in E)]
        for a in at:
            inr[id(a)] = inr.get(id(a), 0) + 1
            if all(a is not y for y in U): U.append(a)
    eid = {id(b) for b in E}
    def room(x):                                           # bonds left at x beyond its single ring bonds
        own = sum(int(re.sub(r"\D", "", y) or 1) for y in label_units(x.label)[1:]) if x.drawn else 0
        rb = [b for b in m.bonds if x in (b.a, b.b)]
        return (VALENCE.get(m._elem(x), 4) - own - sum(b.order for b in rb if id(b) not in eid)
                - sum(1 for b in rb if id(b) in eid))
    rm = {id(x): room(x) - (m._elem(x) == "C" and x.charge != 0) * 99 + (m._elem(x) != "C") * x.charge for x in U}
    fixed = [b for b in E if b.order > 1]; done = {id(y) for b in fixed for y in (b.a, b.b)}
    def opts(d):                                           # a ring's candidate sites, best first
        c = d["charge"]; s = 1 if c > 0 else -1
        ok = [a for a in d["atoms"] if id(a) not in done and (s > 0 and m._elem(a) != "C" or rm[id(a)] >= 1)]
        ok.sort(key=lambda a: (m._elem(a) == "C", {"N": 0, "P": 1}.get(m._elem(a), 2), inr[id(a)] > 1, a.uid))   # (N+ before
                                                           # O+ or S+, as thiazolium is drawn; then not ring order)
        cs = [t for t in itertools.combinations(ok, abs(c))]
        cs.sort(key=lambda t: sum(1 for x, y in itertools.combinations(t, 2) if m.find(x, y)))
        return [[(a, s) for a in t] for t in cs]
    ch = [d for d in rs if d["charge"]]
    for k_, pick in enumerate(itertools.product(*[opts(d) for d in ch])):
        if k_ > 5000: break                                # (no valid form: an impossible charge pattern)
        st = [p for t in pick for p in t]
        if len({id(a) for a, _ in st}) < len(st): continue
        r = dict(rm)
        for a, s in st: r[id(a)] = -99 if m._elem(a) == "C" else r[id(a)] + s
        need = [x for x in U if r[id(x)] >= 1 and id(x) not in done]; nid = {id(x) for x in need}
        if len(need) % 2: continue                         # (an odd count has no perfect matching)
        nb = {id(x): sorted([(b.b if b.a is x else b.a, b) for b in E if x in (b.a, b.b) and b.order == 1],
                            key=lambda t: kek.get(id(t[1]), 1) < 2) for x in need}
        def go(i, used):
            while i < len(need) and id(need[i]) in used: i += 1
            if i == len(need): return []
            x = need[i]
            for y, b in nb[id(x)]:
                if id(y) in nid and id(y) not in used:
                    rest = go(i + 1, used | {id(x), id(y)})
                    if rest is not None: return [b] + rest
            return None
        mt = go(0, set())
        if mt is not None:
            q = {}
            for a, s in st: q[a.uid] = q.get(a.uid, 0) + s
            return {id(b): 2 for b in mt}, q
    return None
def _nb_read(a, s, r, h=0):
    """The carbene rule, read (from_smiles, from_molfile): r radical electrons on an atom of element s. Two on C, Si, N or
    P (four on C, Si: atomic carbon) are a carbene's or nitrene's non-bonding electrons, drawn as pairs (with a nitrene's
    or an anion's own pair), not as a radical; the pairs are the atom's own (LP.own: copy() keeps them, Mol.bond() trims
    them when a bond to the atom uses them) and h, its H count, is kept for a skeletal carbon, whose label does not say
    it. _nb_rad() writes them back. True if the rule applied."""
    if not ((r == 2 and s in ("C", "Si", "N", "P")) or (r == 4 and s in ("C", "Si"))): return False
    a.radical = False; a._nb_h = h
    for l in a.add_lps(r // 2 + max(0, (s in ("N", "P")) - a.charge)): l.own = True
    return True
def _nb_rad(a, el):
    """The carbene rule, written (to_rdkit, to_molfile): the radical electrons of atom a, read as element el (its radical,
    and two for each pair a carbene or nitrene has beyond the atom's own: a nitrene's or an anion's, a pair given to a
    dative bond counted), as _nb_read() reads them."""
    dv = _dv(a.mol, a) if hasattr(a, "_nb_h") and a.mol is not None else 0   # (a pair a dative bond took is still one)
    lx = max(0, len(a.lps) + dv + bool(a.ambi) - max(0, (el in ("N", "P")) - a.charge)) if el in ("C", "Si", "N", "P") else 0
    return int(a.radical) + 2 * lx


__all__ = [n for n in list(globals()) if not n.startswith("__")]   # every name, for the other parts
