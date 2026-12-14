"""bondline engine: label chemistry (formulas of labels and structures, what a label stands for: GROUPS ...
label_formula, formula, hill, label_mol, _read_label, _read_ion, _read_units; the valence tables _VAL and _VE, which check()
reads too), RDKit and molfile conversion (to_rdkit, from_molfile, to_molfile, _fill_generic; deloc() rings and the
carbene rule: _deloc_kek, _deloc_q, _nb_read, _nb_rad), stereo perception (stereo_report, _ez_wrong), and the
substrate-scope helpers (scope_product, scope_values)."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
from ._smiles import *  # noqa: F401,F403


GROUPS = {"Me": "C", "Et": "CC", "Pr": "CCC", "nPr": "CCC", "iPr": "C(C)C", "Bu": "CCCC", "nBu": "CCCC", "iBu": "CC(C)C",
          "sBu": "C(C)CC", "tBu": "C(C)(C)C", "Ph": "c1ccccc1", "C6H5": "c1ccccc1", "C6F5": "c1c(F)c(F)c(F)c(F)c1F", "Bn": "Cc1ccccc1", "Ar": "c1ccccc1", "PMP": "c1ccc(OC)cc1",
          "Ac": "C(C)=O", "Bz": "C(=O)c1ccccc1", "Boc": "C(=O)OC(C)(C)C", "Cbz": "C(=O)OCc1ccccc1", "Ts": "S(=O)(=O)c1ccc(C)cc1",
          "Ms": "S(=O)(=O)C", "Tf": "S(=O)(=O)C(F)(F)F", "TMS": "[Si](C)(C)C", "TBS": "[Si](C)(C)C(C)(C)C",
          "OMe": "OC", "OEt": "OCC", "OAc": "OC(C)=O", "OTf": "OS(=O)(=O)C(F)(F)F", "OTs": "OS(=O)(=O)c1ccc(C)cc1",
          "OBn": "OCc1ccccc1", "OtBu": "OC(C)(C)C", "CO2H": "C(=O)O", "CO2Me": "C(=O)OC", "CO2Et": "C(=O)OCC",
          "CO2tBu": "C(=O)OC(C)(C)C", "CO2R": "C(=O)O*", "CHO": "C=O", "CN": "C#N", "NO2": "[N+](=O)[O-]",
          "NHMe": "NC", "NMe2": "N(C)C", "NHAc": "NC(C)=O", "NHBoc": "NC(=O)OC(C)(C)C", "SMe": "SC", "SiMe3": "[Si](C)(C)C",
          "CF3": "C(F)(F)F", "CCl3": "C(Cl)(Cl)Cl", "OH": "O", "NH2": "N", "NH": "N", "SH": "S",
          "TBDMS": "[Si](C)(C)C(C)(C)C", "TBDPS": "[Si](c1ccccc1)(c1ccccc1)C(C)(C)C", "TIPS": "[Si](C(C)C)(C(C)C)C(C)C",
          "TES": "[Si](CC)(CC)CC", "PMB": "Cc1ccc(OC)cc1", "MOM": "COC", "Cy": "C1CCCCC1", "THP": "C1CCCCO1", "Piv": "C(=O)C(C)(C)C",
          "Bpin": "B1OC(C)(C)C(C)(C)O1", "BMIDA": "[B-]12OC(=O)C[N+]1(C)CC(=O)O2", "ONf": "OS(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "NC": "[N+]#[C-]",
          "Nf": "S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "Ns": "S(=O)(=O)c1ccccc1[N+](=O)[O-]", "Dec": "CCCCCCCCCC",
          "Cp": "C1C=CC=C1", "Cp*": "C1(C)C(C)=C(C)C(C)=C1C", "NPhth": "N1C(=O)c2ccccc2C1=O",
          "Phth": "[C](=O)c1ccccc1[C]=O",                  # (phthaloyl: two bonds, both its C=O's)
          "IMes": "[C]1N(c2c(C)cc(C)cc2C)C=CN1c1c(C)cc(C)cc1C", "SIMes": "[C]1N(c2c(C)cc(C)cc2C)CCN1c1c(C)cc(C)cc1C",
          "IPr": "[C]1N(c2c(C(C)C)cccc2C(C)C)C=CN1c1c(C(C)C)cccc1C(C)C",   # (an NHC: its carbene C bonded to the metal)
          "SIPr": "[C]1N(c2c(C(C)C)cccc2C(C)C)CCN1c1c(C(C)C)cccc1C(C)C",
          "Mes": "c1c(C)cc(C)cc1C", "Tol": "c1ccc(C)cc1", "oTol": "c1ccccc1C", "9-BBN": "B1C2CCCC1CCC2", "Tr": "C(c1ccccc1)(c1ccccc1)c1ccccc1", "Ad": "C12CC3CC(CC(C3)C1)C2",
          "Pent": "CCCCC", "Hex": "CCCCCC", "Hept": "CCCCCCC", "Oct": "CCCCCCCC", "DMB": "Cc1ccc(OC)cc1OC",
          "Fmoc": "C(=O)OCC1c2ccccc2-c2ccccc21", "Troc": "C(=O)OCC(Cl)(Cl)Cl", "Alloc": "C(=O)OCC=C", "Teoc": "C(=O)OCC[Si](C)(C)C",
          "MEM": "COCCOC", "SEM": "COCC[Si](C)(C)C", "BOM": "COCc1ccccc1", "POM": "COC(=O)C(C)(C)C",
          "2-Py": "c1ccccn1", "3-Py": "c1cccnc1", "4-Py": "c1ccncc1", "2-Th": "c1cccs1", "3-Th": "c1ccsc1",   # (heteroaryls by
          "2-Fur": "c1ccco1", "3-Fur": "c1ccoc1", "1-Naph": "c1cccc2ccccc12", "2-Naph": "c1ccc2ccccc2c1",       # position, as
          "1-Np": "c1cccc2ccccc12", "2-Np": "c1ccc2ccccc2c1"}                                                    # scope tables)

_SUBST = {}
ONE_BOND = (set(GROUPS) - {"NH", "Phth"}) | {"R", "R'", "R''", "Hal"}   # labels that take exactly one bond (X is a halide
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
               "COD NMO TPAP IBX T3P TBHP DIPEA DABCO DME NMP MTBE DCE TFE HFIP HATU HBTU PyBOP DIC CDI DPPA LiTMP "
               "XPhos SPhos RuPhos Xantphos dppp DHP NHS TBAI TBAB DMPU".split())       # (not NCS: as a label it is the isothiocyanate N=C=S, as label_mol reads it)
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
    text reads it so (NMe3+, Ca2+, SO42- as NMe3^{+}, Ca^{2+}, SO4^{2−}; not NH4+); a leading sign raised too (−O2C as
    ^{−}O2C)."""
    v = re.sub("[ᵗⁱⁿˢᶜ](?=%s|C\\d)" % "|".join(ALKYL), lambda m: "tinsc"["ᵗⁱⁿˢᶜ".index(m.group())], v)   # ᵗBu, ⁱPr: tBu, iPr
    v = _typo(re.sub("[₀-₉]", lambda m: SUBCH[m.group()], v), minus=False).replace("′", "'").replace("″", "''")
    q = re.search(r"(?<=[\w)\]])(\d*)([+−-])$", v)
    if q:
        n = re.search(r"\^\{(\d*)[+−]\}$", _formula_markup(v) or ""); n = n.group(1) if n else ""
        v = v[:q.start(2) - len(n)] + "^{" + n + q.group(2).replace("-", "−") + "}"
    return re.sub(r"^((?:[2-4](?=[+−]|-O\d(?:P|S|As)O?$))?)([+−-])(?=[A-Z])", lambda m: "^{" + m.group(1) + m.group(2).replace("-", "−") + "}", v)
                                                  # a sign typed first, as on a left-hand anion (−O2C, +H3N, 2−O3PO):
                                                  # raised (a count and hyphen only on an oxo-anion's O's: 2-Py,
                                                  # 4-O2NC6H4 are names)
def _leftwards(units):                            # (for _anchor in _text)
    """A label typed as it reads leftwards, bonded at its last atom (R1R2N, (MeO)2P, tBuMe2SiO, PhCH2O, MeOCH2, H2NOC,
    MeCO, H2^{18}O), anchor-first (NR1R2, P(OMe)2, OSiMe2tBu, OCH2Ph, CH2OMe, CONH2, COMe, ^{18}OH2), or None. It
    starts with a part that hangs from something (H, a group, a halide, a bracket); an H belongs to the C before it
    (CH2), else to the atom after it (H2N); an O right after a C with two bonds to spare is its oxo (MeCO, MeCOCH2)."""
    hyd = lambda u: _ucore(u) in ("H", "D", "T") and u[:1] != "("
    atom = lambda u: bool(re.fullmatch(r"(?:\^\{\d+\})?(?:C|N|O|S|P|Se|Si|B)\d*", u)) or u in METALS_T   # (BrMgO)
    nr = sum(_ucore(u) in ("R", "Ar") for u in units) > 1                  # R1R2: numbers, not counts
    num = lambda u: 1 if nr and _ucore(u) in ("R", "Ar") else int(re.search(r"\d*$", u).group() or 1)
    def spare(i):                                  # bonds block i's C has left, its chain bond and groups taken
        j = max([x for x in range(i) if atom(bl[x][0])] or [-1])
        return (3 if _ucore(bl[i][0]) == "N" else 4) - sum(num(h) for h in bl[i][1:] if hyd(h)) - sum(num(b[0]) for b in bl[j + 1:i]) - (j >= 0)
    units = [x for u in units for x in (("C", u[1:]) if re.fullmatch(r"CH\d*", u) else (u,))]   # (P(O)CH2: its CH2 one unit)
    if tuple(units[:2]) == ("N", "C") and len(units) > 2 and _ucore(units[2]) == "C": units = ["CN"] + units[2:]   # NCCH2
    if len(units) > 2 and units[0] == "C" and re.fullmatch(r"(?:F|Cl)3", units[1]): units = [units[1], "C"] + units[2:]
                                                   # (CF3CO, CF3CH2, CCl3CH2O: its CF3 as F3C)
    if len(units) > 2 and hyd(units[0]) and _sub_unit(units[1]) and not hyd(units[1]) and units[1][:1] != "(":
        units = [units[1], units[0]] + units[2:]   # (HF2C, HMe2Si: the H on the atom, its groups before it)
    if len(units) < 2 or not (hyd(units[0]) or _sub_unit(units[0]) or units[0] == "CN" or
                              units[0] == "C" and units[1] in ("H3", "D3") and len(units) > 2): return None   # (CH3O, CH3CO: a methyl
                                                                                                  # hangs; CH3 alone is not leftwards)
    bl, hs = [], []                                # blocks [atom, its H's, oxo] or [group]; H's waiting for their atom
    for k, u in enumerate(units):
        c = k and atom(units[k - 1]) and _ucore(units[k - 1])
        if hyd(u) and c == "C": bl[-1].append(u)
        elif hyd(u) and k + 1 < len(units) and atom(units[k + 1]): hs.append(u)
        elif c in ("S", "P", "Se") and _ucore(u) in ("O", "(O)"):              # SO2, SO, PO, P(O), SeO: its oxo O's
            if u not in (("O", "O2", "(O)") if c == "S" else ("O", "(O)")): return None
            bl[-1].append(u)
        elif c == "C" and re.fullmatch(r"(?:\^\{\d+\})?O|\((?:=)?O\)", u) and spare(len(bl) - 1) >= 3: bl[-1].append(u)
        elif hyd(u) and k == len(units) - 1 and c in ("N", "O", "S"): bl[-1].append(u)   # (CH3CONH: its N's H)
        elif atom(u): bl.append([u] + hs); hs = []
        elif (_sub_unit(u) or u == "CN") and not hyd(u) and not hs: bl.append([u])
        else: return None
    if any(_ucore(b[0]) in ("C", "N") and spare(i) - 2 * (b[-1][-1:] == "O") != 1 for i, b in enumerate(bl[:-1])):
        return None                                # a C or N mid-chain with more bonds to give: MeCN, PhCHO, Me2CO,
    if len(bl) > 1 and bl[-1] == ["C"] and atom(bl[-2][0]) and (_ucore(bl[-2][0]) != "O" or len(bl[-2]) > 1 and num(bl[-2][0]) == 1):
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
        out.append("(" + anchor_first(m.group(1))[0] + ")" + m.group(2) if m else
                   "".join(b[:1] + sorted(b[1:], key=lambda x: hyd(x))))    # (HC(O): C(O)H, its oxo first)
    s = "".join(out + run)
    if ox: s = re.sub(r"^(P|Se|S)O(?!\d)", r"\1(O)", s)   # an oxo as P(O), S(O), Se(O): POPh2, SOPh would read as esters
    return s
def _alias(lab):
    """A label's other spellings as the one read: BPin, B(pin) as Bpin, B(MIDA) as BMIDA, o-Tol and o-tol as oTol (an
    o-tolyl: P(o-tol)3), and Z on an N (NHZ, N(Z)Me) as Cbz, as peptide chemists write it (Z elsewhere is
    a generic group)."""
    lab = re.sub(r"B(?:Pin|\(pin\))(?![a-z])", "Bpin", lab); lab = lab.replace("B(MIDA)", "BMIDA")
    lab = re.sub(r"(?<![A-Za-z])o-?[Tt]ol(?![a-z])", "oTol", lab)
    return re.sub(r"(?<=N)(H?\d*|\()Z(?![a-z])", r"\1Cbz", lab)
def _cn(u):
    """SMILES of a chain formula unit CnH2n+1 or CnF2n+1 (C2H5, C3H7, C2F5: an n-alkyl or perfluoroalkyl), else None."""
    m = re.fullmatch(r"C(\d+)([HF])(\d+)", u or "")
    if not m or int(m.group(1)) < 2 or int(m.group(3)) != 2 * int(m.group(1)) + 1: return None
    return "C" * int(m.group(1)) if m.group(2) == "H" else "C(F)(F)" * (int(m.group(1)) - 1) + "C(F)(F)F"
def label_formula(label):
    """Atoms a condensed label stands for, as a Counter: 'Et3N' -> C6H15N, 'CO2Me' -> C2H3O2, 'OH' -> HO, 'BF3' -> BF3,
    'PPh3' -> C18H15P, 'LiAlH4' -> AlH4Li, 'R1' -> R. Element symbols take their written count; abbreviations (Me, Ph,
    Ts, Boc...) count as the group; generic symbols (R, X, Nu, L...) count as themselves. At each point the longest
    match wins, an abbreviation or generic symbol before an element of the same length (Ac acetyl, Ar aryl, Pr propyl)."""
    from collections import Counter
    if "·" in (label or ""):                               # a hydrate or adduct: its parts, each times its figure
        c = Counter()                                      # (CeCl3·7H2O: seven waters, BH3·THF: THF an acronym)
        for part in label.split("·"):
            mn = re.fullmatch(r"\s*(\d*)(.*?)\s*", part)
            for e, v in label_formula(mn.group(2)).items(): c[e] += v * int(mn.group(1) or 1)
        return c
    lab = re.sub(r"(?:\^\{([23])\}|([²³])|^([23]))H(?![a-z])", lambda m_: "DT"[int(m_.group(1) or m_.group(3) or "²³".index(m_.group(2)) + 2) - 2],
                 label or "")                              # (a typed mass number too, as _label_units reads it: 2H, 3H)
    lab = re.sub(r"(?:%s)(?:\^\{?(?:0|[IV]+)\}?|\((?:0|[IV]+)\)|(?:VIII|VII|VI|IV|III|II)(?![a-z]))"   # an oxidation state
                 % "|".join("(?<=%s)" % e for e in METALS_T), "", lab)    # (Pd^{II}, Pd(0), NiII) counts nothing: no iodine
    lab = re.sub(r"<[^>]*>|\^\{\d+\}(?=[A-Z])|\^\{\d*[+−-]\}$|[_^{}/]", "", lab)   # (^{2}H is D; another mass number,
                                                           # and a charge, Ca^{2+}, SO4^{2−}, count nothing)
    if lab in ACRONYMS: return Counter({lab: 1})          # a reagent named by its acronym counts as itself (LDA, NBS)
    lab = _alias(lab)
    lab = lab.translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹ᵗⁱⁿˢ", "01234567890123456789tins"))
    lab = re.sub(r"['′″]+", "", lab); lab = re.sub(r"^(tert|sec|iso|n|i|t|s)-", lambda m_: {"tert": "t", "sec": "s", "iso": "i"}.get(m_.group(1), m_.group(1)), lab)
    literal = lambda k: all(t in _ORGANIC for t in re.findall(r"[A-Z][a-z]?", k)) and re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", k)
    abbr = {k for k in GROUPS if not literal(k)}
    def at(t, i):
        best = None
        for nm in abbr | GENERIC:
            if t.startswith(nm, i) and (best is None or len(nm) > len(best[0])) and \
                    not (len(nm) > 1 and nm[-1].isupper() and t[i + len(nm):i + len(nm) + 1].islower()):   # (POMe2: P, O,
                best = (nm, "abbr" if nm in abbr else "gen")                                                # Me2, as _group)
        two = t[i:i + 2]
        if len(two) == 2 and two in ELEM2 and _group(t, i) == two and (best is None or len(best[0]) < 2): best = (two, "el")
                                                           # (as label_units splits it: NiPr2, PtBu3 are N, P)
        if best is None and (t[i] in ELEM1 or re.match(r"[DT](?![a-z])|[DT](?=[intsc][A-Z])", t[i:])): best = (t[i], "el")   # (D, T:
                                                                                   # 2H, 3H, ODiPr; not Tol, Tr)
        if best and best[1] == "abbr" and best[0][0] == "O" and re.search(r"(?:P|S|Se)$", t[:i]): best = ("O", "el")   # an O
                                                           # after P, S, Se is its oxo, as label_mol reads it: POMe2 P, O, Me2
        if best and best[1] == "abbr" and best[0] not in ABBR and t[i + len(best[0]):i + len(best[0]) + 1].isdigit() and \
                (best[0][1:] in GROUPS or best[0][2:] in GROUPS) and t[i] in ELEM1 | ELEM2:
            best = (two if two in ELEM2 else t[i], "el")   # a count after OMe, SMe, NHMe is its group's: SMe2 is S, Me2 (as
        return best                                        # label_units splits it), not (SMe)2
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
    t = re.sub(r"/C(?![A-Za-z0-9])|(?<![A-Za-z])(?:II|III|IV|VI)(?![A-Za-z0-9])", " ", t)   # (Pd/C: the carbon support;
                                                           # Grubbs II, Mn(III): a generation or oxidation state, not I2)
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
_QSIGN = re.compile(r"\^\{(\d*)([+−-])\}")
def _label_q(a, lab):
    """Formal charge of atom a: its .charge, else the signs typed on its label (OH-, stored OH^{−}; Ca2+; Et3NH+, stored
    anchor-first as NH^{+}Et3, its sign mid-label)."""
    return a.charge or sum(int(n or 1) * (1 if s == "+" else -1) for n, s in _QSIGN.findall(lab))
def formula(ms, only=None):
    """Atoms of a Mol (or list of Mols), as (Counter, net charge; a sign typed on a label counts, as in to_rdkit, unless
    the atom has a .charge): skeletal carbons take the hydrogens their valence
    leaves (one fewer for a charge, a radical or a share in a delocalised system, two fewer for a lone pair drawn on a
    neutral carbon, a carbene); labels count as written (label_formula); hidden centroids and partial bonds count
    nothing. only: a set of atom uids to count (a fragment within the Mol), the rest still bonded to them."""
    from collections import Counter
    c, q = Counter(), 0
    for m in (ms if isinstance(ms, (list, tuple)) else [ms]):
        deloc = {id(a) for d in getattr(m, "_deloc", []) for a in d["atoms"]}
        q += sum(d.get("charge", 0) for d in getattr(m, "_deloc", []) if only is None or all(x.uid in only for x in d["atoms"]))
        cen = lambda x: getattr(x, "hidden", False) and getattr(x, "_newman_pair", None) is None   # (a Newman projection's
        for a in m.atoms:                                                                      # back carbon is an atom)
            if only is not None and a.uid not in only: continue
            if cen(a):
                if getattr(a, "_float", None): c["H"] -= 1         # a floating substituent stands in for a ring H
                continue
            lab = a.label if a.drawn else "C"
            q += _label_q(a, lab)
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
_VE = {"H": 1, "B": 3, "Al": 3, "C": 4, "Si": 4, "Ge": 4, "Sn": 4, "N": 5, "P": 5, "As": 5, "O": 6, "S": 6, "Se": 6, "Te": 6,
       "F": 7, "Cl": 7, "Br": 7, "I": 7}                  # valence electrons: the elements check() reads (with _VAL)
_OXO = {"C": 1, "N": 1, "S": 2, "Se": 1, "P": 1, "I": 2}    # oxo O's written straight after the atom: COMe, SO2Ph, PO(OEt)2,
                                                          # PhIO (an iodine's only with its valence raised: PhI=O)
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
    lab = re.sub(r"(%s)-(%s)(?![a-z])" % ("|".join(ALKYL), "|".join(PREFIX)), r"\2-\1", lab or "")   # (Bu-t, OBu-t as CAS
    lab = re.sub(r"(tert|sec|iso|[tinsc])-(?=%s)" % "|".join(ALKYL), lambda g: {"tert": "t", "sec": "s", "iso": "i"}.get(g.group(1), g.group(1)),
                 lab)                                      # writes them; t-Bu, Ot-Bu, sec-Bu as ACS does: tBu, OtBu, sBu)
    if not re.match(r"(?:\d+(?:,\d+)*|[omp])-", lab):        # (CO2-t-Bu, O-i-Pr: CO2tBu, OiPr; not 4-tBuC6H4's locant)
        lab = re.sub(r"(?<=[\w)])-(?=(?:t|i|n|s)(?:%s))" % "|".join(ALKYL), "", lab)
    lab = re.sub(r"(?<![A-Za-z])(?:p|4)-(?=T(?:ol|s)(?![a-z]))", "", lab)   # (p-Tol, OC(O)-p-Tol, p-TsOH: Tol and Ts are
                                                           # para already)
    lab = _alias(lab)
    if lab in ACRONYMS: return None                        # (a reagent named by its acronym: no structure, T3P not PT3)
    if "·" in lab and not bonds and not charge: return _read_adduct(lab)   # (a hydrate or adduct: LiOH·H2O, BF3·OEt2)
    if re.search(r"\^\{\d+\}(?=[A-Z])", lab):                  # a mass number inside (CO^{18}OH, Na^{13}CN, C^{15}N): the
        return _iso_place(lab, label_mol(re.sub(r"\^\{\d+\}(?=[A-Z])", "", lab), bonds, charge))   # label read without it
    key = (lab, bonds, charge)
    if key not in _LMOL:
        try: _LMOL[key] = _read_label(lab, bonds, charge)
        except Exception: _LMOL[key] = None                # (RDKit's sanitisation errors included)
    return _LMOL[key]
def _read_adduct(lab):
    """A hydrate or adduct written with a centred dot (LiOH·H2O, CeCl3·7H2O, TsOH·H2O, BF3·OEt2, Et3N·3HF): each part read
    as a lone species, a leading figure its count, the parts as separate fragments; None if any part is unread."""
    from rdkit import Chem
    out = None
    for part in lab.split("·"):
        mn = re.fullmatch(r"(\d*)(.+)", part.strip()); fm = label_mol(mn.group(2), 0, 0) if mn else None
        if fm is None: return None
        for _ in range(int(mn.group(1) or 1)): out = fm if out is None else Chem.CombineMols(out, fm)
    return out
def _read_salt(lab):
    """A lone salt written as one label: an onium cation and its anion in either order (Bu4NF, NH4Cl, Me3OBF4, Ph3PCH3Br,
    Et3NHCl, HCO2NH4: N, P, As, O or S with a group or H on it, the anion not a lone O or S: Me2SO, Ph3PO are no salts)
    or a metal and an oxo-anion (NaNO2, AgNO3, Ag2CO3, MgSO4, CuSO4: not a nitro or sulfonyl metal). None otherwise."""
    from rdkit import Chem
    u = label_units(lab); lf = label_formula(lab)
    def charged(t, q):
        fm = label_mol(t, 0, q)
        if fm is None: return None
        fm = Chem.RWMol(fm)
        if not fm.HasProp("qset"): fm.GetAtomWithIdx(0).SetFormalCharge(q)
        return fm
    def done(mol):
        try: Chem.SanitizeMol(mol)
        except Exception: return None
        if sum(x.GetTotalNumHs() + (x.GetAtomicNum() == 1) for x in mol.GetAtoms()) != lf["H"] + lf["D"] + lf["T"]: return None
        mol.SetBoolProp("qset", True); return mol
    mm = re.fullmatch(r"(Li|Na|K|Rb|Cs|Ag|Mg|Ca|Sr|Ba|Zn|Cu|Fe|Co|Ni|Mn)(\d*)", u[0]) if len(u) > 1 else None
    if mm:
        n = int(mm.group(2) or 1); z = 1 if mm.group(1) in ("Li", "Na", "K", "Rb", "Cs", "Ag") else 2
        an = _read_ion("".join(u[1:]), -n * z)
        if an is not None and any(x.GetSymbol() == "O" for x in an.GetAtoms()):
            rw = Chem.RWMol(an)
            for _ in range(n): rw.GetAtomWithIdx(rw.AddAtom(Chem.Atom(mm.group(1)))).SetFormalCharge(z)
            return done(rw.GetMol())
        return None
    for k in range(1, len(u)):
        for c, a in (("".join(u[:k]), "".join(u[k:])), ("".join(u[k:]), "".join(u[:k]))):
            if re.fullmatch(r"O|S|N", a): continue
            ca = charged(c, 1)
            on = lambda x: (x.GetTotalValence(), x.GetDegree() + x.GetTotalNumHs()) in \
                ({"N": [(4, 4)], "P": [(4, 4)], "As": [(4, 4)], "O": [(3, 3)], "S": [(3, 3), (5, 4)]}.get(x.GetSymbol(), []))
            if ca is None or not any(x.GetFormalCharge() == 1 and on(x) and
                                     sum(b.GetBondTypeAsDouble() == 2 for b in x.GetBonds()) <= (x.GetSymbol() == "S") and
                                     not any(y.GetSymbol() in ("F", "Cl", "Br", "I") for y in x.GetNeighbors())
                                     for x in ca.GetAtoms()): continue       # (an onium: R4N+, R3S+, R3S+=O; not Ts+, R3N+-Cl)
            an = charged(a, -1)
            if an is None or any(x.GetFormalCharge() < 0 and x.GetSymbol() == "C" and
                                 not x.GetIsAromatic() and x.GetDegree() < 3 and an.GetNumAtoms() > 1 for x in an.GetAtoms()):
                continue                                         # (not a carbanion: BnNEt3Cl is no Et3N+Cl and Bn-)
            mol = done(Chem.CombineMols(ca, an))
            if mol is not None: return mol
    return None
def _iso_place(lab, fm):
    """fm (the reading of lab without its mass numbers) with each mass number set on its atom: the atom at its place in
    the label while the label is written atom by atom (CO^{18}OH: the OH), else the only atom of that element; None if
    that is not clear."""
    if fm is None: return None
    from rdkit import Chem
    fm = Chem.Mol(fm); pos = 0; seq = True
    for u in label_units(lab):
        mi = re.match(r"\^\{(\d+)\}", u); mm = re.fullmatch(r"([A-Z][a-z]?)(\d*)", u[mi.end():] if mi else u)
        if mi:
            el = mm and mm.group(1); one = [x for x in fm.GetAtoms() if x.GetSymbol() == el and not x.GetIsotope()]
            x = fm.GetAtomWithIdx(pos) if seq and pos < fm.GetNumAtoms() else None
            if x is None or x.GetSymbol() != el or x.GetIsotope(): x = one[0] if len(one) == 1 else None
            if x is None: return None
            x.SetIsotope(int(mi.group(1)))
        if mm and mm.group(1) in ELEMENTS and mm.group(1) not in GROUPS:
            if mm.group(1) != "H": pos += int(mm.group(2) or 1)
        else: seq = False
    return fm
def _aryl(lab):
    """A substituted phenyl written with its locants, as in a scope table (4-MeOC6H4, p-ClC6H4, 3,5-(CF3)2C6H3,
    2,4,6-Me3C6H2): bonded at its C6 ring, each substituent read leftwards into the ring; None if the locants, the
    count and the ring's H's do not agree."""
    m = re.fullmatch(r"(?:(\d(?:,\d)*)|([omp]))-(.+?)C6H(\d)", lab)
    if not m: return None
    loc = [int(x) for x in m.group(1).split(",")] if m.group(1) else [{"o": 2, "m": 3, "p": 4}[m.group(2)]]
    mc = re.fullmatch(r"\((.+)\)(\d)|(.+?)(\d)", m.group(3)) if len(loc) > 1 else None
    sub = (mc.group(1) or mc.group(3)) if mc else m.group(3)
    if len(set(loc)) != len(loc) or not set(loc) <= {2, 3, 4, 5, 6} or 5 - int(m.group(4)) != len(loc) or \
            (mc and int(mc.group(2) or mc.group(4)) != len(loc)): return None
    from rdkit import Chem
    g = label_mol(anchor_first(sub)[0], 1)
    if g is None: return None
    rw = Chem.RWMol(Chem.MolFromSmiles("c1ccccc1"))
    for p in loc: k = rw.GetNumAtoms(); rw.InsertMol(g); rw.AddBond(p - 1, k, Chem.BondType.SINGLE)
    mol = rw.GetMol(); Chem.SanitizeMol(mol)
    return mol
def _read_label(lab, bonds, charge):
    from rdkit import Chem
    pp = Chem.SmilesParserParams(); pp.removeHs = False
    if bonds == 1 and not charge and _aryl(lab) is not None: return _aryl(lab)
    smi = GROUPS.get(lab) or {"N3": "N=[N+]=[N-]", "NCO": "N=C=O", "NCS": "N=C=S", "OCN": "OC#N", "SCN": "SC#N", "NO": "N=O",
                              "ONO": "ON=O", "BF3K": "[B-](F)(F)F.[K+]"}.get(lab) or _cn(lab)   # (a nitroso, a nitrite,
    if not bonds and (lab in ("NO", "ONO", "BF3K") or _cn(lab)): smi = None                                              # a trifluoroborate)
    if lab == "N2" and charge == 1:                           # a diazonium (ArN2+, PhN2+ lone): its + on the N bonded
        mol = Chem.MolFromSmiles("[N+]#N"); mol.SetBoolProp("qset", True); return mol
    md = None if charge else re.fullmatch(r"C(?:H(\d?))?N2", lab)   # a diazo carbon (CH2N2; CHN2 on TMS, Ph, COR): C=N+=N-
    if md and 2 - bonds == (int(md.group(1) or 1) if lab[1:2] == "H" else 0): smi = "C=[N+]=[N-]"
    ion = None if bonds else _read_ion(lab, charge)           # (before GROUPS: a lone NO2+ is nitronium)
    if ion is not None: return ion
    if smi: return Chem.MolFromSmiles(smi, pp)
    if charge < 0 and bonds:                                  # an anion's charge on its end O first (SO2-: a sulfinate,
        try: return _read_units(label_units(lab), lab, bonds, 0, anion=-charge)   # not S- with two oxo)
        except Exception: pass
    if not bonds and not charge and re.fullmatch(r"(?:Li|Na|K|Rb|Cs|Ag|Mg|Ca|Sr|Ba|Zn|Cu|Fe|Co|Ni|Mn)\d*[A-Z].*", lab):
        mol = _read_salt(lab)                                         # (NaNO2 is the nitrite: Na+ -O-N=O, not a nitro on Na)
        if mol is not None: return mol
    try:
        mol = _read_units(label_units(lab), lab, bonds, charge)
        lf = label_formula(lab)                              # a lone label takes no H it does not write: HCHO is not
        if bonds or sum(x.GetTotalNumHs() + (x.GetAtomicNum() == 1) for x in mol.GetAtoms()) == lf["H"] + lf["D"] + lf["T"]:
            return mol                                       # methanol (its C read short, then filled), left unread
    except Exception: pass
    try: el = label_units(lab)[0]
    except Exception: el = ""
    for v in {"P": (5,), "S": (4, 6), "I": (3, 5)}.get(el, ()) if not charge else (4,) if charge == -1 and el in ("B", "Al") else ():
        try: return _read_units(label_units(lab), lab, bonds, charge, v)   # hypervalent P, S (Ph3P=O, an oxaphosphetane's
        except Exception: pass                                            # P, SF5) and a borate's B- (BF3-): filled exactly
    if charge < 0:
        try: return _read_units(label_units(lab), lab, bonds, 0, anion=-charge)   # an anion's charge on its end O or S:
        except Exception: pass                                                    # CO2- C(=O)[O-], SO3- S(=O)(=O)[O-]
    hd = re.fullmatch(r"([A-Z][a-z]?)(H\d*)?([A-Z][A-Za-z]+)", lab)   # one atom and one group the units do not split
    if hd and hd.group(3) in GROUPS:                                  # out: OMOM, OTHP, NHPMB
        try: return _read_units([hd.group(1)] + ([hd.group(2)] if hd.group(2) else []) + [hd.group(3)], lab, bonds, charge)
        except Exception: pass                                        # (PhCHO: not an atom first)
    ms = None if bonds or charge else re.fullmatch(r"(Li|Na|K|Rb|Cs)(\d*)([A-Z].*)", lab)
    if ms:                                                            # a salt written as one label (LiAlH4, NaBH4, KMnO4,
        n = int(ms.group(2) or 1); an = label_mol(ms.group(3), 0, -n)   # Na2CO3): its cations and the anion the rest
        if an is not None:                                            # reads as
            rw = Chem.RWMol(an)
            for _ in range(n): rw.GetAtomWithIdx(rw.AddAtom(Chem.Atom(ms.group(1)))).SetFormalCharge(1)
            mol = rw.GetMol(); Chem.SanitizeMol(mol); mol.SetBoolProp("qset", True); return mol
    if not bonds and not charge:                                      # a lone molecule: a diatomic (H2, Cl2, O2, N2) or a
        md = re.fullmatch(r"(H|D|T|F|Cl|Br|I|O|N)2|([DT])(F|Cl|Br|I)", lab)   # group and the H or halide it is named with (MeI,
        if md and md.group(2): return Chem.MolFromSmiles("[%dH]%s" % ("DT".index(md.group(2)) + 2, md.group(3)), pp)   # (DCl)
        if md: return Chem.MolFromSmiles({"H": "[H][H]", "D": "[2H][2H]", "T": "[3H][3H]", "O": "O=O", "N": "N#N"}.get(md.group(1), md.group(1) * 2), pp)
        if lab in _SMALL: return Chem.MolFromSmiles(_SMALL[lab], pp)
        u = label_units(lab)                                          # AcCl, TsCl, TMSCl, PhH): read from that end
        if len(u) == 2 and u[1] in ("H", "F", "Cl", "Br", "I") and u[0] in GROUPS:
            try: return _read_units([u[1], u[0]], lab, 0, 0)
            except Exception: pass
        mm = re.fullmatch(r"([A-Z][a-z]?)(\d*)", u[0]) if len(u) > 1 else None   # a metal and its one-bond ligands
        if mm and mm.group(1) in METALS_T and mm.group(1) not in ("Li", "Na", "K", "Cs", "B") and not mm.group(2):
            try:                                                      # (Pd(OAc)2, Ti(OiPr)4, Zn(OTf)2: its valence the
                return _read_units(u, lab, 0, 0, val=sum(int(re.search(r"\d*$", x).group() or 1) for x in u[1:]))   # ligands')
            except Exception: pass
        if mm and mm.group(1) in METALS_T and len(u) == 2 and re.fullmatch(r"O|S", u[1]):   # (Ag2O, Cu2O: the O's)
            try: return _read_units([u[1], u[0]], lab, 0, 0)
            except Exception: pass
    mz = None if bonds or charge else re.fullmatch(r"N2C(H?)(.+)", lab)   # a diazo carbon written first (N2CHCO2Et: EDA)
    if mz:
        core, sub = label_mol("C" + mz.group(1) + "N2", 2 - bool(mz.group(1))), label_mol(anchor_first(mz.group(2))[0], 1)
        if core is not None and sub is not None and 2 - bool(mz.group(1)) == 1:
            rw = Chem.RWMol(Chem.CombineMols(core, sub)); rw.AddBond(0, core.GetNumAtoms(), Chem.BondType.SINGLE)
            mol = rw.GetMol(); Chem.SanitizeMol(mol); return mol
    if not bonds and not charge:                                      # an onium salt (Bu4NF, NH4Cl, Me3OBF4, Ph3PCH3Br)
        mol = _read_salt(lab)
        if mol is not None: return mol
    rev = anchor_first(lab)[0]                                        # a lone species keeps its typed order: H3O+, MeO-,
    if not bonds and rev != lab:                                      # TfO- read as OH3, OMe, OTf
        mol = _read_label(rev, bonds, charge)
        if mol is not None: return mol
    return None if bonds else _read_lone(lab, charge)
_SMALL = {"H2O2": "OO", "N2H4": "NN", "O3": "[O-][O+]=O", "C6H6": "c1ccccc1", "C6D6": "[2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]",
          "C2H4": "C=C", "C2H2": "C#C", "C2H6": "CC", "CS2": "S=C=S", "COS": "O=C=S", "N2O": "[N-]=[N+]=O"}   # (small molecules
                                                                  # named by a formula no reading rule gives: a lone C6H6 is benzene)
def _read_lone(lab, charge):
    """A lone molecule written as a group and a label bonded to it (PhCHO, Me2CO, MeCOCl, PhCN, TMSN3, Ph3PO, Et3SiH,
    PhN2+): the label read with the group's bonds, the group on its first atom; None if that reading takes an H the
    label does not write."""
    from rdkit import Chem
    u = label_units(lab); mg = re.fullmatch(r"(.+?)(\d*)", u[0]) if len(u) > 1 else None
    mb = re.fullmatch(r"\((.+)\)(\d*)", u[0])                     # a bracketed group ((Me3Si)3SiH, (CD3)2SO), or a
    if mb and len(u) == 1 and mb.group(2) == "2" and not charge:    # bracketed pair bonded to each other ((Bu3Sn)2, (COCl)2)
        g = label_mol(anchor_first(mb.group(1))[0], 1)
        if g is None: return None
        rw = Chem.RWMol(Chem.CombineMols(g, g)); rw.AddBond(0, g.GetNumAtoms(), Chem.BondType.SINGLE)
        mol = rw.GetMol(); Chem.SanitizeMol(mol); return mol
    if mb and len(u) > 1: mg = mb
    elif not mg or not (mg.group(1) in GROUPS or _alkyl_at(mg.group(1), 0) == mg.group(1)) or mg.group(1) in ("OH", "NH2", "SH", "NH"):
        return None
    n = int(mg.group(2) or 1); rest = label_mol("".join(u[1:]), n, charge)
    g = label_mol(anchor_first(mg.group(1))[0], 1) if mb else label_mol(mg.group(1))
    if rest is None or g is None: return None
    rw = Chem.RWMol(rest)
    if charge and not rest.HasProp("qset"): rw.GetAtomWithIdx(0).SetFormalCharge(charge); rest.SetBoolProp("qset", True)   # (Et3NH+,
    for _ in range(n): k = rw.GetNumAtoms(); rw.InsertMol(g); rw.AddBond(0, k, Chem.BondType.SINGLE)   # Ph3PCH3+: the + on the atom
    mol = rw.GetMol(); Chem.SanitizeMol(mol); lf = label_formula(lab)                                   # its groups make an onium)
    if sum(x.GetTotalNumHs() + (x.GetAtomicNum() == 1) for x in mol.GetAtoms()) != lf["H"] + lf["D"] + lf["T"]: return None
    if rest.HasProp("qset"): mol.SetBoolProp("qset", True)
    return mol
_ION_AT = set("B C N Si P As Sb S Se Te Cl Br I Ti Zr V Cr Mo W Mn Re Fe Ru Os Co Rh Ir Ni Pd Pt Au".split())
def _read_ion(lab, charge):
    """A lone species written as a formula round one atom (NO3-, HSO4-, HCO3-, ClO4-, SO4^{2-}, BF4-, PF6-, HNO3, SO3,
    MnO4-, OsO4, TiCl4): its O's and halides all on that atom, H's typed before it on O's (HSO4- is HO-SO3-), as many O's
    as the charge takes charged (O-), the rest oxo (=O), any charge left on the atom (BF4-); an atom that would pass its
    valence turns one oxo into O- more and takes a + (nitrate O=[N+]([O-])[O-]); a lone O a triple bond where that fills
    the atom (CO is [C-]#[O+], NO+ N#[O+]). With no H typed and no such reading, the atom keeps the electrons an H would
    have taken as a radical (CO2-, SO3-, NO, CF3). None if the label is not that shape or the atom is left short with an
    H typed (it would take an H not written: HCO2-). The Mol has prop 'qset' (its charges are set)."""
    from rdkit import Chem, rdBase
    u = label_units(lab); h = 0
    if u and re.fullmatch(r"H\d*", u[0]): h = int(u[0][1:] or 1); u = u[1:]
    if len(u) < 2 or u[0] not in _ION_AT or not all(re.fullmatch(r"(O|F|Cl|Br|I)\d*", x) for x in u[1:]): return None
    lig = [re.sub(r"\d+$", "", x) for x in u[1:] for _ in range(int(re.sub(r"^\D+", "", x) or 1))]
    no = lig.count("O")
    if h > no: return None
    cand = [(k, 2) for k in range(min(max(-charge, 0), no - h), no - h + 1)] + [(0, 3)] * (lig == ["O"])
    rad = None                                                       # (k: the O-'s; the atom takes what charge is left;
    for k, o in cand:                                                # o: an oxo's bond order, a triple's O an O+)
        rw = Chem.RWMol(); rw.AddAtom(Chem.Atom(u[0])); rw.GetAtomWithIdx(0).SetFormalCharge(charge + k - (o == 3))
        oh, om = h, k
        for el in lig:
            j = rw.AddAtom(Chem.Atom(el)); bt = Chem.BondType.SINGLE
            if el == "O" and oh: oh -= 1
            elif el == "O" and om: om -= 1; rw.GetAtomWithIdx(j).SetFormalCharge(-1)
            elif el == "O": bt = Chem.BondType.TRIPLE if o == 3 else Chem.BondType.DOUBLE; rw.GetAtomWithIdx(j).SetFormalCharge(o == 3)
            rw.AddBond(0, j, bt)
        mol = rw.GetMol(); quiet = rdBase.BlockLogs()
        try: Chem.SanitizeMol(mol)
        except Exception: continue                                   # (past its valence: one O- more)
        finally: del quiet
        e = sum(x.GetTotalNumHs() for x in mol.GetAtoms()) - h
        if e == 0:
            mol.SetBoolProp("qset", True); return mol
        if rad is None and not h and e in (1, 2): rad = (mol, e)
    if rad is None: return None
    mol, e = rad; A = mol.GetAtomWithIdx(0)                          # (the H's RDKit gave the atom are its unpaired
    A.SetNoImplicit(True); A.SetNumExplicitHs(0); A.SetNumRadicalElectrons(e)   # electrons: CO2- is [O-][C]=O)
    Chem.SanitizeMol(mol); mol.SetBoolProp("qset", True); return mol
def _read_units(units, lab, bonds, charge, val=None, anion=0):
    """label_mol()'s reading of a condensed label's units. val: the first atom's valence, raised (charge included), which
    its groups must fill exactly; anion: a negative charge read neutral and set on the end O, S, Se or N atoms left one
    bond short; a lone species' charge (bonds 0) is set on its first atom (either way the Mol then has prop 'qset':
    to_rdkit adds no charge to its first atom)."""
    from rdkit import Chem
    if len(units) > 2 and tuple(units[-2:]) == ("C", "N"): units = list(units[:-2]) + ["CN"]   # CH2CN: a nitrile
    if len(units) > 2 and tuple(units[-2:]) == ("N", "O2"): units = list(units[:-2]) + ["(NO2)"]   # ONO2, CH2NO2: a nitro
    if len(units) > 3 and tuple(units[-3:]) == ("C", "H", "N2"): units = list(units[:-3]) + ["(CHN2)"]   # COCHN2: a diazo
    out = []                                                 # (C6, F5 of OC6F5: the aryl; a bracketed repeat that reads
    for u in units:                                          # with two bonds, (CH2)3, (CF2)2: its units n times in series,
        mr = re.fullmatch(r"\((.+)\)(\d*)", u)                # the chain going on from the last: (CH2)3OH as CH2CH2CH2OH)
        if out and out[-1] == "C6" and u in ("F5", "H5"): out[-1] = "(C6" + u + ")"
        elif out and _cn(out[-1] + u): out[-1] = "(" + out[-1] + u + ")"   # (OC2H5, CO2C2F5: the chain)
        elif re.fullmatch(r"CH\d*", u): out += ["C", u[1:]]   # (CH3 after a bracket is one unit)
        elif mr and mr.group(1) not in GROUPS and mr.group(1) not in ("O", "=O") and label_mol(mr.group(1), 2) is not None:
            out += label_units(mr.group(1)) * int(mr.group(2) or 1)
        else: out.append(u)
    units = out
    if len(units) > 1 and units[-1] == "N3": units = units[:-1] + ["(N3)"]   # CH2N3: an azide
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
        elif st[-1][1] in ("C", "N", "I"): use(2)            # (S, Se and P take their oxo O's on top of their valence)
        if order == 1 and _VAL.get(el, 1) > 1: st.append([k, el, _VAL[el] - 1])
    prev = None; bo = 1
    for k, u in enumerate(units):
        mb = bo > 1
        mm = re.fullmatch(r"(.*?)(\d*)'*", u); core, n = mm.group(1), int(mm.group(2) or 1)
        nxt = units[k + 1] if k + 1 < len(units) else ""
        if k == 0:
            if core not in ELEM1 | ELEM2 or mm.group(2) or core not in _VAL and not val: raise ValueError(lab)
            free = val - bonds if val else _VAL[core] - bonds + (charge if core in ("N", "P", "O", "S", "Se") else -abs(charge))
            if free < 0: raise ValueError(lab)
            rw.AddAtom(Chem.Atom(core))
            if free or core in ("S", "Se", "P") and nxt[:1] == "O": st.append([0, core, free])   # (Me2SO, Ph3PO: S, P
                                                                                                # take an oxo on top)
        elif core == "H" and st and st[-1][2] < n and len(st) >= n and all(e[1] == "O" and e[2] == 1 for e in st[-n:]):
            for _ in range(n): use(1)                        # one on each O just written (OPO3H2, PO3H2)
        elif core == "H": use(n)                             # H's written on the last atom
        elif core in ("=", "≡"):                        # a chain's double or triple bond: CH=CH2, C≡CH, CH=NOH
            if bo > 1 or k + 1 == len(units): raise ValueError(lab)
            bo = 2 if core == "=" else 3
        elif core in ("D", "T"):                             # 2H, 3H written there (CD3, OD): atoms, as to_rdkit reads a D
            for _ in range(n): new("H"); rw.GetAtomWithIdx(rw.GetNumAtoms() - 1).SetIsotope(2 if core == "D" else 3)
        elif core in ("O", "(O)", "(=O)") and prev in _OXO and st and st[-1][1] == prev and not (core == "O" and n == 1 and nxt.startswith("H")):
            dbl = min(n, _OXO[prev]) - (anion > 0 and n == min(n, _OXO[prev]) > 1 and k == len(units) - 1)   # (S(O)2Me: a
                                                             # sulfone; C(O)H, C(=O)H: a formyl; SO2- a sulfinate's O-)
            for _ in range(dbl): new("O", 2)
            c0 = st[-1] if st else None                      # (Me2CO's C: its oxo its last bonds)
            for _ in range(n - dbl):                          # the rest on the atom while it has room (PO3: P(=O)(O)O, not
                new("O")                                      # a peroxide), then on along the chain (CO3: a peracid's OO)
                if any(e is c0 for e in st) and st[-1] is not c0: st.insert(next(i for i, e in enumerate(st) if e is c0), st.pop())
        elif core.startswith("(") and core.endswith(")"):
            sub = label_mol(core[1:-1]) or label_mol(anchor_first(core[1:-1])[0])   # (EtO)2 of a pivot-stored
            if sub is None: raise ValueError(lab)                                      # P(O)(EtO)2: as OEt
            put(sub, n)
        elif core in GROUPS: put(Chem.MolFromSmiles(GROUPS[core], pp), n)
        elif core in GENERIC or core in ("R'", "R''"):
            d = Chem.MolFromSmiles("*"); d.GetAtomWithIdx(0).SetProp("generic", _GENFAM.get(core, core))
            d.GetAtomWithIdx(0).SetProp("gname", u.rstrip("0123456789") if not r_ident(units, k, bonds) else u)
            put(d, 1 if r_ident(units, k, bonds) else n)
        elif core in ELEM1 | ELEM2 and core in _VAL and bo > 1:
            if n > 1 or not st or _VAL[core] < bo: raise ValueError(lab)
            j = rw.AddAtom(Chem.Atom(core)); rw.AddBond(st[-1][0], j, Chem.BondType.DOUBLE if bo == 2 else Chem.BondType.TRIPLE)
            use(bo)
            if _VAL[core] > bo: st.append([j, core, _VAL[core] - bo])
            bo = 1
        elif core in ELEM1 | ELEM2 and core in _VAL:
            if n > 1 and _VAL[core] > 1: raise ValueError(lab)
            for _ in range(n): new(core)
        else: raise ValueError(lab)
        if bo > 1 and core not in ("=", "≡"): raise ValueError(lab)   # (only an atom takes it: not =Ph)
        prev = core if core in _OXO and n == 1 and not mb else None   # (an atom on a chain's = takes no oxo: CH=NOMe)
    if val and any(e[0] == 0 for e in st): raise ValueError(lab)
    if anion:
        if sum(e[2] for e in st) != anion or any(e[0] == 0 or e[2] != 1 or e[1] not in ("O", "S", "Se", "N") for e in st):
            raise ValueError(lab)
        for e in st: rw.GetAtomWithIdx(e[0]).SetFormalCharge(-1)
    if charge and not bonds: rw.GetAtomWithIdx(0).SetFormalCharge(charge)   # (a lone ion's own: NMe4+ fills N's four)
    mol = rw.GetMol(); Chem.SanitizeMol(mol)
    if anion or (charge and not bonds): mol.SetBoolProp("qset", True)
    return mol


def _halenium(m, a, el, q):
    """A lone halogen written with a + (Br+, I+): the halenium ion, no H (formula() reads it so), not H2Br+."""
    return el in ("F", "Cl", "Br", "I") and q > 0 and not any(a in (b.a, b.b) for b in m.bonds)
def _bk(a):
    """A Newman projection's back carbon (hidden, drawn as the circle): an atom for the chemistry, unlike an eta centroid."""
    return a.hidden and getattr(a, "_newman_pair", None) is not None
def _xy_out(m, a):
    """Where an export puts atom a: as drawn; a Newman back carbon on the circle, in the widest gap between the front
    bonds (not on top of the front carbon)."""
    if not _bk(a): return a.xy
    f = a._newman_pair; ds = sorted(ang(n.xy - f.xy) % 360 for n in m.nbrs(f) if n is not a) or [0.0]
    g = max(range(len(ds)), key=lambda i: ((ds[(i + 1) % len(ds)] - ds[i]) % 360 or 360, -i))
    return f.xy + dirv(ds[g] + ((ds[(g + 1) % len(ds)] - ds[g]) % 360 or 360) / 2) * a._newman_r
def _lone_label(m, a):
    """The label to read for atom a: as stored (anchor-first), but a lone atom (no bonds) as typed where that reads
    (PhIO, Bu4NF, HBpin: not OIPh, NFBu4, BpinH)."""
    lab = a.label if a.drawn else "C"; t = getattr(a, "_typed", lab)
    if t == lab or any(a in (b.a, b.b) for b in m.bonds): return lab
    from rdkit import Chem
    x = lambda v: re.sub(r"\^\{(\d+)\}(?=[A-Z])|</?[ib]>|[_^<>{}]", lambda q: q.group(1) and q.group(), _QSIGN.sub("", _iso_split(v)[1]))
    rt, rs = label_mol(x(t), 0, _label_q(a, t)), label_mol(x(lab), 0, _label_q(a, lab))
    if rt is None or rs is not None and _iso_split(t)[0] == _iso_split(lab)[0] and \
            Chem.MolToSmiles(Chem.RemoveHs(rt, sanitize=False)) == Chem.MolToSmiles(Chem.RemoveHs(rs, sanitize=False)): return lab
    return t                                               # (the same either way: as stored, HOD as [2H]O)
def to_rdkit(m):
    """RDKit molecule (with 2D conformer and wedge directions) for a drawn Mol; returns (rdmol, {uid: rd index}). Labels
    become the atoms they stand for (label_mol); a label that cannot be read is a dummy atom with property 'unread'."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    if not isinstance(m, Mol): raise TypeError(f"give a drawn molecule (a Mol, e.g. from_smiles('CCO')), not {type(m).__name__} {m!r}")
    rw = Chem.RWMol(); idx = {}; pos = []; dk, dq, dr = _deloc_kek(m); acc = set()   # (a deloc() ring: its Kekule
    for a in m.atoms:                                                                    # form and charge)
        if a.hidden and not _bk(a): continue               # an eta centroid is not an atom
        iso, lab = _iso_split(_lone_label(m, a))            # (13C, D: the isotope set on the atom below)
        q = _label_q(a, lab); lab = _QSIGN.sub("", lab)
        lab = re.sub(r"\^\{(\d+)\}(?=[A-Z])|</?[ib]>|[_^<>{}]", lambda q: q.group(1) and q.group(), lab)   # (Pd/C keeps its /:
                                                           # two things, unread, not a methyl on Pd)   # (a mass number
        frag = fm = None                                   # inside kept: CO^{18}OH is not 18 O's)
        u = label_units(lab) or ["C"]; el = re.sub(r"\d+'*$", "", u[0]); gen = el in GENERIC or el in ("R'", "R''")
        if el in ("B", "Al", "Ga") and any(b.style == "dative" and b.b is a for b in m.bonds):   # a main-group acceptor
            fm = label_mol(lab, sum(b.order for b in m.bonds if a in (b.a, b.b) and b.style not in ("dash", "dot")), q - 1)
            if fm is not None: acc.add(a.uid); q -= 1      # (R3N->BF3): the borate R3N+-B-F3, as ChemDraw counts it (RDKit
        if fm is not None: pass                            # refuses a neutral B with four bonds, dative or not)
        elif lab in GROUPS:                                # (a lone one as label_mol reads it: NO2+ is nitronium)
            frag = GROUPS[lab]; fm = None if any(a in (b.a, b.b) for b in m.bonds) else label_mol(lab, 0, q)
        elif len(u) == 1 and u[0] == el and el in ELEM2 | set("H B C N O F P S K V Y I W U".split()) and not gen:
            frag = "[" + el + "]" if el not in ("C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B") or _halenium(m, a, el, q) else el
        elif len(u) == 2 and u[0] == el and u[1].startswith("H") and el in ("C", "N", "O", "S", "P", "B", "Si"):
            frag = el if el != "Si" else "[" + el + u[1] + "]"   # (Si is no SMILES atom outside brackets: [SiH3])
                                                           # (a count on the atom, N3, is no single atom: label_mol)
        elif gen: frag = "*"
        else:                                              # a condensed label: OMs, OTBS, CH2OH, CO2Bn ...
            bo = sum(b.order for b in m.bonds if a in (b.a, b.b) and b.style not in ("dash", "dot")
                     and not (b.style == "dative" and b.a is a))   # (a dative bond uses none of its donor's valence: PPh3->Pd)
            fm = label_mol(lab, bo, q)
            if fm is None and not bo and _nb_rad(a, ""): fm = label_mol(lab, 1, q)   # a lone radical, Et3Si•: its open
            frag = "*" if fm is None else None                                      # valence is the radical's, set below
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
            pos.append(_xy_out(m, a) + (dirv(37 * k) * 0.3 * k if k else 0))
            if fm.GetNumAtoms() > 1:                       # an abbreviation drawn out: remembered, so a molfile can
                rw.GetAtomWithIdx(base + k).SetProp("cd_group", f"{base}:{lab}")   # store it as a contracted group
    BT = Chem.BondType
    for b in m.bonds:
        if b.style in ("dash", "dot") or b.a.uid not in idx or b.b.uid not in idx: continue
        t = {1: BT.SINGLE, 2: BT.DOUBLE, 3: BT.TRIPLE}.get(dk.get(id(b), b.order), BT.SINGLE)
        if b.style == "dative" and b.b.uid in acc:         # (its donor takes the +)
            rw.GetAtomWithIdx(idx[b.a.uid]).SetFormalCharge(rw.GetAtomWithIdx(idx[b.a.uid]).GetFormalCharge() + 1)
        elif b.style == "dative": t = BT.DATIVE
        i, j = idx[b.a.uid], idx[b.b.uid]; rw.AddBond(i, j, t); bd = rw.GetBondBetweenAtoms(i, j)
        if b.style == "wedge": bd.SetBondDir(Chem.BondDir.BEGINWEDGE)
        elif b.style == "hash": bd.SetBondDir(Chem.BondDir.BEGINDASH)
        elif b.style == "wavy": bd.SetBondDir(Chem.BondDir.UNKNOWN)
    mol = rw.GetMol(); conf = Chem.Conformer(mol.GetNumAtoms())
    for k, p in enumerate(pos): conf.SetAtomPosition(k, Point3D(float(p[0]), float(p[1]), 0.0))
    mol.AddConformer(conf, assignId=True)
    try: Chem.SanitizeMol(mol)
    except Exception: mol.UpdatePropertyCache(strict=False)
    inv = {v: k for k, v in idx.items()}                   # a pinned from_smiles centre drawn plain: the SMILES's own
    for a in m.atoms:                                      # configuration, while the drawing marks none there and its
        kt = getattr(a, "_ktag", None)                     # neighbours, H count and label are as from_smiles made them
        if kt is None or a.uid not in idx or a.label != kt[3] or any(b.a is a and b.style in ("wedge", "hash", "wavy") for b in m.bonds): continue
        at = mol.GetAtomWithIdx(idx[a.uid]); nb = [inv.get(B.GetOtherAtomIdx(at.GetIdx())) for B in at.GetBonds()]
        if None in nb or sorted(nb) != sorted(kt[0]) or at.GetTotalNumHs() != kt[2]: continue
        p = [kt[0].index(u) for u in nb]; odd = sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p))) % 2
        at.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW if kt[1] != bool(odd) else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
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
            if len(cross) > 1 and len(inside) > 1: continue   # a group bonded twice stays drawn out (one atom: its label)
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
        m.bond(A[i], A[j], order, sty)._molfile = True   # (check(): a bond of the wrong length is the file's own)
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
def from_cdxml(src, **kw):
    """The structures in a ChemDraw document (a .cdxml path, or the text itself), each as a Mol, in the document's order:
    read by RDKit and passed through from_molfile (its keyword arguments apply to each), so the drawing's own layout,
    wedges, charges and labels are kept as from_molfile keeps them. A ChemDraw abbreviation (CO2Me, Boc) stays one label
    (RDKit would expand it with its atoms piled on the others). Molecules only: arrows, text, brackets and the rest of a
    figure are not read (whole reactions are planned). ValueError if the document holds no structure RDKit can read."""
    import xml.etree.ElementTree as ET
    from rdkit import Chem
    text = str(src)
    if "<" not in text and os.path.exists(text): text = open(text, encoding="utf-8", errors="replace").read()
    labs = {}
    try:
        root = ET.fromstring(text)
        for n in root.iter("n"):                            # each abbreviation node: a plain carbon tagged by isotope,
            if n.get("NodeType") not in ("Fragment", "Nickname"): continue   # relabelled from its text after reading
            t = n.find("t"); lab = "".join(x.text or "" for x in t.iter("s")).strip() if t is not None else ""
            if not lab: continue
            for f in n.findall("fragment"): n.remove(f)
            k = 900 + len(labs); labs[k] = lab; del n.attrib["NodeType"]
            n.set("Element", "6"); n.set("Isotope", str(k)); n.set("NumHydrogens", "0")
        text = ET.tostring(root, encoding="unicode")
    except ET.ParseError: pass
    try: rms = [x for x in Chem.MolsFromCDXML(text, sanitize=False, removeHs=False) if x is not None and x.GetNumAtoms()]
    except Exception as e: raise ValueError(f"from_cdxml: not a ChemDraw document RDKit can read ({e})") from None
    if not rms: raise ValueError("from_cdxml: no structures found in the document")
    out = []
    for rm in rms:
        for a in rm.GetAtoms():
            if a.GetIsotope() in labs: a.SetProp("molFileAlias", labs[a.GetIsotope()]); a.SetIsotope(0); a.SetAtomicNum(0); a.SetNumRadicalElectrons(0)
        rm.UpdatePropertyCache(strict=False)
        out.append(from_molfile(Chem.MolToMolBlock(rm, kekulize=False), **kw))
    return out


def to_molfile(m, path=None, expand=True):
    """The drawing as an MDL molfile (V2000; returns the text, and writes it to `path` if given), for ChemDraw or any
    other program: the layout as drawn (1 BU = 1.5 molfile units, RDKit's bond length), wedges and hashes, charges and
    radicals. Abbreviations (OMe, Ph, Boc...) are drawn out as real atoms, laid out around the atom they hang from
    while every drawn atom keeps its place; expand=False writes them as labelled pseudo-atoms (aliases) instead.
    Partial bonds and eta centroids are left out."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point2D
    if isinstance(m, Mol) and all(a.hidden for a in m.atoms): raise ValueError("to_molfile(): the molecule has no atoms")
    if expand:
        rm, idx = to_rdkit(m)
        fixed = {idx[a.uid]: Point2D(*(_xy_out(m, a) * 1.5)) for a in m.atoms if a.uid in idx}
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
            if a.hidden and not _bk(a): continue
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
            if a.uid in idx: cf.SetAtomPosition(idx[a.uid], (float(_xy_out(m, a)[0] * 1.5), float(_xy_out(m, a)[1] * 1.5), 0.0))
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
    if any(bd.GetBondType() == Chem.BondType.DATIVE for bd in rm.GetBonds()) or rm.GetNumAtoms() > 999:
        sup = {i for sg in Chem.GetMolSubstanceGroups(rm) for i in sg.GetAtoms()}   # RDKit writes V3000 then, which has
        for at_ in rm.GetAtoms():                           # no alias lines: an unread label (PdCl2, LnPd) is a one-atom
            if at_.HasProp("molFileAlias") and at_.GetIdx() not in sup:   # SUP group with its text, as from_molfile reads it
                sg = Chem.CreateMolSubstanceGroup(rm, "SUP"); sg.AddAtomWithIdx(at_.GetIdx())
                for bd in at_.GetBonds(): sg.AddBondWithIdx(bd.GetIdx())
                sg.SetProp("LABEL", at_.GetProp("molFileAlias"))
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
def _stereo_2d(mol, drawn):
    """Stereo of a to_rdkit molecule read off its 2D drawing: wedges as chiral tags, each double bond between drawn atoms
    (`drawn`: their RDKit indices) as cis or trans as drawn."""
    from rdkit import Chem
    def lin(at):                                              # the middle atom of an allene, ketene, isocyanate or azide:
        return sum(x.GetBondTypeAsDouble() >= 2 for x in at.GetBonds()) >= 2 and Chem.GetPeriodicTable().GetNOuterElecs(
            at.GetAtomicNum()) - at.GetFormalCharge() - at.GetTotalValence() <= 0   # no lone pair (a sulfine's S is bent)
    Chem.AssignChiralTypesFromBondDirs(mol); Chem.DetectBondStereochemistry(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    P = mol.GetConformer().GetPositions()[:, :2]
    for bd in mol.GetBonds():
        if bd.GetBondType() != Chem.BondType.DOUBLE: continue
        a0, a1 = bd.GetBeginAtom(), bd.GetEndAtom(); i, j = a0.GetIdx(), a1.GetIdx()
        ni = [x.GetIdx() for x in a0.GetNeighbors() if x.GetIdx() != j and x.GetIdx() in drawn]   # drawn atoms only: a
        nj = [x.GetIdx() for x in a1.GetNeighbors() if x.GetIdx() != i and x.GetIdx() in drawn]   # label's own (C=NOH's O)
        if not ni or not nj or lin(a0) or lin(a1):            # sit anywhere; and no E/Z through a cumulated centre
            bd.SetStereo(Chem.BondStereo.STEREONONE); continue
        if bd.GetStereo() != Chem.BondStereo.STEREONONE: continue   # a double bond whose only neighbour bond on one side
        if any(bd.IsInRingSize(k) for k in range(3, 8)): continue   # carries a stereocentre's wedge (RDKit keeps one
        u = P[j] - P[i]; c0, c1 = cross(u, P[ni[0]] - P[i]), cross(u, P[nj[0]] - P[i])   # direction a bond) is read
        v0, v1 = norm(P[ni[0]] - P[i]), norm(P[nj[0]] - P[i])                             # straight off the drawing,
        if abs(c0) < 0.02 * norm(u) * v0 or abs(c1) < 0.02 * norm(u) * v1: continue      # unless one lies on its line
        bd.SetStereoAtoms(ni[0], nj[0])
        bd.SetStereo(Chem.BondStereo.STEREOCIS if (c0 > 0) == (c1 > 0) else Chem.BondStereo.STEREOTRANS)
def stereo_report(m, quiet=False):
    """CIP labels read back from the drawing: {'atoms': {Atom: 'R'/'S'}, 'bonds': {(a, b): 'E'/'Z'}}. Labels count as the
    atoms they stand for (OMs, OTBS, CH2OH...); a generic R counts as an alkyl group and X as a halogen, and a descriptor
    that depends on which one they are is '?'. Stereocentres drawn with no wedge or hash are listed under 'unspecified'
    (a key there only when there are any) and printed as such. A label that cannot be read is named in the printed line."""
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    mol, idx = to_rdkit(m); inv = {v: k for k, v in idx.items()}; ua = {a.uid: a for a in m.atoms}
    def cip(mol):
        _stereo_2d(mol, inv)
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
    for kind in (0, 1):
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


# ---------- substrate-scope tables (Scene.scope): entries read from a CSV or a list, R groups put on a core
_R_NAMES = {"Ph": "*c1ccccc1", "phenyl": "*c1ccccc1", "Bn": "*Cc1ccccc1", "benzyl": "*Cc1ccccc1",
            "1-naphthyl": "*c1cccc2ccccc12", "2-naphthyl": "*c1ccc2ccccc2c1", "2-thienyl": "*c1cccs1",
            "3-thienyl": "*c1ccsc1", "2-furyl": "*c1ccco1", "3-furyl": "*c1ccoc1", "2-pyridyl": "*c1ccccn1",
            "3-pyridyl": "*c1cccnc1", "4-pyridyl": "*c1ccncc1", "2-indolyl": "*c1cc2ccccc2[nH]1",
            "3-indolyl": "*c1c[nH]c2ccccc12", "cyclopropyl": "*C1CC1", "cPr": "*C1CC1", "cyclobutyl": "*C1CCC1",
            "cyclopentyl": "*C1CCCC1", "cyclohexyl": "*C1CCCCC1", "Cy": "*C1CCCCC1", "vinyl": "*C=C", "allyl": "*CC=C",
            "ethynyl": "*C#C", "styryl": "*/C=C/c1ccccc1", "Mes": "*c1c(C)cc(C)cc1C", "Tol": "*c1ccc(C)cc1"}
_R_PREFIX = {"MeO": "OMe", "EtO": "OEt", "BnO": "OBn", "AcO": "OAc", "HO": "OH", "F3C": "CF3", "F3CO": "OCF3",
             "Me2N": "NMe2", "H2N": "NH2", "AcHN": "NHAc", "BocHN": "NHBoc", "MeS": "SMe", "MeO2C": "CO2Me",
             "EtO2C": "CO2Et", "HO2C": "CO2H", "NC": "CN", "O2N": "NO2", "TBSO": "OTBS", "pinB": "Bpin",
             "OHC": "CHO", "MeSO2": "SO2Me", "Ms": "SO2Me"}
def _r_smiles(v):
    """An R group as SMILES with its attachment '*' (None: hydrogen): a name (Ph, 2-naphthyl, 3-pyridyl, cPr), a
    substituted aryl as written in scope tables (4-MeOC6H4, 3-BrC6H4, 3,5-(CF3)2C6H3, 4-(MeO2C)C6H4), a label
    (OMe, CO2Et, tBu, CH2OH), or SMILES (attached at its '*', else at its first atom)."""
    from rdkit import Chem
    v = str(v).strip()
    if v in ("H", ""): return None
    if v in _R_NAMES: return _R_NAMES[v]
    ar = re.fullmatch(r"(\d(?:,\d)*)-(.+)C6H(\d)", v)
    if ar:
        pos = [int(k) for k in ar.group(1).split(",")]; x = ar.group(2)
        if len(pos) > 1 and x.endswith(str(len(pos))): x = x[:-1]     # (3,5-(CF3)2C6H3, 3,5-Me2C6H3)
        if x.startswith("(") and x.endswith(")"): x = x[1:-1]
        if len(set(pos)) != len(pos) or not all(2 <= k <= 6 for k in pos) or int(ar.group(3)) != 5 - len(pos):
            raise ValueError(f"scope(): cannot read the aryl group {v!r} (its positions and H count disagree)")
        xs = _r_smiles(_R_PREFIX.get(x, x))
        if xs is None: raise ValueError(f"scope(): cannot read {x!r} in {v!r}")
        x = xs.replace("*", "", 1)
        return "*c1" + "".join("c(%s)" % x if k in pos else "c" for k in range(2, 6)) + "c1" + ("(%s)" % x if 6 in pos else "")
    if "*" in v:
        if Chem.MolFromSmiles(v) is None: raise ValueError(f"scope(): RDKit cannot parse the R group {v!r}")
        return v
    lm = label_mol(_R_PREFIX.get(v, v))
    if lm is not None and not any(A.GetSymbol() == "*" for A in lm.GetAtoms()):
        return "*" + Chem.MolToSmiles(lm, rootedAtAtom=0)
    from rdkit.rdBase import BlockLogs
    _quiet = BlockLogs(); rm = Chem.MolFromSmiles(v); del _quiet           # (not SMILES either: no RDKit parse noise)
    if rm is None and re.match(r"\d(,\d)*-[A-Z]", v):    # (4-OMe: a group at a ring position, as tables write it)
        raise ValueError(f"scope(): {v!r} is a group at a ring position: make the whole aryl the R group (a core with "
                         "[*:1] where the ring attaches, values such as 4-MeOC6H4) or give each product in a smiles column")
    if rm is None: raise ValueError(f"scope(): cannot read the R group {v!r}: give a label (OMe, 4-FC6H4, 2-thienyl) "
                                    "or SMILES with '*' where it attaches")
    return "*" + Chem.MolToSmiles(rm, rootedAtAtom=0)
def _core_sites(core):
    """The core's R sites: [(key, dummy index)], key 'R1', 'R2' ... from [*:n] or [n*], 'R' for one unnumbered '*'."""
    from rdkit import Chem
    rm = Chem.MolFromSmiles(core)
    if rm is None: raise ValueError(f"scope(): RDKit cannot parse the core {core!r}")
    out = []
    for A in rm.GetAtoms():
        if A.GetAtomicNum() == 0:
            n = A.GetAtomMapNum() or A.GetIsotope()
            if any(A2.GetIdx() != A.GetIdx() and A2.GetAtomicNum() == 0 for A2 in rm.GetAtoms()) and not n:
                raise ValueError("scope(): number the core's R sites ([*:1], [*:2] ...) when it has more than one")
            if A.GetDegree() != 1: raise ValueError("scope(): each R site '*' of the core takes exactly one bond")
            out.append((f"R{n}" if n else "R", A.GetIdx()))
    if len({k for k, _ in out}) != len(out): raise ValueError("scope(): two R sites of the core share a number")
    return rm, out
def _core_query(core, degree=True):
    """The core without its R sites as a substructure query: elements and aromaticity matched, and (degree=True) the
    heavy-atom degree of every atom not next to a site, so that the core's methyl is not found on a ring carbon of
    the group put on it."""
    from rdkit import Chem
    from rdkit.Chem import rdqueries
    rm = Chem.MolFromSmiles(core)
    site = {n.GetIdx() for A in rm.GetAtoms() if A.GetAtomicNum() == 0 for n in A.GetNeighbors()}
    keep = [A for A in rm.GetAtoms() if A.GetAtomicNum() != 0]; idx = {A.GetIdx(): k for k, A in enumerate(keep)}
    q = Chem.RWMol()
    for A in keep:
        qa = rdqueries.AtomNumEqualsQueryAtom(A.GetAtomicNum())
        qa.ExpandQuery(rdqueries.IsAromaticQueryAtom() if A.GetIsAromatic() else rdqueries.IsAliphaticQueryAtom())
        if degree and A.GetIdx() not in site: qa.ExpandQuery(rdqueries.ExplicitDegreeEqualsQueryAtom(A.GetDegree()))
        q.AddAtom(qa)
    for b in rm.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in idx and j in idx: q.AddBond(idx[i], idx[j], b.GetBondType())
    return q.GetMol()
def scope_product(core, values):
    """Product SMILES: the core with each R site replaced by its group (values: {'R1': 'OMe', ...}); stereo kept."""
    from rdkit import Chem
    rm, sites = _core_sites(core); rw = Chem.RWMol(rm)
    if len(sites) == 1 and sites[0][0] not in values:  # one site: its value may be given as R, R1, Ar or X
        alt = [v for kk, v in values.items() if kk in ("R", "R1", "Ar", "X")]
        if len(alt) == 1: values = {sites[0][0]: alt[0]}
    for k, (key, i) in enumerate(sites, 1):
        rw.GetAtomWithIdx(i).SetIsotope(0); rw.GetAtomWithIdx(i).SetAtomMapNum(900 + k)
    frags = []
    for k, (key, i) in enumerate(sites, 1):
        if key not in values: raise ValueError(f"scope(): no value for {key} (columns given: {', '.join(values) or 'none'})")
        fs = _r_smiles(values[key]); fs = "[H]*" if fs is None else fs
        fm = Chem.MolFromSmiles(fs, sanitize=False)
        d = [A for A in fm.GetAtoms() if A.GetAtomicNum() == 0]
        if len(d) != 1: raise ValueError(f"scope(): the R group {values[key]!r} needs exactly one '*'")
        d[0].SetAtomMapNum(900 + k); frags.append(fm)
    out = rw.GetMol()
    for fm in frags: out = Chem.CombineMols(out, fm)
    out = Chem.molzip(out); Chem.SanitizeMol(out); out = Chem.RemoveHs(out)
    for A in out.GetAtoms(): A.SetAtomMapNum(0)
    Chem.AssignStereochemistry(out, cleanIt=True, force=True)   # (an R = H leaves no stereocentre)
    return Chem.MolToSmiles(out)
_SCOPE_COLS = {"no": "no", "number": "no", "compound": "no", "cmpd": "no", "id": "no", "entry": "no", "product": "no",
               "smiles": "smiles", "yield": "yield", "ee": "ee", "er": "er", "dr": "dr", "note": "note", "notes": "note",
               "group": "group", "section": "group", "heading": "group"}
def _scope_entries(entries):
    """Entries as dicts with keys no, smiles, yield, ee, er, dr, note and the R columns as written (R, R1, Ar ...):
    from a list of dicts, a CSV file's path or CSV text (header row first; a column header is matched without case,
    spaces or units: 'Yield (%)' is yield; tab- or semicolon-separated as the header row is; blank rows skipped)."""
    import csv, io, os
    if isinstance(entries, str):
        src = open(entries, newline="", encoding="utf-8-sig").read() if "\n" not in entries and os.path.isfile(entries) \
            else entries.lstrip("\ufeff")                # (a CSV saved from Excel starts with a byte-order mark)
        if "\n" not in src.strip(): raise ValueError(f"scope(): {entries!r} is neither a CSV file nor CSV text")
        hd = src.strip().split("\n")[0]; dl = max(",\t;", key=hd.count)   # (cells copied from Excel paste with tabs; a
        entries = list(csv.DictReader(io.StringIO(src.strip()), delimiter=dl))   # CSV saved where the decimal point is a
        if dl == ";":                                      # comma has semicolons, and its 85,5 is 85.5)
            entries = [{k: re.sub(r"(?<=\d),(?=\d)", ".", v) if v and re.sub(r"\(.*?\)|[\s%._#]", "", str(k)).lower() in
                        ("yield", "ee", "er", "dr") else v for k, v in e.items()} for e in entries]
    out = []
    for e in entries:
        if not isinstance(e, dict): raise ValueError("scope(): give entries as dicts (one per product), a CSV path or CSV text")
        d = {}
        for k, v in e.items():
            if k is None or v is None or str(v).strip() == "": continue
            kk = re.sub(r"\(.*?\)|[\s%._#\ufeff]", "", str(k)).lower()
            key = _SCOPE_COLS.get(kk) or ("R" + kk[1:] if re.fullmatch(r"r\d*", kk) else {"ar": "Ar", "x": "X"}.get(kk))
            if key is None: raise ValueError(f"scope(): unknown column {k!r} (use no, smiles, R/R1/R2..., yield, ee, er, dr, note, group)")
            if kk in ("entry", "id"): key = "_entry"            # (a compound column wins over the entry number)
            d[key] = str(v).strip()
        if not d: continue                                 # (a blank row, as spreadsheets export them: ,,,,)
        if "_entry" in d:
            e_no = d.pop("_entry"); d.setdefault("no", e_no)
        out.append(d)
    return out
def scope_values(e):
    """The results line under a scope product: '85%, 94% ee', '72%, >20:1 dr', a bare number read as a yield or
    an ee in %, a ratio as er or dr; a value that already names itself ('94% ee') stays as written; a footnote
    marker written at the end of a value (72^{b}) goes after its unit (72%^{b}). e: an entry as scope() takes it (its
    columns matched as there, numbers as numbers)."""
    e = (_scope_entries([e]) or [{}])[0]
    num = lambda v: re.fullmatch(r"[<>≤≥~]?\s*[\d.]+", v) is not None
    def mark(v):                                       # a footnote marker at the end (72^{b}) is set after the unit
        m = re.fullmatch(r"(.*?)((?:\^\{[^{}]*\})+)", v)
        if m and m.group(1): return m.group(1), m.group(2)
        v2 = v.translate(str.maketrans("ᵃᵇᶜᵈᵉᶠᵍʰ", "abcdefgh"))   # as a spreadsheet keeps it: 76b, 76 b, 76ᵇ, 76^b, 76[b]
        m = re.fullmatch(r"([<>≤≥~]?\s*[\d.]+(?::[\d.]+)?)\s*(?:\^|\[)?([a-h](?:,\s*[a-h])*)\]?", v2)
        return (m.group(1), "^{" + re.sub(r"\s", "", m.group(2)) + "}") if m else (v, "")
    parts = []
    if "yield" in e:
        v, mk = mark(e["yield"]); parts.append((v + "%" if num(v) else v) + mk)
    for k in ("ee", "er", "dr"):
        if k in e:
            v, mk = mark(e[k])
            parts.append((v if re.search(r"[a-z]", v) else (v + "%" if num(v) and k == "ee" else v) + " " + k) + mk)
    if "note" in e: parts.append(e["note"])
    return ", ".join(parts)


__all__ = [n for n in list(globals()) if not n.startswith("__")]   # every name, for the other parts
