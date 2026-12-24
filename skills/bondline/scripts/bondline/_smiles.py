"""bondline engine: structures from SMILES. Groups contracted into labels (CONTRACT_*, _contract_plan), the
layout second opinion and placement helpers (_layout_bad ... _relieve_labels), curated skeleton layouts
(TEMPLATES, _template_map, where a template's groups go: _tmpl_groups, _tmpl_clear), from_smiles, and what a
like= product shares with its reference (_like_marks, _like_map)."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
from ._mol import *  # noqa: F401,F403


# Groups contracted into one label by from_smiles: (name, SMARTS with the label's atom first, label). "auto" holds the
# groups schemes always write as labels; abbrev=True adds the ones authors usually (not always) write that way.
CONTRACT_AUTO = [
    ("NO2", "[N+](=O)[O-]", "NO2"), ("NO2", "N(=O)=O", "NO2"),
    ("OTBDPS", "[OX2][Si](c1ccccc1)(c1ccccc1)C([CH3])([CH3])[CH3]", "OTBDPS"),
    ("OTBS", "[OX2][Si]([CH3])([CH3])C([CH3])([CH3])[CH3]", "OTBS"),
    ("OTIPS", "[OX2][Si]([CH1]([CH3])[CH3])([CH1]([CH3])[CH3])[CH1]([CH3])[CH3]", "OTIPS"),
    ("OSiEt3", "[OX2][Si]([CH2][CH3])([CH2][CH3])[CH2][CH3]", "OSiEt3"),
    ("OSiMe3", "[OX2][Si]([CH3])([CH3])[CH3]", "OSiMe3"),
    ("TBDPS", "[Si](c1ccccc1)(c1ccccc1)C([CH3])([CH3])[CH3]", "TBDPS"),
    ("TBS", "[Si]([CH3])([CH3])C([CH3])([CH3])[CH3]", "TBS"),
    ("TIPS", "[Si]([CH1]([CH3])[CH3])([CH1]([CH3])[CH3])[CH1]([CH3])[CH3]", "TIPS"),
    ("SiEt3", "[Si]([CH2][CH3])([CH2][CH3])[CH2][CH3]", "SiEt3"), ("SiMe3", "[Si]([CH3])([CH3])[CH3]", "SiMe3"),
    ("SnBu3", "[Sn]([CH2][CH2][CH2][CH3])([CH2][CH2][CH2][CH3])[CH2][CH2][CH2][CH3]", "SnBu3"),
    ("SnMe3", "[Sn]([CH3])([CH3])[CH3]", "SnMe3"),
    ("Bpin", "B1OC([CH3])([CH3])C([CH3])([CH3])O1", "Bpin"), ("B(OH)2", "[BX3]([OH1])[OH1]", "B(OH)2"),
    ("OTf", "[OX2]S(=O)(=O)C(F)(F)F", "OTf"), ("OTs", "[OX2]S(=O)(=O)c1ccc([CH3])cc1", "OTs"),
    ("OMs", "[OX2]S(=O)(=O)[CH3]", "OMs"), ("ONf", "[OX2]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "ONf"),
    ("Ts", "S(=O)(=O)c1ccc([CH3])cc1", "Ts"), ("Tf", "S(=O)(=O)C(F)(F)F", "Tf"),
    ("CF3", "C(F)(F)F", "CF3"), ("CCl3", "C(Cl)(Cl)Cl", "CCl3"),
    ("OLi", "[OX2][Li]", "OLi"), ("ONa", "[OX2][Na]", "ONa"), ("OK", "[OX2][K]", "OK"), ("OMgBr", "[OX2][Mg]Br", "OMgBr"),
    ("MgBr", "[Mg]Br", "MgBr"), ("MgCl", "[Mg]Cl", "MgCl"), ("MgI", "[Mg]I", "MgI"), ("ZnCl", "[Zn]Cl", "ZnCl"),
    ("ZnBr", "[Zn]Br", "ZnBr"), ("ZnI", "[Zn]I", "ZnI")]
CONTRACT_MORE = [
    ("OMOM", "[OX2][CH2][OX2][CH3]", "OMOM"), ("OTHP", "[OX2][CH1]1[CH2][CH2][CH2][CH2][OX2]1", "OTHP"),
    ("OPMB", "[OX2][CH2]c1[cH1][cH1]c(O[CH3])[cH1][cH1]1", "OPMB"), ("OPiv", "[OX2]C(=O)C([CH3])([CH3])[CH3]", "OPiv"),
    ("NHBoc", "[NH1]C(=O)OC([CH3])([CH3])[CH3]", "NHBoc"), ("Boc", "[C;!$(C[#6])](=O)OC([CH3])([CH3])[CH3]", "Boc"),
    ("NHCbz", "[NH1]C(=O)O[CH2]c1ccccc1", "NHCbz"), ("Cbz", "[C;!$(C[#6])](=O)O[CH2]c1ccccc1", "Cbz"),   # (on N or O,
    ("CO2tBu", "C(=O)[OX2]C([CH3])([CH3])[CH3]", "CO2tBu"), ("CO2Bn", "C(=O)[OX2][CH2]c1ccccc1", "CO2Bn"),   # never on C)
    ("CO2Et", "C(=O)[OX2][CH2][CH3]", "CO2Et"), ("CO2Me", "C(=O)[OX2][CH3]", "CO2Me"), ("CO2H", "C(=O)[OH1]", "CO2H"),
    ("NHAc", "[NH1]C(=O)[CH3]", "NHAc"), ("OAc", "[OX2]C(=O)[CH3]", "OAc"), ("OBz", "[OX2]C(=O)c1ccccc1", "OBz"),
    ("OBn", "[OX2][CH2]c1ccccc1", "OBn"), ("OtBu", "[OX2]C([CH3])([CH3])[CH3]", "OtBu"),
    ("OEt", "[OX2][CH2][CH3]", "OEt"), ("OMe", "[OX2][CH3]", "OMe"), ("NMe2", "[NX3]([CH3])[CH3]", "NMe2"),
    ("SMe", "[SX2][CH3]", "SMe"), ("SO2Ph", "S(=O)(=O)c1ccccc1", "SO2Ph"), ("SO2Me", "S(=O)(=O)[CH3]", "SO2Me"),
    ("CN", "C#N", "CN")]
CONTRACT_OPT = [                                            # only when named in abbrev=[...]: a phenyl as text, an
    ("Bn", "[CH2]c1[cH1][cH1][cH1][cH1][cH1]1", "Bn"), ("Bz", "C(=O)c1[cH1][cH1][cH1][cH1][cH1]1", "Bz"),   # alkyl or acyl
    ("Ph", "c1[cH1][cH1][cH1][cH1][cH1]1", "Ph"), ("C6H5", "c1[cH1][cH1][cH1][cH1][cH1]1", "C6H5"),   # as its name
    ("PMB", "[CH2]c1[cH1][cH1]c(O[CH3])[cH1][cH1]1", "PMB"), ("PMP", "c1[cH1][cH1]c(O[CH3])[cH1][cH1]1", "PMP"),
    ("Piv", "C(=O)C([CH3])([CH3])[CH3]", "Piv"), ("Ac", "C(=O)[CH3]", "Ac"), ("tBu", "C([CH3])([CH3])[CH3]", "tBu"),
    ("Cy", "[CH1]1[CH2][CH2][CH2][CH2][CH2]1", "Cy"), ("iPr", "[CH1]([CH3])[CH3]", "iPr"),
    ("Bu", "[CH2;!$([CH2]([CH2,CH3])[CH2,CH3])][CH2][CH2][CH3]", "Bu"), ("nBu", "[CH2;!$([CH2]([CH2,CH3])[CH2,CH3])][CH2][CH2][CH3]", "nBu"),
    ("Pr", "[CH2;!$([CH2]([CH2,CH3])[CH2,CH3])][CH2][CH3]", "Pr"), ("nPr", "[CH2;!$([CH2]([CH2,CH3])[CH2,CH3])][CH2][CH3]", "nPr"),
    ("Et", "[CH2;!$([CH2]([CH2,CH3])[CH2,CH3])][CH3]", "Et"),   # (never the end of a longer chain)
    ("MOM", "[CH2][OX2][CH3]", "MOM"), ("THP", "[CH1]1[CH2][CH2][CH2][CH2][OX2]1", "THP"),
    ("NMe", "[#7X3;R][CH3]", "NMe"),                        # (a ring N-methyl: the N keeps its ring bonds)
    ("NBoc", "[#7X3;R]C(=O)OC([CH3])([CH3])[CH3]", "NBoc"), ("CHO", "[CH1]=[OX1]", "CHO"), ("COOH", "C(=O)[OH1]", "COOH")]
CONTRACT_P = [                                              # a phosphine ligand's P as BINAP's and XPhos's are drawn: by
    ("PPh2", "[PX3;!$(P(c1[cH1][cH1][cH1][cH1][cH1]1)(c1[cH1][cH1][cH1][cH1][cH1]1)c1[cH1][cH1][cH1][cH1][cH1]1)](c1[cH1][cH1][cH1][cH1][cH1]1)c1[cH1][cH1][cH1][cH1][cH1]1", "PPh2"),
    ("PCy2", "[PX3;!$(P([CH1]1[CH2][CH2][CH2][CH2][CH2]1)([CH1]1[CH2][CH2][CH2][CH2][CH2]1)[CH1]1[CH2][CH2][CH2][CH2][CH2]1)]([CH1]1[CH2][CH2][CH2][CH2][CH2]1)[CH1]1[CH2][CH2][CH2][CH2][CH2]1", "PCy2"),
    ("PtBu2", "[PX3;!$(P(C([CH3])([CH3])[CH3])(C([CH3])([CH3])[CH3])C([CH3])([CH3])[CH3])](C([CH3])([CH3])[CH3])C([CH3])([CH3])[CH3]", "PtBu2")]   # (by name, or
                                                            # by "auto" where the molecule drawn out lays out uneven; never
                                                            # two of PPh3's, PCy3's three)
KEEP_BONDS = {"NMe", "NBoc"}                                  # labels whose atom keeps its other bonds (ring bonds)
def _contract_plan(rm, abbrev, keep=(), handles=(), crowd=False):
    """{label atom index: label} and the indices to drop, for the groups of `abbrev` ('auto', True, False/None, or a list
    of names; a name no table has is reported, its group left drawn out) found in rm. A group contracts only if it
    hangs from the rest by one single bond from its label atom and is not the whole molecule; groups are tried in the
    tables' order, each before any smaller group inside it (NHBoc before CO2tBu, OMOM before OMe, Bn before Ph, a listed
    MOM, PMB or PMP before OMe; CO2Me before OBz keeps a methyl benzoate's ring drawn), and never overlap. A group
    holding an atom of `keep` (one the user labels) or an isotope (13C, 18O, 15N) stays drawn out, and so does one that
    would fold an atom of `handles` (a SMILES atom-map number, [CH3:2]) into its label atom's text. A lone methyl left
    over goes into the label (MeMgBr, not a stub of bond) if the user did not label or map it and the label reads back as the
    molecule. crowd=True (the molecule drawn out lays out uneven) adds CONTRACT_P's PPh2, PCy2, PtBu2 to "auto"."""
    from rdkit import Chem
    if not abbrev: return {}, set()
    if isinstance(abbrev, str) and abbrev != "auto":
        raise ValueError(f"from_smiles abbrev={abbrev!r}: give 'auto', True, False or a list of names (abbrev=[{abbrev!r}])")
    names = {g[0] for g in CONTRACT_AUTO + CONTRACT_MORE + CONTRACT_OPT + CONTRACT_P}
    bad = [] if isinstance(abbrev, (str, bool)) else sorted(set(abbrev) - names)
    if bad: print(f"bondline: from_smiles abbrev: no group named {', '.join(map(repr, bad))} (left drawn out); the names: " + ", ".join(sorted(names)))
    table = CONTRACT_AUTO + (CONTRACT_MORE if abbrev is True or not isinstance(abbrev, str) else []) + (CONTRACT_P if crowd else [])
    if not isinstance(abbrev, (str, bool)): table = [g for g in table + CONTRACT_OPT + CONTRACT_P if g[0] in set(abbrev)]
    cand = []                                              # (each group's matches that could contract, in table order)
    for name, sma, text in table:
        q = Chem.MolFromSmarts(sma)
        for mt in rm.GetSubstructMatches(q, useChirality=False):
            g = set(mt)
            if g & set(keep) or (g - {mt[0]}) & set(handles) or len(g) >= rm.GetNumAtoms(): continue
            if any(rm.GetAtomWithIdx(i).GetIsotope() for i in g): continue   # (a 13C, 15N, 18O label stays drawn)
            ext = [(i, n.GetIdx()) for i in mt for n in rm.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in g]
            if name in KEEP_BONDS:                         # the label atom keeps every bond it has outside the group
                if not ext or any(e[0] != mt[0] for e in ext): continue
            else:
                if len(ext) != 1 or ext[0][0] != mt[0]: continue
                if rm.GetBondBetweenAtoms(*ext[0]).GetBondType() != Chem.BondType.SINGLE: continue
            cand.append((mt, g, text))
    lab, drop, used = {}, set(), set()
    while cand:                                            # in that order, but a group holding another goes first (a
        mt, g, text = cand.pop(next(k for k, c in enumerate(cand) if not any(c[1] < d[1] for d in cand)))   # list's MOM
        if not g & used: lab[mt[0]] = text; drop |= g - {mt[0]}; used |= g                                  # before OMe)
    rest = [A for A in rm.GetAtoms() if A.GetIdx() not in used]   # a lone methyl left: one label (MeMgBr, MeOTf), if it is
    if len(lab) == 1 and len(rest) == 1 and rest[0].GetSymbol() == "C" and rest[0].GetTotalNumHs() == 3 and not \
            rest[0].GetIsotope() and rest[0].GetIdx() not in keep and rest[0].GetIdx() not in handles and "Me" not in next(iter(lab.values())):   # not the user's
        (k, t), = lab.items(); lm = label_mol(_anchor("Me" + t)[0], 0, 0)          # and reads back as the molecule
        if lm is not None and Chem.MolToSmiles(Chem.RemoveHs(lm)) == Chem.MolToSmiles(rm): lab[k] = "Me" + t; drop.add(rest[0].GetIdx())
    return lab, drop
def _layout_bad(rm, skip=(), lim=55, fixed=()):
    """True if an RDKit 2D layout is out of shape: bonds more than 1.35 times as long as the shortest, two bonds at an atom
    under lim deg apart (30 at an atom with four ring bonds: check()'s limits), or two crossing. Atoms in skip (contracted
    into a label) do not count. Bonds in fixed ({i, j} pairs: a template's or a like= cage's, laid as it draws them) are
    drawn so on purpose (a perspective bond, a cage's angle or crossing): only the rest are judged, against 1.5 a bond."""
    cf = rm.GetConformer(); P = cf.GetPositions()[:, :2]; skip = set(skip); fixed = set(fixed)
    own = lambda i, j: frozenset((i, j)) in fixed
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds() if not {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & skip]
    L = np.array([norm(P[i] - P[j]) for i, j in E if not own(i, j)] + ([1.5] if fixed else []))
    if not len(L): return False
    if L.min() <= 1e-6 or L.max() / L.min() > 1.35: return True
    for A in rm.GetAtoms():                                 # two bonds at an atom too close
        c = A.GetIdx()
        if c in skip: continue
        ns = sorted((n.GetIdx() for n in A.GetNeighbors() if n.GetIdx() not in skip), key=lambda k: ang(P[k] - P[c]) % 360)
        ts = [ang(P[k] - P[c]) % 360 for k in ns]
        lo = min(lim, 30) if len(ns) >= 4 and all(rm.GetBondBetweenAtoms(c, k).IsInRing() for k in ns) else lim
        if len(ts) > 1 and min(((ts[(k + 1) % len(ts)] - ts[k]) % 360 for k in range(len(ts))
                                if not (own(c, ns[k]) and own(c, ns[(k + 1) % len(ns)]))), default=360) < lo: return True
        bt = [str(b.GetBondType()) for b in A.GetBonds()]      # an sp centre (alkyne, allene, CO2) laid bent, as a
        n2 = [n.GetIdx() for n in A.GetNeighbors()]          # like= map onto a chain makes it (a neighbour contracted
        if len(n2) == len(bt) == 2 and not (own(c, n2[0]) and own(c, n2[1])) and ("TRIPLE" in bt or bt == ["DOUBLE"] * 2) \
                and not all(b.IsInRing() for b in A.GetBonds()) \
                and abs(adiff(ang(P[n2[1]] - P[c]), ang(P[n2[0]] - P[c]))) < 165: return True   # into a label counts;
                                                            # not a cyclic allene or alkyne: its ring bends it)
    return any(_seg_x(P[i], P[j], P[k], P[l]) for (i, j), (k, l) in itertools.combinations(E, 2)
               if not {i, j} & {k, l} and not (own(i, j) and own(k, l)))
def _laid(rm, k):
    """A copy of rm laid out with its atoms taken in another order (k = 1 to 8), or None where that gives no layout."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    n = rm.GetNumAtoms(); o = [(n * k // 9 + i) % n for i in range(n)][::-1 if k % 2 else 1]; t = Chem.RenumberAtoms(rm, o)
    rdDepictor.Compute2DCoords(t); P = t.GetConformer().GetPositions(); out = Chem.Mol(rm)
    if not np.isfinite(P).all(): return None
    for i, x in enumerate(o): out.GetConformer().SetAtomPosition(x, [float(v) for v in P[i]])
    return out
def _odd_turns(rm, skip=(), cage=False):
    """How many places an RDKit layout turns a bond as no chemist would: a one-bond group on a ring atom pointing into the
    ring, two bonds under 58 deg apart outside a three-ring, or a one-bond O, N or halogen within 0.4 of a bond length of a
    bond it is not on. The second number: such narrow angles at an atom with five or more bonds (periodinanes). A cage's
    sharp angles and a methyl of its bridge inside it (camphor's) are its perspective: not counted."""
    P = rm.GetConformer().GetPositions()[:, :2]; ri = rm.GetRingInfo(); n = n5 = 0
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds() if not {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & set(skip)]
    med = float(np.median([norm(P[i] - P[j]) for i, j in E])) if E else 1.0
    for A in rm.GetAtoms():
        c = A.GetIdx()
        if c in skip or A.GetDegree() != 1 or A.GetSymbol() == "C": continue
        for i, j in E:
            if c in (i, j): continue
            v = P[j] - P[i]; t = min(1.0, max(0.0, float((P[c] - P[i]) @ v) / max(float(v @ v), 1e-9)))
            n += norm(P[i] + t * v - P[c]) < 0.4 * med
    for A in rm.GetAtoms():
        c = A.GetIdx(); ns = [x.GetIdx() for x in A.GetNeighbors() if x.GetIdx() not in skip]
        if c in skip: continue
        ts = sorted((ang(P[k] - P[c]) % 360, k) for k in ns)
        k_ = sum((ts[(i + 1) % len(ts)][0] - t) % 360 < 58 and not ri.AreAtomsInSameRingOfSize(k, ts[(i + 1) % len(ts)][1], 3)
                 and not (ri.NumAtomRings(c) > 1) for i, (t, k) in enumerate(ts)) if len(ts) > 1 and not cage else 0
        if len(ns) > 4: n5 += k_
        else: n += k_
        for r in ri.AtomRings():
            if c in r and len(r) < 9:
                u = unit(P[list(r)].mean(0) - P[c]); n += sum(k not in r and rm.GetAtomWithIdx(k).GetDegree() == 1 and
                                                                         not (cage and rm.GetAtomWithIdx(k).GetSymbol() == "C") and unit(P[k] - P[c]) @ u > 0.7 for k in ns)
    return n, n5
def _fit_layout(rm, alt, target):
    """rm's conformer set to alt's layout turned (and mirrored, if that fits better) onto target {index: (x, y)}."""
    Q = alt.GetConformer().GetPositions()[:, :2]; ks = sorted(target)
    Lq = [norm(Q[b.GetBeginAtomIdx()] - Q[b.GetEndAtomIdx()]) for b in alt.GetBonds()]
    if Lq: Q = Q * (1.5 / max(float(np.median(Lq)), 1e-6))   # (RDKit's own units: 1.5 a bond, as the target's)
    T = np.array([target[k] for k in ks], float); best = None
    for refl in (False, True):
        Pk = Q[ks] * ([-1, 1] if refl else [1, 1]); pc, tc = Pk.mean(0), T.mean(0)
        U, _, Vt = np.linalg.svd((Pk - pc).T @ (T - tc)); R = U @ Vt
        if np.linalg.det(R) < 0: U[:, -1] *= -1; R = U @ Vt
        err = float(np.sqrt((((Pk - pc) @ R + tc - T) ** 2).sum(1).mean()))
        if best is None or err < best[0]: best = (err, refl, R, pc, tc)
    _, refl, R, pc, tc = best; Q = (Q * ([-1, 1] if refl else [1, 1]) - pc) @ R + tc; cf = rm.GetConformer()
    for k in range(rm.GetNumAtoms()): cf.SetAtomPosition(k, (float(Q[k][0]), float(Q[k][1]), 0.0))
def _skeleton(rm, drop, heads):
    """rm without the atoms that contracted groups fold into their labels (drop) beyond the label atoms' (heads') own
    neighbours, for the layout: a TIPS's or a phenyl's outer atoms, not drawn, would crowd it, while the first shell
    stands for the label's own room (NO2's O's); and the kept indices (its atom k is rm's keep[k])."""
    from rdkit import Chem
    cut = {i for i in drop if not any(n.GetIdx() in heads for n in rm.GetAtomWithIdx(i).GetNeighbors())}
    keep = [i for i in range(rm.GetNumAtoms()) if i not in cut]; sk = Chem.RWMol(rm)
    for i in sorted(cut, reverse=True): sk.RemoveAtom(i)
    sk = sk.GetMol(); sk.UpdatePropertyCache(False); Chem.SanitizeMol(sk, Chem.SanitizeFlags.SANITIZE_SYMMRINGS)
    return sk, keep
def _unskeleton(rm, sk, keep):
    """rm with sk's layout for its drawn atoms; each contracted group's own atoms are carried with its label atom (as
    RDKit lays rm out, turned to the label's new bond), where later steps still see them."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    ref = Chem.Mol(rm); rdDepictor.SetPreferCoordGen(False); rdDepictor.Compute2DCoords(ref); rdDepictor.SetPreferCoordGen(True)
    Q = ref.GetConformer().GetPositions()[:, :2]; S_ = sk.GetConformer().GetPositions()[:, :2]
    P = np.zeros((rm.GetNumAtoms(), 2)); kept = set(keep)
    for k, o in enumerate(keep): P[o] = S_[k]
    Ls = [norm(S_[b.GetBeginAtomIdx()] - S_[b.GetEndAtomIdx()]) for b in sk.GetBonds()]
    Lq = [norm(Q[b.GetBeginAtomIdx()] - Q[b.GetEndAtomIdx()]) for b in rm.GetBonds()]
    f = float(np.median(Ls)) / float(np.median(Lq)) if Ls and Lq else 1.0
    for c in keep:
        A = rm.GetAtomWithIdx(c); out = [n.GetIdx() for n in A.GetNeighbors() if n.GetIdx() not in kept]
        if not out: continue
        own = [n.GetIdx() for n in A.GetNeighbors() if n.GetIdx() in kept]   # the group turned with its label's bonds
        u0 = sum((unit(Q[c] - Q[x]) for x in own), np.zeros(2)); u1 = sum((unit(P[c] - P[x]) for x in own), np.zeros(2))
        t = math.atan2(u1[1], u1[0]) - math.atan2(u0[1], u0[0]) if norm(u0) > 1e-6 and norm(u1) > 1e-6 else 0.0
        R = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
        seen, todo = set(out), list(out)
        while todo:
            y = todo.pop(); P[y] = P[c] + R @ (Q[y] - Q[c]) * f
            for z in rm.GetAtomWithIdx(y).GetNeighbors():
                if z.GetIdx() not in kept and z.GetIdx() not in seen: seen.add(z.GetIdx()); todo.append(z.GetIdx())
    cf = ref.GetConformer()
    for k in range(rm.GetNumAtoms()): cf.SetAtomPosition(k, (float(P[k][0]), float(P[k][1]), 0.0))
    for k, o in enumerate(keep):                            # (a branch _even_links turned to make room stays marked)
        if sk.GetAtomWithIdx(k).HasProp("_bl_turned"): ref.GetAtomWithIdx(o).SetBoolProp("_bl_turned", True)
    return ref
def _even_links(rm, quality, q, skip=()):
    """rm (and its quality q) with each bond that is in no ring and that RDKit's layout stretched or squashed (a crowded
    biaryl's, 3.7 BU in BINAP) set back to the median bond, the smaller side moved along it, where that brings no atom
    within check()'s TOUCH of the other side or onto a bond of it and quality() (crossings, labels on labels or bonds) is no worse. Atoms in skip (in a label) do not
    count as atoms."""
    from rdkit import Chem
    n = rm.GetNumAtoms(); E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.IsInRing()) for b in rm.GetBonds()]
    nb = [{x.GetIdx() for x in rm.GetAtomWithIdx(k).GetNeighbors()} for k in range(n)]
    def side(x, c):                                         # atoms reached from x without passing c
        out, todo = {x}, [x]
        while todo:
            for z in nb[todo.pop()]:
                if z != c and z not in out: out.add(z); todo.append(z)
        return out
    for _ in range(len(E)):
        P = rm.GetConformer().GetPositions()[:, :2]; L = [norm(P[i] - P[j]) for i, j, _r in E]; med = float(np.median(L))
        todo_ = sorted((k for k, (i, j, r) in enumerate(E) if not r and abs(L[k] / med - 1) > 0.05), key=lambda k: -abs(L[k] / med - 1))
        for k in todo_:
            i, j, _r = E[k]; S_ = side(j, i)
            if i in S_: continue                            # (a bond in no SSSR ring but on a cycle)
            if len(S_) > n / 2: i, j = j, i; S_ = side(j, i)
            Q0 = P.copy(); Q0[sorted(S_)] += unit(P[j] - P[i]) * (med - L[k])
            def fits(Q):                                    # no atom within TOUCH of the other side, none on its bonds
                if min([norm(Q[a] - Q[c]) for a in S_ - skip for c in range(n) if c not in S_ and c not in nb[a] and c not in skip]
                       + [9]) < TOUCH * med: return False
                on = lambda x, y, z: seg_box_gap(Q[y], Q[z], (*(Q[x] - 1e-9), *(Q[x] + 1e-9))) < 0.35 * med   # (an atom on a bond)
                return not any(on(a, y, z) for a in range(n) if a not in skip for y, z, _r in E if a not in (y, z) and not {y, z} & skip
                               and (a in S_) != (y in S_ and z in S_) and (a in S_) != (y in S_ or z in S_))
            ways = [(Q0, None, None)]                          # blocked: a small branch on a ring atom turned 30 deg off its
            if not fits(Q0):                                 # bisector to make room (XPhos's ortho iPr, whose methyl sits
                ways = []                                    # on the PCy2 at either face: it is symmetric about its bond)
                near = {a for a in range(n) for c in range(n) if a not in skip and c not in skip and c not in nb[a]
                        and (a in S_) != (c in S_) and norm(Q0[a] - Q0[c]) < TOUCH * med}
                for r in range(n):
                    rb = [b for b in rm.GetAtomWithIdx(r).GetBonds()]
                    ex = [b for b in rb if not b.IsInRing()]
                    if r in skip or len(rb) != 3 or len(ex) != 1 or ex[0].GetBondType() != Chem.BondType.SINGLE: continue
                    x = ex[0].GetOtherAtomIdx(r); B = side(x, r)
                    if r in B or len(B) > 4 or not B & near or B & skip or (i in B or j in B) or \
                            any(rm.GetAtomWithIdx(a).GetSymbol() != "C" for a in B): continue   # (an alkyl: no label of its own)
                    r1, r2 = [b.GetOtherAtomIdx(r) for b in rb if b.IsInRing()]; u = -(unit(Q0[r1] - Q0[r]) + unit(Q0[r2] - Q0[r]))
                    if norm(u) < 1e-6: continue
                    off = adiff(ang(Q0[x] - Q0[r]), ang(u))      # (to 30 deg off exactly: the gem position)
                    for d in (30 - off, -30 - off):
                        t = math.radians(d); cs, sn = math.cos(t), math.sin(t); Q = Q0.copy()
                        for a in B: v = Q0[a] - Q0[r]; Q[a] = Q0[r] + np.array([cs * v[0] - sn * v[1], sn * v[0] + cs * v[1]])
                        ways.append((Q, x, B | {r}))
            for Q, x, B in ways:                            # (a turned branch clear of every atom and bond, its own side's too)
                if x is not None and (not fits(Q) or min([norm(Q[a] - Q[c]) / (TOUCH if rm.GetAtomWithIdx(c).GetSymbol() == "C" else 0.8)
                                                          for a in B - skip for c in range(n) if c not in B and c not in nb[a]
                                                          and c not in skip] + [9]) < med   # (a label: 0.8)
                                      or any(seg_box_gap(Q[y], Q[z], (*(Q[a] - 1e-9), *(Q[a] + 1e-9))) < 0.35 * med
                                             for a in range(n) if a not in skip for y, z, _r in E if a not in (y, z)
                                             and not {y, z} & skip and ((a in B) != ({y, z} <= B)) and ({y, z} & B or a in B))): continue
                new = Chem.Mol(rm); cf = new.GetConformer()
                for a in range(n): cf.SetAtomPosition(a, (float(Q[a][0]), float(Q[a][1]), 0.0))
                qa = quality(new)
                if qa[0] <= q[0] and qa[1] <= q[1] and qa[3] <= q[3] and qa[4] <= q[4] and qa[2] <= q[2]:
                    if x is not None: new.GetAtomWithIdx(x).SetBoolProp("_bl_turned", True)   # (check(): deliberate)
                    break
            else: continue
            rm, q = new, qa; break
        else: break
    return rm, q
def _square_rings(rm, quality, q, skip=()):
    """rm (and q) with RDKit's small skews that check() names set square: a single bond from a ring atom with no other
    group set 12-40 deg off the ring's exterior bisector (methadone's phenyl, nifedipine's NO2: 15 deg) put on it, and
    the bonds at an atom in no ring spread 105/120/135 (or a chain's 135 deg bend) set back to 120 deg, the smaller sides turned about the
    atom, where that brings no atom within check()'s TOUCH of the rest and quality() is no worse. Atoms in skip (in a
    label) do not count as atoms; a bridged system's atoms and sp centres are left as laid."""
    from rdkit import Chem
    n = rm.GetNumAtoms(); nb = [{x.GetIdx() for x in rm.GetAtomWithIdx(k).GetNeighbors()} for k in range(n)]
    cage = set().union(*_bridged_systems(rm)) if rm.GetRingInfo().NumRings() > 1 else set()
    def side(x, c):                                         # atoms reached from x without passing c
        out, todo = {x}, [x]
        while todo:
            for z in nb[todo.pop()]:
                if z != c and z not in out: out.add(z); todo.append(z)
        return out
    def turn(c, mv):                                        # mv: [(atoms, deg)] turned about c, if it fits
        nonlocal rm, q
        P = rm.GetConformer().GetPositions()[:, :2]; Q = P.copy(); S_ = set()
        for B, d in mv:
            t = math.radians(d); cs, sn = math.cos(t), math.sin(t); S_ |= B
            for a in B: v = P[a] - P[c]; Q[a] = P[c] + np.array([cs * v[0] - sn * v[1], sn * v[0] + cs * v[1]])
        med = float(np.median([norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]) for b in rm.GetBonds()]))
        near = lambda R: min([norm(R[a] - R[o]) for a in S_ - set(skip) for o in range(n) if o not in S_ and o != c
                              and o not in nb[a] and o not in skip] + [9])
        if near(Q) < min(near(P), TOUCH * med): return
        new = Chem.Mol(rm); cf = new.GetConformer()
        for a in S_: cf.SetAtomPosition(a, (float(Q[a][0]), float(Q[a][1]), 0.0))
        qa = quality(new)
        if qa[0] <= q[0] and qa[1] <= q[1] and qa[3] <= q[3] and qa[4] <= q[4] and qa[2] <= q[2]: rm, q = new, qa
    for A in rm.GetAtoms():
        c = A.GetIdx(); bs = list(A.GetBonds()); bt = [str(b.GetBondType()) for b in bs]
        if c in skip or c in cage or "TRIPLE" in bt or bt.count("DOUBLE") > 1 or any(b.GetBondDir() != Chem.BondDir.NONE for b in bs): continue
        P = rm.GetConformer().GetPositions()[:, :2]; ns = [b.GetOtherAtomIdx(c) for b in bs]
        t = {x: ang(P[x] - P[c]) for x in ns}
        if len(bs) == 3 and sum(b.IsInRing() for b in bs) == 2:   # a ring atom's one group off the bisector
            bx = next(b for b in bs if not b.IsInRing()); x = bx.GetOtherAtomIdx(c); r1, r2 = [y for y in ns if y != x]
            u = -(unit(P[r1] - P[c]) + unit(P[r2] - P[c]))
            if x in skip or bx.GetBondType() != Chem.BondType.SINGLE or norm(u) < 1e-6: continue
            off = adiff(ang(u), t[x]); S_ = side(x, c)
            if not 12 < abs(off) <= 40 or c in S_: continue   # (check()'s 12 deg)
            turn(c, [(S_, off)] if len(S_) <= n / 2 else [(set(range(n)) - S_, -off)])
        elif len(bs) in (2, 3) and not A.IsInRing():         # an atom in no ring: its bonds 120 deg apart
            Ss = {x: side(x, c) for x in ns}
            if any(c in S_ for S_ in Ss.values()): continue
            big = max(ns, key=lambda x: (len(Ss[x]), -x)); rest = sorted((x for x in ns if x != big), key=lambda x: (t[x] - t[big]) % 360)
            if len(ns) == 2 and all(rm.GetAtomWithIdx(x).GetSymbol() in ("P", "S") and rm.GetAtomWithIdx(x).GetDegree() == 4
                                    and not rm.GetAtomWithIdx(x).IsInRing() for x in ns):   # a link between two P (or S) laid
                g = [np.diff(sorted(ang(P[y] - P[x]) % 360 for y in nb[x]) + [0]) for x in ns]   # as crosses, set straight
                pp = [z for x in ns for y in nb[x] - {c} for z in nb[y] - {x} if rm.GetAtomWithIdx(z).GetSymbol() in ("P", "S")]
                if not pp and all(abs((v % 360) - 90) <= 6 for gx in g for v in list(gx[:3]) + [360 - sum(gx[:3])]):   # on, so their
                    d = adiff(t[big] + 180, t[rest[0]])     # groups stand side by side, not turned into one another
                    if 10 < abs(d) <= 60: turn(c, [(Ss[rest[0]], d)])   # (NAD+'s O- and =O; a longer chain, ATP's, needs
                                                    # every link set at once: left)
                continue
            want = [t[big] + 120, t[big] + 240] if len(ns) == 3 else [t[big] + (120 if (t[rest[0]] - t[big]) % 360 < 180 else 240)]
            dv = [adiff(w, t[x]) for x, w in zip(rest, want)]
            if len(ns) == 2 and abs(adiff(t[rest[0]], t[big])) > 165: continue   # (straight on: 180 will do)
            if max(abs(d) for d in dv) <= (10 if len(ns) == 2 else 14) or any(abs(d) > 30 for d in dv): continue   # (check()'s limits)
            turn(c, [(Ss[x], d) for x, d in zip(rest, dv)])
    return rm, q
def _place_free(rm, pins):
    """Around a pinned or like= drawing, RDKit can lay an unpinned substituent onto a ring bond or onto its neighbour's
    (the Me and OH of a pinned cage side by side, a C=O on a ring bond, THG's two ethyls): each such branch hanging from a
    pinned atom is turned, as a whole, into the free sector round that atom with the most room (a gem pair 30 deg either
    side of its middle; a chain's next atom 120 deg on, either way). A lone branch on the end of a pinned chain is set
    to go on in zigzag, parallel to the bond before, where that has as much room (an alcohol like= its CHO aldehyde)."""
    cf = rm.GetConformer(); P = cf.GetPositions()[:, :2]; n = rm.GetNumAtoms()
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds()]
    L0 = float(np.median([norm(P[i] - P[j]) for i, j in E])) if E else 1.5
    def branch(x, c):                                       # atoms reached from x without passing c
        out, todo = {x}, [x]
        while todo:
            y = todo.pop()
            for z in rm.GetAtomWithIdx(y).GetNeighbors():
                k = z.GetIdx()
                if k != c and k not in out: out.add(k); todo.append(k)
        return out
    def room(S_, c):                                        # clearance of a branch from every other atom and bond (a
        d = 9.0                                             # terminal OH, NH2 counts its H's letter too, written away
        for k in S_:                                        # from its bond)
            pts = [P[k]]
            A_ = rm.GetAtomWithIdx(k)
            if A_.GetSymbol() != "C" and A_.GetDegree() == 1 and A_.GetTotalNumHs():
                pts.append(P[k] + np.array([0.7 if P[k][0] >= P[c][0] - 1e-6 else -0.7, 0.0]) * L0 / 1.5)
            for q in pts:
                for x in range(n):
                    if x not in S_ and x != c: d = min(d, norm(q - P[x]))
                for i, j in E:
                    if i in S_ or j in S_ or c in (i, j): continue
                    a, b = P[i], P[j]; t = np.clip((q - a) @ (b - a) / max((b - a) @ (b - a), 1e-9), 0, 1)
                    d = min(d, norm(q - (a + t * (b - a))))
        return d
    for c in sorted(pins):
        A = rm.GetAtomWithIdx(c)
        fr = [nb.GetIdx() for nb in A.GetNeighbors() if nb.GetIdx() not in pins]
        fr = [x for x in fr if not (branch(x, c) & pins)]
        if not fr or len(fr) > 2: continue
        bt = [str(b.GetBondType()) for b in A.GetBonds()]   # (an sp centre's free branch stays straight on, as laid)
        if len(bt) == 2 and ("TRIPLE" in bt or bt == ["DOUBLE"] * 2): continue
        Bs = [branch(x, c) for x in fr]
        fixed = sorted(ang(P[nb.GetIdx()] - P[c]) % 360 for nb in A.GetNeighbors() if nb.GetIdx() not in fr)
        b_ = [nb.GetIdx() for nb in A.GetNeighbors() if nb.GetIdx() not in fr]
        a_ = [nb.GetIdx() for nb in rm.GetAtomWithIdx(b_[0]).GetNeighbors() if nb.GetIdx() != c and nb.GetIdx() in pins] \
            if len(b_) == 1 and len(fr) == 1 and b_[0] in pins else []
        zz = ang(P[b_[0]] - P[a_[0]]) if len(a_) == 1 else None   # a pinned chain's end: its zigzag goes on parallel to
        def crowded():                                      # the bond before (an alcohol's OH where its aldehyde's CHO
            for x, S_ in zip(fr, Bs):                       # label stood, not folded back beside the chain)
                t = ang(P[x] - P[c])
                if room(S_, c) < 0.6 * L0 or any(abs(adiff(t, f)) < 45 for f in fixed): return True
                if zz is not None and abs(adiff(t, zz)) > 15: return True
            return len(fr) == 2 and abs(adiff(ang(P[fr[0]] - P[c]), ang(P[fr[1]] - P[c]))) < 45
        if not fixed or not crowded(): continue
        gaps = [((fixed[(k + 1) % len(fixed)] - fixed[k]) % 360 or 360, fixed[k]) for k in range(len(fixed))]
        old = P.copy(); best = None
        for g, t0 in gaps:
            if g < (70 if len(fr) == 1 else 120): continue
            mid = t0 + g / 2
            if len(fr) == 1:                                # a lone group: anywhere 45 deg clear of the bonds
                cands = [[mid]] + [[t0 + d] for d in range(45, int(g) - 44, 10)] if len(fixed) > 1 else \
                        [[t0 + 120], [t0 + 240]]            # (a chain's next atom zigzags on, either way, not straight)
            else: cands = [[mid - min(30, g / 4), mid + min(30, g / 4)]]
            for ts in cands:
                order = sorted(range(len(fr)), key=lambda k: adiff(ang(old[fr[k]] - old[c]), mid))   # keep their order
                for k, t in zip(order, ts):
                    rot = math.radians(adiff(t, ang(old[fr[k]] - old[c]))); cs, sn = math.cos(rot), math.sin(rot)
                    for y in Bs[k]:
                        v = old[y] - old[c]; P[y] = old[c] + np.array([cs * v[0] - sn * v[1], sn * v[0] + cs * v[1]])
                sc = (round(min(min(room(S_, c) for S_ in Bs), 0.9 * L0), 2), -abs(adiff(ts[0], mid if zz is None else zz)), g)
                if best is None or sc > best[0]: best = (sc, P.copy())
                P[:] = old
        r0 = min(room(S_, c) for S_ in Bs)
        if best is not None and (best[0][0] > r0 or zz is not None and best[0][0] >= round(min(r0, 0.9 * L0), 2)
                                 and best[0][1] > -abs(adiff(ang(old[fr[0]] - old[c]), zz))): P[:] = best[1]
    for k in range(n): cf.SetAtomPosition(k, (float(P[k][0]), float(P[k][1]), 0.0))
def _like_marks(m, ref, tol=0.15):
    """At each stereocentre a like= product shares with its drawing (same place), move the wedge or hash to the bond the
    drawing marks, so one scheme keeps one convention (an alcohol and its TBS ether both wedged on C-O); wedge or hash as
    keeps the centre's configuration (the sign of its neighbours' signed volume)."""
    def vol(c, nb, z):
        V = np.array([[*(x.xy - c.xy), z.get(x.uid, 0.0)] for x in nb])
        return np.sign(np.linalg.det(V if len(V) == 3 else np.array([V[1] - V[0], V[2] - V[0], V[3] - V[0]])))
    at = lambda p, ms: next((x for x in ms if norm(x.xy - p) < tol), None)
    for c in m.atoms:
        sb = [b for b in m.bonds if b.a is c and b.style in ("wedge", "hash")]
        nb = m.nbrs(c)
        if len(sb) != 1 or len(nb) not in (3, 4): continue
        cr = at(c.xy, ref.atoms)
        if cr is None: continue
        rb = [b for b in ref.bonds if b.a is cr and b.style in ("wedge", "hash")]
        if len(rb) != 1: continue
        y = at(rb[0].b.xy, nb)
        if y is None or y is sb[0].b or m.find(c, y).order != 1: continue
        v0 = vol(c, nb, {sb[0].b.uid: 1.0 if sb[0].style == "wedge" else -1.0}); v1 = vol(c, nb, {y.uid: 1.0})
        if not v0 or not v1: continue
        old = sb[0]; old.style = "plain"; fr = m.find(c, y).free   # (a cage's perspective bond stays free)
        m.bonds.remove(m.find(c, y)); m.bond(c, y, 1, "wedge" if v1 == v0 else "hash").free = fr   # (no unbond(): no
                                                                                                   # gem swing)
def _bond_len(rm, P):
    """The median bond length of rm at positions P (RDKit's own layout 1.5, CoordGen's 1.0), 1.5 with no bonds."""
    L = [norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]) for b in rm.GetBonds()]
    return float(np.median(L)) if L else 1.5
def _pack_row(rm, gap=2.0):
    """rm's fragments (a salt's acid, a 2:1 salt's second copy) set side by side in SMILES order, centred on one line and
    slid together until gap (BU) separates their nearest atoms: a template's fixed layout leaves them where RDKit
    happens to put them, on or against the molecule, and CoordGen sets them as close as 0.9 BU (_frags_touch). A
    charged ion of up to three atoms then goes beside its partner (_place_ions)."""
    from rdkit import Chem
    fr = sorted(Chem.GetMolFrags(rm), key=min)
    if len(fr) < 2: return
    cf = rm.GetConformer(); P = cf.GetPositions()[:, :2]; done = list(fr[0]); gap *= _bond_len(rm, P)
    for f in fr[1:]:
        f = list(f); Q, R = P[f], P[done]
        P[f] += [R[:, 0].max() + gap - Q[:, 0].min(), (R[:, 1].min() + R[:, 1].max() - Q[:, 1].min() - Q[:, 1].max()) / 2]
        dx = P[f][:, None, 0] - P[done][None, :, 0]; dy = P[f][:, None, 1] - P[done][None, :, 1]   # the slide that
        ok = np.abs(dy) < gap                               # brings the nearest pair to gap apart, in one step (a few
        if ok.any(): P[f, 0] -= (dx - np.sqrt(np.maximum(gap * gap - dy * dy, 0)))[ok].min()   # steps along the
                                                            # nearest pair left a 2:1 salt's copies 3 BU apart)
        done += f
    for k in range(rm.GetNumAtoms()): cf.SetAtomPosition(k, (float(P[k][0]), float(P[k][1]), 0.0))
def _frags_touch(rm, near=1.6):
    """True when two of rm's fragments come within near (BU) of each other: CoordGen sets a salt's
    parts as close as 0.9 BU (amlodipine besylate's acid on its ester, HATU's PF6- on an NMe2, Selectfluor's two BF4-).
    A charged ion of up to three atoms is left out: _place_ions seats it, as are lone atoms with no bond at all (C.O)."""
    from rdkit import Chem
    if not rm.GetNumBonds(): return False
    fr = [list(f) for f in Chem.GetMolFrags(rm)
          if len(f) > 3 or not sum(rm.GetAtomWithIdx(i).GetFormalCharge() for i in f)]
    P = rm.GetConformer().GetPositions()[:, :2]; near *= _bond_len(rm, P)
    return any(np.hypot(*(P[f][:, None, :] - P[g][None, :, :]).transpose(2, 0, 1)).min() < near
               for f, g in itertools.combinations(fr, 2))
def _place_ions(m):
    """The counter-ion of a salt (a charged fragment of up to three atoms) beside the opposite charge, as a chemist writes
    it: 2 BU out from that atom along its free direction (further if anything else is nearer than 1.6 BU), not where
    RDKit sets disconnected fragments side by side, 1 BU off."""
    seen, frs = set(), []
    for a in m.atoms:
        if a.uid not in seen: f = m.frag(a); seen.update(x.uid for x in f); frs.append(f)
    if len(frs) < 2: return
    main = max(frs, key=len)
    for f in frs:
        q = sum(x.charge for x in f)
        if f is main or len(f) > 3 or not q: continue
        cen = np.mean([x.xy for x in f], axis=0)
        part = [x for x in main if x.charge * q < 0] or main
        c = min(part, key=lambda x: norm(x.xy - cen))
        v = -sum((unit(n.xy - c.xy) for n in m.nbrs(c)), np.zeros(2)); d = unit(v) if norm(v) > 1e-6 else unit(cen - c.xy)
        ins = {x.uid for x in f}; sh0 = None
        ts = sorted(ang(n.xy - c.xy) % 360 for n in m.nbrs(c))   # (where that way runs into the molecule, as from a
        gs = sorted((((ts[(i + 1) % len(ts)] - ts[i]) % 360 or 360), ts[i]) for i in range(len(ts)))[::-1]   # ring N
        for e in [d] + [dirv(t + g / 2) for g, t in gs] + [dirv(t) for t in range(0, 360, 30)]:   # in a cage: the
            for r in (2.0, 2.5, 3.0, 3.5, 4.0):                                                   # middle of its
                sh = c.xy + e * r - cen                                                           # widest gap, then
                if all(norm(x.xy + sh - y.xy) >= 1.6 for x in f for y in m.atoms if y.uid not in ins): break   # any)
            else:
                sh0 = sh if sh0 is None else sh0; continue
            break
        else: sh = sh0
        for x in f: x.xy = x.xy + sh
def _keep_ez(rm, soft, hard=()):
    """A layout built round fixed atoms (like=, xy=) can put a free substituent of a double bond on the wrong side (the
    methyl that takes a vinyl bromide's Br trans to the chain): reflect one side of each such bond across it, so every
    E/Z drawn is the SMILES's. The side reflected holds fewer atoms laid out like= another drawing (soft) and none
    pinned by xy= (hard); a bond in a ring keeps the ring's own geometry."""
    from rdkit import Chem
    BS = Chem.BondStereo; cf = rm.GetConformer(); n = rm.GetNumAtoms()
    P = np.array([[cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y] for i in range(n)])
    def side_of(a, other):                                   # atoms on a's side of the bond a=other, a itself left out
        out, todo = set(), [x.GetIdx() for x in rm.GetAtomWithIdx(a).GetNeighbors() if x.GetIdx() != other]
        while todo:
            x = todo.pop()
            if x in out or x == a: continue
            out.add(x); todo += [y.GetIdx() for y in rm.GetAtomWithIdx(x).GetNeighbors() if y.GetIdx() != a]
        return out
    moved = False
    for b in rm.GetBonds():
        st = b.GetStereo()
        if st not in (BS.STEREOE, BS.STEREOZ, BS.STEREOCIS, BS.STEREOTRANS) or b.IsInRing(): continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx(); s0, s1 = list(b.GetStereoAtoms())
        u = P[j] - P[i]; c0, c1 = cross(u, P[s0] - P[i]), cross(u, P[s1] - P[i])
        if abs(c0) < 1e-6 or abs(c1) < 1e-6 or ((c0 > 0) == (c1 > 0)) == (st in (BS.STEREOZ, BS.STEREOCIS)): continue
        sides = [S_ for S_ in (side_of(j, i), side_of(i, j)) if not S_ & set(hard) and not S_ & {i, j}]
        if not sides: continue
        S_ = min(sides, key=lambda S_: (len(S_ & soft), len(S_)))
        e = unit(u)
        for k in S_:                                         # mirrored in the line through i and j
            v = P[k] - P[i]; P[k] = P[i] + 2 * (v @ e) * e - v
        moved = True
    if moved:
        for k in range(n): cf.SetAtomPosition(k, (float(P[k][0]), float(P[k][1]), 0.0))
def _members(rm, c, drop):
    """Atom indices a contracted label at c stands for (c and the dropped atoms reached from it)."""
    seen, todo = {c}, [c]
    while todo:
        x = todo.pop()
        for n in rm.GetAtomWithIdx(x).GetNeighbors():
            if n.GetIdx() in drop and n.GetIdx() not in seen: seen.add(n.GetIdx()); todo.append(n.GetIdx())
    return seen
def _house_order(rm):
    """(rm with its atoms in canonical order, the old index of each new atom), so that CC(C)=O and O=C(C)C are laid out as
    one molecule. A salt keeps its parts in the order written, each part canonical inside."""
    from rdkit import Chem
    fr = Chem.GetMolFrags(rm); parts, order = [], []
    for f in fr:
        parts.append(Chem.MolFragmentToSmiles(rm, f)); order += [int(i) for i in rm.GetProp("_smilesAtomOutputOrder").strip("[],").split(",")]
    ps = Chem.SmilesParserParams(); ps.removeHs = False; out = Chem.MolFromSmiles(".".join(parts), ps)
    if out is None or sorted(order) != list(range(rm.GetNumAtoms())) or out.GetNumAtoms() != len(order) or \
            Chem.MolToSmiles(out) != Chem.MolToSmiles(rm): return rm, list(range(rm.GetNumAtoms()))
    return out, order
def _straight_cations(rm):
    """An acylium or vinyl cation, R-C+=O: its C is sp, so its two bonds are in line (CoordGen bends them)."""
    for A in rm.GetAtoms():
        nb = [n.GetIdx() for n in A.GetNeighbors()]
        if A.GetSymbol() != "C" or A.GetFormalCharge() != 1 or A.GetTotalNumHs() or len(nb) != 2 or A.IsInRing() or \
                sum(b.GetBondTypeAsDouble() for b in A.GetBonds()) != 3: continue
        i, j = sorted(nb, key=lambda k: rm.GetAtomWithIdx(k).GetDegree()); cf = rm.GetConformer(); P = cf.GetPositions()[:, :2]; c = P[A.GetIdx()]
        t = adiff(ang(c - P[j]), ang(P[i] - c)); side, todo = {i, A.GetIdx()}, [i]
        while todo:
            for n in rm.GetAtomWithIdx(todo.pop()).GetNeighbors():
                if n.GetIdx() not in side: side.add(n.GetIdx()); todo.append(n.GetIdx())
        for k in side - {A.GetIdx()}: x, y = c + rotv(P[k] - c, t); cf.SetAtomPosition(k, (float(x), float(y), 0.0))
def _is_tm(z): return 21 <= z <= 30 or 39 <= z <= 48 or 57 <= z <= 80   # (a transition metal, by atomic number)
def _sugars(rm, rings, het):
    """Each sugar ring as (its O, its anomeric carbon, its atoms)."""
    from rdkit import Chem
    sug = []
    for r in rings:
        o = [i for i in r if het(i)]; exo = [i for i in r if i not in o and any(het(z.GetIdx()) and z.GetIdx() not in r for z in rm.GetAtomWithIdx(i).GetNeighbors())]
        if len(r) in (5, 6) and len(o) == 1 and rm.GetAtomWithIdx(o[0]).GetSymbol() == "O" and len(exo) > 1 and \
                all(rm.GetAtomWithIdx(i).GetHybridization() == Chem.HybridizationType.SP3 for i in r if i not in o):
            an = [i for i in r if i in exo and rm.GetBondBetweenAtoms(i, o[0])]
            if an: sug.append((o[0], an[0], list(r)))
    return sug
def _house_pose(rm, clab, drop, quality=None, aim=None, part=None):
    """Turn (by 30 deg steps) and mirror the finished layout into the house orientation, so a molecule stands the same way
    in every figure: bonds on the 30/90/150 deg grid (a linear molecule level), C=O up, ring-fusion bonds upright, the long axis level, the
    heteroatoms on the right (a ring's own N, O or S low), as textbooks and journals draw them. Set before the wedges are
    chosen, so a mirrored layout keeps its configurations. A ring system of five-rings has a side level. aim=(i, j, deg)
    (align=) fixes the turn: the better of the two mirror images with the bond i->j along deg. part: one ion or molecule of a
    salt, turned where it stands."""
    from rdkit import Chem
    cf = rm.GetConformer(); P0 = cf.GetPositions()[:, :2]; all_ = list(part or range(len(P0)))
    on = [i for i in all_ if i not in drop]; E = [b for b in rm.GetBonds() if {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= set(on)]
    if len(on) < 2 or not E: return 0, 0.0
    pairs = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in E]; ends = np.array(pairs)
    mid = P0[on].mean(0); med = float(np.median(np.linalg.norm(P0[ends[:, 0]] - P0[ends[:, 1]], axis=1))); P0 = (P0 - mid) / med
    het = lambda i: i in clab or rm.GetAtomWithIdx(i).GetSymbol() not in ("C", "H", "*")
    ring = [i for i in on if het(i) and rm.GetAtomWithIdx(i).IsInRing()]; out = [i for i in on if het(i) and i not in ring]
    exo = lambda c: any(het(z.GetIdx()) and not z.IsInRing() for z in rm.GetAtomWithIdx(c).GetNeighbors())
    ring = [i for i in ring if not all(exo(z.GetIdx()) for z in rm.GetAtomWithIdx(i).GetNeighbors())] or ring   # (thymine's N1 goes low, not N3)
    end = lambda i: het(i) and rm.GetAtomWithIdx(i).GetDegree() == 1
    dbl = [(i, j) if end(j) else (j, i) for b, (i, j) in zip(E, pairs) if b.GetBondType() == Chem.BondType.DOUBLE and end(i) != end(j)]
    wt = np.array([1.0 if rm.GetAtomWithIdx(i).GetSymbol() == "C" and rm.GetAtomWithIdx(i).GetDegree() == 2 else 1.6 for i, j in dbl])   # (an
    chain = lambda i: rm.GetAtomWithIdx(i).GetSymbol() == "C" and not rm.GetAtomWithIdx(i).IsInRing()   # aldehyde with its H not
    near = lambda i: [z for z in on if rm.GetBondBetweenAtoms(i, z)]; co = {i for i, _ in dbl}       # drawn ends a level chain)
    alpha = [any(chain(z) and z not in co and any(end(y) for y in near(z)) for z in near(i)) for i, _ in dbl]; wt += 0.2 * np.array(alpha, float)
    sec = [(i, j) for a, b in pairs for i, j in ((a, b), (b, a)) if end(j) and chain(i) and not co & set(near(i))
           and rm.GetAtomWithIdx(i).GetDegree() > 2 and not any(het(z) and z != j for z in on if rm.GetBondBetweenAtoms(i, z))]
    pep = [(m[1], m[5]) for m in rm.GetSubstructMatches(Chem.MolFromSmarts(_PEPTIDE[0]))   # (its straight residues)
           if m[1] in on and norm(P0[m[5]] - P0[m[1]]) > 2.3]
    cc = [i for b, (x, y) in zip(E, pairs) if b.GetBondType() == Chem.BondType.DOUBLE and not het(x) and not het(y) for i in (x, y)]
    sq = [k for k, (x, y) in enumerate(pairs) if any(rm.GetAtomWithIdx(z).GetDegree() == 4 and not rm.GetAtomWithIdx(z).IsInRing()
          and _is_tm(rm.GetAtomWithIdx(z).GetAtomicNum()) for z in (x, y))]
    acyl = [(i, z) for i, j in dbl for z in on if z != j and rm.GetBondBetweenAtoms(i, z) and rm.GetAtomWithIdx(i).GetSymbol() == "C"
            and rm.GetAtomWithIdx(z).GetSymbol() in ("O", "S", "F", "Cl", "Br", "I")]
    rgr = [i for i in on if rm.GetAtomWithIdx(i).GetSymbol() == "*" and i not in clab and rm.GetAtomWithIdx(i).GetDegree() == 1]   # (R, Ar)
    lin = np.linalg.svd(P0[on])[1][-1] < 0.05               # (every atom on one line)
    rs = [r for r in rm.GetRingInfo().AtomRings() if r[0] in all_]; five = bool(rs) and all(len(r) == 5 for r in rs)
    axis = [r for r in rs if len(ring) == 1 and ring[0] in r]
    fuse = [k for k, b in enumerate(E) if rm.GetRingInfo().NumBondRings(b.GetIdx()) > 1]   # (fusion bonds upright)
    rank = list(Chem.CanonicalRankAtoms(rm, breakTies=False)); sides = lambda r, i: [z for z in r if rm.GetBondBetweenAtoms(i, z)]
    even = len(axis) == 1 and not fuse and len({rank[z] for z in sides(axis[0], ring[0])}) == 1 and \
        all(rm.GetAtomWithIdx(z).GetDegree() > 2 for z in sides(axis[0], ring[0]))   # (nifedipine: the same groups on both sides)
    sug = _sugars(rm, rs, het)
    spiro = len(rs) == 2 and len(set(rs[0]) & set(rs[1])) == 1 and len(on) < 15   # (two spiro rings side by side, level)
    rb = [k for k, b in enumerate(E) if b.IsInRing()]; v0 = P0[ends[:, 1]] - P0[ends[:, 0]]
    base = np.degrees(np.arctan2(v0[:, 1], v0[:, 0])); C = []
    for mir in (1, -1):
        b0 = base if mir > 0 else 180 - base                # every turn that puts some bond on the 30 deg grid
        ts = {round(float((30 * k - b) % 360), 1) % 360 for b in b0 for k in range(12)}
        if aim and aim[0] in on and aim[1] in on: a0 = ang((P0[aim[1]] - P0[aim[0]]) * (mir, 1)); ts = {(aim[2] - a0) % 360}
        for t in sorted(ts):
            r = math.radians(t); P = P0 * (mir, 1) @ np.array([[math.cos(r), math.sin(r)], [-math.sin(r), math.cos(r)]])
            g = b0 + t; lev = 90 - np.abs(g % 180 - 90)     # (off level; off the 30/90/150 grid)
            grid = float(np.mean(lev)) if lin else float(np.mean(90 - lev[fuse])) if five and fuse else float(np.min(lev[rb])) if five else float(np.mean(np.abs(g % 60 - 30)))
            if spiro: grid = (lambda a: min(a % 180, 180 - a % 180))(ang(P[list(rs[1])].mean(0) - P[list(rs[0])].mean(0)))
            if sq: grid = float(np.mean(np.minimum(lev, 90 - lev)[sq]))
            w, h = np.ptp(P[on], axis=0); s = -4.0 * grid / 30
            if dbl and not lin:
                y = [unit(P[j] - P[i])[1] for i, j in dbl]; s += float(np.mean(wt * y)) + 0.3 * float(np.mean(np.abs(y)))
            if not rs or max(w, h) > 3.2: s += 0.5 * (w - h) / max(1.0, min(w, h))
            if out: s += 0.6 * (P[out, 0].mean() - P[on, 0].mean()) / max(w, 1.0) + 0.3 * (P[out, 1].mean() - P[on, 1].mean()) / max(h, 1.0)
            if sec: s += 0.6 * float(np.mean([unit(P[j] - P[i])[1] for i, j in sec]))
            if pep: s += 3.0 * float(np.mean([unit(P[c] - P[a])[0] for a, c in pep]))   # (a peptide: N to C)
            if cc: s += 0.1 * (P[cc, 0].mean() - P[on, 0].mean())
            if not rs: s -= 0.1 * (P[on, 1].mean() - (P[on, 1].max() + P[on, 1].min()) / 2) / max(h, 1.0)   # (iPr+, tBu+: point up)
            if acyl: s += 0.35 * float(np.mean([unit(P[z] - P[i])[0] for i, z in acyl]))
            if fuse: s += float(np.mean(0.8 * np.abs(np.sin(np.radians(g[fuse]))) + 0.6 * (lev[fuse] > 89)))
            if rgr and len(rgr) < len(on) - 1: s -= 0.4 * (P[rgr, 0].mean() - P[on, 0].mean()) / max(w, 1.0)
            if sug:                                         # a sugar: its ring O at the top, its anomeric carbon on the right
                s += float(np.mean([2.5 * unit(P[o] - P[r].mean(0))[1] + unit(P[c] - P[r].mean(0))[0] for o, c, r in sug]))
            if len(axis) == 1 == len(rs) or even:           # a pyridine, a dihydropyridine: upright, N down, where the
                x0 = P[list(axis[0]), 0].mean(); Q = P[on]; M = Q * (-1, 1) + (2 * x0, 0)   # two sides mirror each other
                k = float(np.mean(np.abs(M[:, None] - Q[None]).max(-1).min(1) < 0.2)); k = 1.0 if even else k; s += 1.5 * (k > 0.6 and abs(P[ring[0], 0] - x0) < 0.1) * k * -np.sign(P[ring[0], 1] - P[on, 1].mean())
            if ring and not sug: s -= 0.5 * (P[ring, 1].mean() - P[on, 1].mean()) / max(h, 1.0)
            C.append(((round(s, 2), tuple(np.round(P[on].ravel(), 1) + 0.0)), P))
    C.sort(key=lambda c: c[0], reverse=True); least = None  # the best; where a label then meets a bond or a label, the
    for k, P in [c for c in C[:8] if c[0][0] > C[0][0][0] - (1.5 if pep else 2.5)]:   # next best that has fewer such places, if it
        t = Chem.Mol(rm)                                    # stands about as well (a peptide stays level)
        for i, (x, y) in enumerate(P * med): t.GetConformer().SetAtomPosition(i, (float(x), float(y), 0.0))
        n = quality(t)[1] if quality else 0
        if least is None or n < least: least = n; best = P; got = k[0]
        if not n: break
    for i in all_: cf.SetAtomPosition(i, (*(float(v) for v in best[i] * med + mid), 0.0))
    return least, got
_PEPTIDE = "[OX2,N,#6]-[CX3](=O)-[NX3]-[CX4]-[CX3](=O)-[N,O]", "[N]-[CX4]-[CX3](=O)-[NX3]-[CX4]-[CX3]=O"   # (N to C)
def _straight_chains(rm, stay=None):
    """A peptide's backbone zigzags straight on, its side chains off it, where the layout had taken a long side chain for
    the main one. A phosphate's chain runs straight on through its P, the =O and OH above and below it, and zigzags at the
    oxygens between (ATP, a diphosphate), where the layout had turned it off at a right angle or curled it up. With
    `stay`, the atoms that keep their places, a glycoside's sugars instead: each stands with its ring O up."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    ps = [A.GetIdx() for A in rm.GetAtoms() if A.GetSymbol() == "P" and A.GetDegree() == 4 and not A.IsInRing()
          and any(b.GetOtherAtom(A).GetSymbol() == "O" and b.GetBondTypeAsDouble() == 2 for b in A.GetBonds())]
    cf = rm.GetConformer(); every = set(range(rm.GetNumAtoms())); pos = lambda: cf.GetPositions()[:, :2]
    nbr = lambda i: [n.GetIdx() for n in rm.GetAtomWithIdx(i).GetNeighbors()]
    side = lambda i, n: sorted(_members(rm, n, every - {i}))   # (what hangs on atom i through its neighbour n)
    def put(Q):
        for i, (x, y) in enumerate(Q): cf.SetAtomPosition(i, Point3D(float(x), float(y), 0.0))
    pep = [[i for i in m if rm.GetAtomWithIdx(i).GetDegree() > 1 or i in (m[0], m[-1]) and rm.GetAtomWithIdx(i).GetSymbol() != "O"]
           for q in _PEPTIDE for m in rm.GetSubstructMatches(Chem.MolFromSmarts(q))]
    sug = _sugars(rm, rm.GetRingInfo().AtomRings(), lambda i: rm.GetAtomWithIdx(i).GetSymbol() not in ("C", "H", "*")) if stay is not None else []
    if not (sug if stay is not None else ps or pep): return
    L0 = float(np.median([norm(pos()[b.GetBeginAtomIdx()] - pos()[b.GetEndAtomIdx()]) for b in rm.GetBonds()]))
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds()]; bonded = {frozenset(e) for e in E}
    nh = [A.GetIdx() for A in rm.GetAtoms() if A.GetSymbol() == "N" and A.GetDegree() == 2 and A.GetTotalNumHs() and not A.IsInRing()]
    def bad():                                              # bonds that cross, atoms that meet (or an NH's stacked H)
        P = pos(); D = np.linalg.norm(P[:, None] - P[None], axis=-1); near = np.argwhere(np.triu(D < 1.1 * L0, 1))
        return sum(_seg_x(P[i], P[j], P[k], P[l]) for (i, j), (k, l) in itertools.combinations(E, 2) if not {i, j} & {k, l}) + \
            sum(int((np.linalg.norm(P - (P[i] - 0.8 * L0 * unit(sum(unit(P[j] - P[i]) for j in nbr(i)))), axis=1) < 0.7 * L0).sum()) for i in nh) + \
            sum(frozenset(map(int, x)) not in bonded and not set(ps) & set(nbr(int(x[0]))) & set(nbr(int(x[1]))) for x in near)
    def turned(i, j, a=None):                               # the smaller side of the bond i-j (or a's), turned over about it
        a, b = (a, i + j - a) if a is not None else sorted((i, j), key=lambda n: (len(side(i + j - n, n)), n)); P = pos(); e = unit(P[a] - P[b]); S = side(b, a)
        v = P[S] - P[b]; P[S] = P[b] + 2 * (v @ e)[:, None] * e - v; return P
    for o, c, ring in sug if len(rm.GetRingInfo().AtomRings()) > 1 else ():
        for g in nbr(c):                                    # (through its glycosidic O, or on the aglycone's side of that)
            if g in ring or len(nbr(g)) != 2 or rm.GetAtomWithIdx(g).IsInRing() or stay & set(side(g, c)): continue
            up = lambda: unit(pos()[o] - pos()[ring].mean(0))[1]; P0, q0, u0 = pos(), bad(), up(); best = P0; x = next(n for n in nbr(g) if n != c)
            for way in (((g, c, c),), ((x, g, g),), ((g, c, c), (x, g, g))):
                put(P0)
                for t in way: put(turned(*t))
                if bad() <= q0 and up() > u0 + 0.4: best, u0 = pos(), up()
            put(best)
    if stay is not None: return
    for a, b, c, d in sorted({q for m in pep for q in zip(m, m[1:], m[2:], m[3:])}):
        P = pos(); q0 = bad(); x, u, v = P[c] - P[b], P[a] - P[b], P[d] - P[b]
        if rm.GetBondBetweenAtoms(b, c).IsInRing() or (x[0] * u[1] - x[1] * u[0]) * (x[0] * v[1] - x[1] * v[0]) <= 0: continue
        put(turned(b, c)); R = pos()                        # (a phenylalanine's ring then turned away from the next C=O)
        for x, y in [(x, y) for x in (b, c) for y in nbr(x) if y not in (a, b, c, d) and len(nbr(y)) > 1 and not rm.GetBondBetweenAtoms(x, y).IsInRing()]:
            if bad() > q0: put(turned(x, y))
            if bad() > q0: put(R)
        if bad() > q0: put(P)
    for p in ps:
        nb = nbr(p); run = [n for n in nb if rm.GetAtomWithIdx(n).GetDegree() > 1]
        for i in [p] + [n for n in run if len(nbr(n)) == 2]:   # (its bonds one length)
            for n in nbr(i):
                P = pos(); v = P[n] - P[i]
                if not rm.GetBondBetweenAtoms(i, n).IsInRing() and abs(norm(v) / L0 - 1) > 0.02: P[side(i, n)] += unit(v) * (L0 - norm(v)); put(P)
        if len(run) != 2: continue
        P = pos(); an = {n: ang(P[n] - P[p]) for n in nb}; q0 = bad(); far = min(run, key=lambda n: len(side(p, n)))
        near = run[run[0] == far]; t = next((n for n in nb if n not in run and abs(abs(adiff(an[n], an[near])) - 180) < 15), None)
        if t is None: continue                              # (straight already)
        Q = P.copy(); S = side(p, far); d = adiff(an[t], an[far])
        Q[S] = [P[p] + rotv(x - P[p], d) for x in P[S]]; Q[t] = P[p] + rotv(P[t] - P[p], -d); put(Q)
        if bad() > q0: put(P)
    link = sorted({o for p in ps for o in nbr(p) if len(nbr(o)) == 2 and not rm.GetAtomWithIdx(o).IsInRing()})
    if not any(sum(n in ps for n in nbr(o)) > 1 for o in link): return
    def span(o):                                            # (how far the phosphate chain through o reaches)
        S = {o}
        for _ in link: S |= {x for p in ps for x in nbr(p) + [p] if S & set(nbr(p) + [p])}
        if any(o in c[:2] for c in runs): S = every          # (ATP's first: out from the sugar)
        S |= {n for x in S if x in link for n in nbr(x)}; P = pos(); return max(norm(P[a] - P[b]) for a, b in itertools.combinations(sorted(S), 2)) / L0
    def runs():                                             # a chain that ends in PO3, from the carbon it hangs on:
        for o in link:                                      # C, O, P, O, P ...
            r = [n for n in nbr(o) if n not in ps]; c = r + [o]
            while len(r) == 1 and (n := next((n for n in nbr(c[-1]) if n not in c and (n in ps or n in link)), None)) is not None: c.append(n)
            if len(c) > 4 and c[-1] in ps: yield c
    runs = list(runs())
    def zigzag(P):                                          # straight through each P, 120 deg at each O, the =O and OH square to
        for c in runs:                                      # the chain: square to its own bonds, two neighbours' would meet
            d = [P[c[1]] - P[c[0]], P[c[2]] - P[c[1]]]; d = [unit(x) for x in d]; a = unit(d[0] + d[1]); a = ang(a)
            for k in range(3, len(c)): P[c[k]] = P[c[k - 1]] + L0 * d[(k // 2) % 2]
            for k in range(2, len(c), 2):
                e = [n for n in nbr(c[k]) if n not in c]; y = {n: ang(P[n] - P[c[k]]) for n in e}; u = d[(k // 2) % 2]
                if len(e) == 3: end = max(e, key=lambda n: (rm.GetBondBetweenAtoms(c[k], n).GetBondType() == Chem.BondType.DOUBLE, n)); e.remove(end); P[end] = P[c[k]] + L0 * u
                up = max(e, key=lambda n: (rm.GetBondBetweenAtoms(c[k], n).GetBondType() == Chem.BondType.DOUBLE, n))
                for n in e: q = math.radians(a + (90 if n == up else -90) * math.copysign(1, math.cos(math.radians(a)))); P[n] = P[c[k]] + L0 * np.array([math.cos(q), math.sin(q)])
        return P
    P = pos(); q0 = bad(); put(zigzag(P.copy()))
    if bad() > q0: put(P)
    turn = link + [c[0] for c in runs if len(nbr(c[0])) == 2 and not rm.GetAtomWithIdx(c[0]).IsInRing()]
    for o in turn * 2:                                      # each oxygen of a diphosphate, triphosphate: the smaller side
        a, b = sorted(nbr(o), key=lambda n: len(side(o, n))); P = pos(); q0, w0 = bad(), span(o); S = side(o, a)   # turned to
        e = unit(P[o] - P[b]); Q = P.copy(); v = P[S] - P[o]; Q[S] = P[o] + 2 * (v @ e)[:, None] * e - v; put(zigzag(Q))   # the
        if (bad(), -span(o)) >= (q0, -w0 - 0.3): put(P)     # zigzag's other side, where that opens the chain
def _square_metals(rm):
    """A transition metal with four bonds in no ring (cisplatin, PdCl2(PPh3)2, AuCl4-) drawn square, its bonds 90 deg
    apart as textbooks draw it, not as a carbon's sawhorse: cis or trans as an @SP1-3 tag in the SMILES says (U, 4, Z),
    else in the order the layout had; the rest is laid out round it."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Geometry import Point2D
    ri = rm.GetRingInfo(); cf = rm.GetConformer(); pins = {}
    P = np.array([[cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y] for i in range(rm.GetNumAtoms())])
    for A in rm.GetAtoms():
        z, i = A.GetAtomicNum(), A.GetIdx()
        if not _is_tm(z) or A.GetDegree() != 4 or \
                any(ri.NumBondRings(b.GetIdx()) for b in A.GetBonds()): continue
        nb = [b.GetOtherAtomIdx(i) for b in A.GetBonds()]
        seen = set()                                       # (a chelate, its ring closed by dative bonds RDKit's ring
        for j in nb:                                       # perception leaves out: Cu(acac)2, left to the layout)
            todo, got = [j], {j}
            while todo:
                for x in rm.GetAtomWithIdx(todo.pop()).GetNeighbors():
                    if x.GetIdx() != i and x.GetIdx() not in got: got.add(x.GetIdx()); todo.append(x.GetIdx())
            if got & seen: break
            seen |= got
        else: seen = None
        if seen is not None: continue
        if A.GetChiralTag() == Chem.ChiralType.CHI_SQUAREPLANAR and A.HasProp("_chiralPermutation"):
            k = {1: (0, 1, 2, 3), 2: (0, 2, 1, 3), 3: (0, 1, 3, 2)}.get(A.GetUnsignedProp("_chiralPermutation"), (0, 1, 2, 3))
            nb = [nb[x] for x in k]                        # (round the square: U is 0-1-2-3, 4 is 0-2-1-3, Z is 0-1-3-2)
        else: nb.sort(key=lambda j: ang(P[j] - P[i]) % 360)
        th = [ang(P[j] - P[i]) for j in nb]
        if max(abs(adiff(th[(k + 1) % 4], th[k] + 90.0)) for k in range(4)) < 5: continue   # (square already)
        t0 = 90.0 * round(th[0] / 90.0); L = 1.5                    # (RDKit's bond length)
        pins[i] = P[i]
        for k, j in enumerate(nb): pins[j] = P[i] + dirv(t0 + 90.0 * k) * L
    if not pins: return
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds()]
    def crossed(m):
        Q = m.GetConformer().GetPositions()[:, :2]
        return sum(_seg_x(Q[i], Q[j], Q[k], Q[l]) for (i, j), (k, l) in itertools.combinations(E, 2) if not {i, j} & {k, l})
    alt = Chem.Mol(rm); rdDepictor.SetPreferCoordGen(False)   # (coordMap is honoured by RDKit's own depiction)
    try: rdDepictor.Compute2DCoords(alt, coordMap={i: Point2D(float(x), float(y)) for i, (x, y) in pins.items()})
    finally: rdDepictor.SetPreferCoordGen(True)
    if crossed(alt) <= crossed(rm): rm.RemoveAllConformers(); rm.AddConformer(alt.GetConformer(), assignId=True)
                                                            # (bulky ligands it tangles, Wilkinson's PPh3s, keep the layout)

def _bridged_systems(rm, maxring=8):
    """Atom index sets of the bridged or caged ring systems (rings of up to maxring atoms, two of them sharing three or
    more atoms, or an atom in three rings of a system: norbornane, adamantane, cubane, morphinan, a taxane core)."""
    rings = [set(r) for r in rm.GetRingInfo().AtomRings() if len(r) <= maxring]; n = len(rings)
    adj = {i: set() for i in range(n)}; br = set()
    for i, j in itertools.combinations(range(n), 2):
        k = len(rings[i] & rings[j])
        if k >= 2: adj[i].add(j); adj[j].add(i)
        if k >= 3: br |= {i, j}
    seen, out = set(), []
    for i in range(n):
        if i in seen: continue
        st, comp = [i], set()
        while st:
            x = st.pop()
            if x not in comp: comp.add(x); st += list(adj[x] - comp)
        seen |= comp; atoms = set().union(*(rings[c] for c in comp))
        if comp & br or (len(comp) >= 3 and any(sum(a in rings[c] for c in comp) >= 3 for a in atoms)): out.append(atoms)
    return out
def _depth(rm, P, seed=0xC0DE):
    """Depth of each atom of a 2D layout P (RDKit indices): a 3D conformer (same stereo) turned to fit the drawing
    best, by a proper rotation, so its z says which of two crossing bonds is in front. None if it cannot be embedded."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem
    quiet = rdBase.BlockLogs()                              # (a dummy atom, R, has no force-field type: no warnings)
    try:
        rw = Chem.RWMol(rm)                                 # a dummy atom (R, NBz written as one label) embeds as carbon
        for A in rw.GetAtoms():
            if A.GetAtomicNum() == 0: A.SetAtomicNum(6); A.SetIsotope(0); A.SetNoImplicit(False)
        for B in rw.GetBonds():                             # (a mark drawn from its bond's end atom reads to RDKit's
            if B.GetBeginAtom().GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED: B.SetBondDir(Chem.BondDir.NONE)
        mh = rw.GetMol(); Chem.SanitizeMol(mh)              # embedding as one on a non-centre: buprenorphine's C5 mark
                                                            # on C5-O, from the O, left it no conformer at all)
        mh0 = mh; mh = Chem.AddHs(mh); ps = AllChem.ETKDGv3(); ps.randomSeed = seed
        if AllChem.EmbedMolecule(mh, ps) < 0:               # (a cage's trigonal carbon, the 1-adamantyl cation's C+,
            rw = Chem.RWMol(mh0)                            # embeds as no planar centre can: its shape, as a CH, will do)
            for A in rw.GetAtoms():
                if A.GetSymbol() == "C" and (A.GetFormalCharge() or A.GetNumRadicalElectrons()):
                    A.SetFormalCharge(0); A.SetNumRadicalElectrons(0); A.SetNoImplicit(False)
            mh = rw.GetMol(); Chem.SanitizeMol(mh); mh = Chem.AddHs(mh)
            if AllChem.EmbedMolecule(mh, ps) < 0: return None
        AllChem.MMFFOptimizeMolecule(mh, maxIters=500)
    except Exception: return None
    n = rm.GetNumAtoms(); X = mh.GetConformer().GetPositions()[:n]; Y = np.column_stack([P[:n], np.zeros(n)])
    X = X - X.mean(0); Y = Y - Y.mean(0)
    U, S_, Vt = np.linalg.svd(X.T @ Y); d = np.sign(np.linalg.det(Vt.T @ U.T)) or 1.0
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T; Z = (X @ R.T)[:, 2]
    k = float(np.sqrt((Y[:, :2] ** 2).sum() / max((X ** 2).sum(), 1e-9)))     # into the drawing's units
    return Z * k
def _linear_centres(m):
    """Mark each unlabelled carbon between two collinear double bonds (allene, ketene, CO2, isocyanate, DCC) to be drawn
    as C: the two double bonds would otherwise run into one long line, and N=C=N would read N=N."""
    inc = {}
    for b in m.bonds:
        inc.setdefault(b.a.uid, []).append(b); inc.setdefault(b.b.uid, []).append(b)
    for a in m.atoms:
        a._lin = False; bs = inc.get(a.uid, [])
        if a.label not in ("C", "") or a.hidden or len(bs) != 2: continue
        if all(b.order == 2 and b.style not in ("dash", "dot") for b in bs):
            u, v = (unit((b.b if b.a is a else b.a).xy - a.xy) for b in bs)
            a._lin = bool(float(u @ v) < -0.97)                # within 14 deg of straight
def _label_room(m, a):
    """Rough box (BU) a label takes around its atom: about 0.45 BU a letter (subscript digits less), 0.62 BU tall, the
    first letter on the atom and the rest running away from its bond."""
    if not a.drawn or a.hidden: return None
    s = re.sub(r"[^A-Za-z0-9+−-]", "", a.label or ""); n = sum(0.3 if ch.isdigit() else 0.45 for ch in s)
    nb = [x for x in m.nbrs(a) if not x.hidden]
    sx = sum(unit(x.xy - a.xy)[0] for x in nb); sy = sum(unit(x.xy - a.xy)[1] for x in nb)   # the drawing's own rule
    ld = getattr(a, "ldir", None)                             # (Scene._ldir): written leftwards when the bonds come from
    if ld is None and len(nb) > 1 and abs(sx) <= 0.3 and abs(sy) > 0.5: ld = "down" if sy > 0.5 else "up"   # the right,
    if ld in ("up", "down"):                                  # the rest stacked over or under the atom between two bonds
        hw = max(0.23, (n - 0.45) / 2); up = ld == "up"       # (the H of an NH in a zigzag)
        return (a.xy[0] - hw, a.xy[1] - 0.31 - (0 if up else 0.62), a.xy[0] + hw, a.xy[1] + 0.31 + (0.62 if up else 0))
    left = (ld or ("left" if sx > 0.3 else "right" if sx < -0.3 else
            ("left" if getattr(a, "_typed_left", False) else "right"))) == "left"
    x0, x1 = (a.xy[0] - n + 0.22, a.xy[0] + 0.23) if left else (a.xy[0] - 0.23, a.xy[0] + n - 0.22)
    return (x0, a.xy[1] - 0.31, x1, a.xy[1] + 0.31)
def _relieve_labels(m, turn=True):
    """Swing a terminal labelled group (OH, OMe, OAc ...) about its atom, by as little as clears it, where its label
    would land on another label or on a bond (a layout that is fine as a skeleton can still put HO onto OMe). turn=False
    (a drawing pinned or like= another) leaves the branch that a label still sits on as it is."""
    def boxes_hit(b1, b2, pad=0.1):
        return not (b1[2] + pad < b2[0] or b2[2] + pad < b1[0] or b1[3] + pad < b2[1] or b2[3] + pad < b1[1])
    def seg_hit(bx, p, q):
        return seg_box_gap(p, q, bx) < 0.06
    def clashes(a, labels=True):
        bx = _label_room(m, a)
        if bx is None: return 0
        n = 0
        for x in m.atoms:
            if x is a or not labels: continue
            bx2 = _label_room(m, x)
            if bx2 is not None and boxes_hit(bx, bx2): n += 1
        for b in m.bonds:
            if a in (b.a, b.b): continue
            if seg_hit(bx, b.a.xy, b.b.xy): n += 1
        return n
    for a in m.atoms:
        nb = m.nbrs(a)
        if len(nb) != 1 or not a.drawn or not clashes(a): continue
        if abs(unit(nb[0].xy - a.xy)[0]) <= 0.5 and len(re.sub(r"[^A-Za-z]", "", a.label or "")) > 1:
            k0 = clashes(a); a.ldir = "right" if _label_room(m, a)[0] < a.xy[0] - 0.3 else "left"; a._lauto = True  # an upright bond
            if clashes(a) < k0:                               # leaves the text free to run either way: the other way
                if not clashes(a): continue                   # (MeO for OMe) may clear it
            else: a.ldir = None
        c = nb[0]; r = norm(a.xy - c.xy); t0 = ang(a.xy - c.xy); others = [ang(x.xy - c.xy) for x in m.nbrs(c) if x is not a]
        if len(m.nbrs(c)) == 2:                               # a chain centre keeps its 120 deg: the group may only go to
            g_ = [x for x in m.nbrs(c) if x is not a][0]      # the zigzag's other side (mirrored in the centre's other bond)
            if getattr(m.find(c, g_), "_ez", None): continue  # (not across a double bond: that would turn its E/Z round)
            e = unit(c.xy - g_.xy); v = a.xy - g_.xy; old = a.xy.copy(); a.xy = g_.xy + 2 * (v @ e) * e - v
            if clashes(a): a.xy = old
            continue
        if len(m.nbrs(c)) == 3 and clashes(a, False) and not any(m.find(c, x).style in ("wedge", "hash") for x in m.nbrs(c)):
            for o in [x for x in m.nbrs(c) if x is not a and len(m.nbrs(x)) == 1]:   # a label on a bond, at a trigonal
                k0 = clashes(a) + clashes(o)                                          # centre with another end atom (an
                a.xy, o.xy = o.xy.copy(), a.xy.copy()                                 # acid's C=O): the two trade places
                if clashes(a) + clashes(o) < k0 and not clashes(a, False): break      # where that clears it (kainic
                a.xy, o.xy = o.xy.copy(), a.xy.copy()                                 # acid's HO on its isopropenyl)
            continue
        if len(m.nbrs(c)) < 4: continue                       # only a four-bond centre (a cross) swings a group: at a
                                                              # trigonal centre any swing breaks its 120 deg (and a ring
                                                              # atom's lone substituent keeps its bisector)
        if c.drawn and all(min(abs(adiff(t0, o)), abs(abs(adiff(t0, o)) - 180)) < 1 or abs(abs(adiff(t0, o)) - 90) < 1 for o in others): continue
                                                              # (a square metal stays square: Me-Pd(PH2)2-Ph)
        best = None; mk = lambda x: m.find(c, x).style in ("wedge", "hash") and m.find(c, x).a is c
        st = others if mk(a) else [ang(x.xy - c.xy) for x in m.nbrs(c) if x is not a and mk(x)]   # (nor onto a line with
        for d in (15, -15, 30, -30, 45, -45, 60, -60):                                            # a mark: _open_marks)
            t = t0 + d
            if others and min(abs(adiff(t, o)) for o in others) < 55 or any(abs(adiff(t, o)) > 164 for o in st): continue
            old = a.xy.copy(); a.xy = c.xy + dirv(t) * r
            k = clashes(a); a.xy = old
            if k == 0: best = t; break
        if best is not None: a.xy = c.xy + dirv(best) * r
    near = lambda a: [b for b in m.bonds if a not in (b.a, b.b) and seg_box_gap(b.a.xy, b.b.xy, _label_room(m, a)) < 0.25]
    for a in (m.atoms if turn else ()):                       # a terminal label still on a bond, or within check()'s
        if len(m.nbrs(a)) != 1 or not a.drawn or _label_room(m, a) is None or not (hit := near(a)): continue   # white of
        done = False                                          # one (pregabalin's isobutyl methyl under its H2N): that
        for y in [x for x in m.atoms if len(m.nbrs(x)) == 2 and x is not a]:   # bond's branch mirrored at an open-chain
            for g in m.nbrs(y):
                z = [x for x in m.nbrs(y) if x is not g][0]; S = {z}; todo = [z]
                while todo:
                    for x in m.nbrs(todo.pop()):
                        if x is not y and x not in S: S.add(x); todo.append(x)
                gy = m.find(g, y)                             # centre onto its zigzag's other side (not in a ring, not
                if g in S or a in S or len(S) > len(m.atoms) / 3 or gy.order != 1 or getattr(gy, "_ez", None) or \
                        not any(b.a in S | {y} and b.b in S | {y} for b in hit) or \
                        any(b.style in ("wedge", "hash") for b in m.bonds if b.a in S or b.b in S): continue   # the label's
                lab = [x for x in S if x.label and x.label != "C"] + [a]; k0 = sum(clashes(x) for x in lab)   # own side,
                e = unit(y.xy - g.xy); old = {x: x.xy.copy() for x in S}   # no wedge or hash in it, not across a double
                for x in S: v = x.xy - g.xy; x.xy = g.xy + 2 * (v @ e) * e - v
                E = [(b.a, b.b) for b in m.bonds]            # bond), where that clears it and crowds or crosses nothing
                if near(a) or sum(clashes(x) for x in lab) > k0 or any(norm(x.xy - w.xy) < 0.6 for x in S for w in m.atoms
                        if w not in S and w is not y) or any(_seg_x(p.xy, q.xy, r.xy, s.xy) for p, q in E for r, s in E
                        if (p in S or q in S) and not (r in S or s in S) and not {p, q} & {r, s}):
                    for x in S: x.xy = old[x]
                else: done = True; break
            if done: break
# Curated skeleton layouts, for ring systems RDKit draws badly or not the way chemists do: a core SMILES (matched by
# element, * by any, any bond orders) and its atoms' positions in BU (y up), laid out as textbooks draw that skeleton.
# from_smiles() lays a molecule that contains one out on it, the rest round it; xy= and like= take precedence.
TEMPLATES = {
    "penam": ("S1CCN2C1CC2=O",                                    # beta-lactam square upright, S on top, C=O down-left
              "0.95,1.31 1.54,0.5 0.95,-0.31 0,0 0,1 -1,1 -1,0 -1.71,-0.71"),
    # -- orvinols -- (buprenorphine, etorphine: matched before the 14-hydroxymorphinans and the epoxymorphinan)
    "orvinol": ("N1CCC23C4(CC6)C1CC5=C2C(=CC=C5)OC3C6(O)C(C(O)(*)*)C4",   # buprenorphine, etorphine, diprenorphine
                "2.10,-0.05 2.45,-1.30 0.45,-1.60 0.00,-1.00 0.87,-0.50 1.20,-1.02 1.20,-1.98 0.87,0.50 0.00,1.00 "
                "-0.87,0.50 -0.87,-0.50 -1.73,-1.00 -2.60,-0.50 -2.60,0.50 -1.73,1.00 -1.12,-1.95 0.00,-2.00 0.87,-2.50 "
                "0.61,-3.47 1.73,-2.00 2.60,-2.50 3.47,-2.00 3.31,-3.21 2.10,-3.37 1.73,-1.00"),
    "orvinol_k": ("N1CCC23C4(CC6)C1CC5=C2C(=CC=C5)OC3C6(O)C(C(O)*)C4",   # thevinone (a C7 ketone or ester): the same
                  "2.10,-0.05 2.45,-1.30 0.45,-1.60 0.00,-1.00 0.87,-0.50 1.20,-1.02 1.20,-1.98 0.87,0.50 0.00,1.00 "
                  "-0.87,0.50 -0.87,-0.50 -1.73,-1.00 -2.60,-0.50 -2.60,0.50 -1.73,1.00 -1.12,-1.95 0.00,-2.00 0.87,-2.50 "
                  "0.87,-3.50 1.73,-2.00 2.60,-2.50 3.47,-2.00 3.47,-3.00 1.73,-1.00"),
    "orvinol_b": ("N1CCC23C4(CC6)C1CC5=C2C(=CC=C5)OC3C6(O)CC4",   # any other 6-O-6,14-bridged epoxymorphinan (no
                  "2.10,-0.05 2.45,-1.30 0.45,-1.60 0.00,-1.00 0.87,-0.50 1.20,-1.02 1.20,-1.98 0.87,0.50 0.00,1.00 "
                  "-0.87,0.50 -0.87,-0.50 -1.73,-1.00 -2.60,-0.50 -2.60,0.50 -1.73,1.00 -1.12,-1.95 0.00,-2.00 0.87,-2.50 "
                  "0.87,-3.50 1.73,-2.00 1.73,-1.00"),   # C-O group on C7: a 7-nitrile, a 7-H)
    # (N, C16, C15, C13, C14, C19, C18, C9-C12, C4-C1, O, C5, C6, 6-O, C7, C20, its O, larger and smaller group, C8): the
    # epoxymorphinan's A/B/C and ether, its N; the 6,14-bridge (C19-C18) behind ring C on short perspective bonds, right
    # of the C14-C6 axis, its marks hashes; C15 inside ring C on the left, so the N-bridge's C15-C16 crosses in front of
    # the bridge and C7-C8 at their middles; the C7 side chain down right, its O up right, its larger group (tBu, nPr)
    # down right and its Me down left, clear of the N-bridge and of the 6-OMe (straight down as thebaine's, leaning a
    # little left in "orvinol" so the Me's bond clears an OMe label)
    # -- 14-hydroxymorphinans -- (matched before the epoxymorphinan)
    "hydroxymorphinan": ("N1CCC23C4(O)C1CC5=C2C(=CC=C5)OC3CC=C4",   # oxycodone, naloxone...: the epoxymorphinan's A/B/C
                         "2.70,0.85 2.95,-0.85 1.30,-1.60 0.00,-1.00 0.87,-0.50 1.73,0.00 0.87,0.50 0.00,1.00 -0.87,0.50 "
                         "-0.87,-0.50 -1.73,-1.00 -2.60,-0.50 -2.60,0.50 -1.73,1.00 -1.12,-1.95 0.00,-2.00 0.87,-2.50 "
                         "1.73,-2.00 1.73,-1.00"),   # and ether, the 14-O out to the right between C9 and C8 and the
                                                    # N-bridge wider round it (N up right, its group clear above the OH)
    "hydroxymorphinan_b": ("N1CCC23C4(O)C1CC5=C2C=CC=C5.C3CCC4",   # butorphanol (no 4,5-ether): the morphinan's rings,
                           "2.70,0.85 2.95,-0.85 1.30,-1.60 0.00,-1.00 0.87,-0.50 1.73,0.00 0.87,0.50 0.00,1.00 "   # the
                           "-0.87,0.50 -0.87,-0.50 -1.73,-1.00 -2.60,-0.50 -2.60,0.50 -1.73,1.00 0.00,-2.00 0.87,-2.50 "
                           "1.73,-2.00 1.73,-1.00"),   # 14-O and N-bridge as above
    "epoxymorphinan": ("N1CCC23C4C1CC5=C2C(=CC=C5)OC3CC=C4",   # morphine, codeine...: A/B/C flat, the 4,5-ether and the
                       "2.10,-0.05 2.30,-1.40 1.00,-1.42 0.00,-1.00 0.87,-0.50 0.87,0.50 0.00,1.00 -0.87,0.50 -0.87,-0.50 "
                       "-1.73,-1.00 -2.60,-0.50 -2.60,0.50 -1.73,1.00 -1.12,-1.95 0.00,-2.00 0.87,-2.50 1.73,-2.00 1.73,-1.00"),
    "morphinan": ("N1CCC23C4C1CC5=C2C=CC=C5.C3CCC4",               # N-bridge in perspective over ring C (free bonds)
                  "2.10,-0.05 2.30,-1.40 1.00,-1.42 0.00,-1.00 0.87,-0.50 0.87,0.50 0.00,1.00 -0.87,0.50 -0.87,-0.50 "
                  "-1.73,-1.00 -2.60,-0.50 -2.60,0.50 -1.73,1.00 0.00,-2.00 0.87,-2.50 1.73,-2.00 1.73,-1.00"),
    "strychnos": ("C1CN2CC3=CCOC4CC(=O)N5C6C4C3CC2C61C7=CC=CC=C75",   # strychnine's ring system, flat, as Woodward drew it
                  "-1.22,1.48 -0.61,2.27 0.37,2.10 1.36,1.89 2.14,1.25 3.08,0.92 3.09,-0.08 2.47,-0.87 1.49,-1.07 0.97,-1.92 "
                  "-0.03,-1.87 -0.55,-2.73 -0.53,-1.01 -0.08,-0.12 0.91,-0.26 1.71,0.35 0.95,0.98 -0.02,1.18 -0.81,0.57 -1.71,0.12 "
                  "-2.63,0.50 -3.38,-0.16 -3.20,-1.15 -2.27,-1.52 -1.52,-0.86"),
    "bornane": ("CC12CCC(C1(C)C)CC2",              # camphor, borneol: the norbornane in perspective, C1 left, C7 on top
                "-1.00,0.00 0.00,0.00 0.72,0.25 1.38,0.25 2.10,0.00 1.05,1.15 0.55,2.02 1.55,2.02 1.55,-0.85 0.55,-0.85"),
                                                    # (its gem-dimethyl a V, the C2-C3 bridge in front, C5-C6 behind)
    "azabicycloheptane": ("C12CCC(N1)CC2",          # a 7-azanorbornane (epibatidine): the bornane's perspective, its
                          "0.00,0.00 0.72,0.25 1.38,0.25 2.10,0.00 1.05,1.15 1.55,-0.85 0.55,-0.85"),   # NH on top,
                                                    # clear of the ring bonds (RDKit's drew it inside the hexagon)
    "norbornane5": ("C12CCC(C1)C3C2***3",           # an endo or exo Diels-Alder adduct of cyclopentadiene: the bornane's
                    "0.00,0.00 0.72,0.25 1.38,0.25 2.10,0.00 1.05,1.15 1.55,-0.85 0.55,-0.85 0.24,-1.80 1.05,-2.39 1.86,-1.80"),
                                                    # perspective, the five- or six-ring fused at C5-C6 below it
    "norbornane6": ("C12CCC(C1)C3C2****3",
                    "0.00,0.00 0.72,0.25 1.38,0.25 2.10,0.00 1.05,1.15 1.55,-0.85 0.55,-0.85 0.05,-1.72 0.55,-2.58 1.55,-2.58 "
                    "2.05,-1.72"),
    "lupane": ("*1****2***3*(*12)***4*3***5*4***5",  # betulin, betulinic acid, lupeol, hopanes: the oleanane's stair with
               "0,1 -0.866,0.5 -0.866,-0.5 0,-1 0.866,-0.5 1.732,-1 2.598,-0.5 2.598,0.5 1.732,1 0.866,0.5 1.732,2 "   # ring
               "2.598,2.5 3.464,2 3.464,1 4.33,0.5 5.196,1 5.196,2 4.33,2.5 4.538,3.478 5.532,3.583 5.939,2.669"),   # E a
                                                    # pentagon on C17-C18 (matched before the gonane, which would take
                                                    # rings B-E and draw ring A hanging off, the face upside down)
    "gonane": ("*1****2***3*(*12)***4*3***4",       # steroids (aza, oxa too), C1-C17 in order: ring A lower left, C5-C10
               "0,1 -0.866,0.5 -0.866,-0.5 0,-1 0.866,-0.5 1.732,-1 2.598,-0.5 2.598,0.5 1.732,1 0.866,0.5 "   # and C13-C14
               "1.732,2 2.598,2.5 3.464,2 3.464,1 4.415,0.691 5.003,1.5 4.415,2.309"),   # upright: C18/C19 stand straight up
    "oleanane": ("*1****2***3*(*12)***4*3***5*4****5",  # oleanolic, ursolic acid: the gonane's A-C and two more six-rings,
                 "0,1 -0.866,0.5 -0.866,-0.5 0,-1 0.866,-0.5 1.732,-1 2.598,-0.5 2.598,0.5 1.732,1 0.866,0.5 1.732,2 "   # a
                 "2.598,2.5 3.464,2 3.464,1 4.33,0.5 5.196,1 5.196,2 4.33,2.5 4.33,3.5 5.196,4 6.062,3.5 6.062,2.5"),   # stair
    # -- taxanes --
    "baccatin": ("C12%11C%12C3C49C5CCC3%13CCC6C7CC1.C26(C)C.C7.C4O5.O9%10.O%11.O%12.C%10.C%13",   # paclitaxel, docetaxel,
                 "-0.5,-0.866 0.7,-1.7 1.951,-0.95 2.658,-1.657 3.624,-1.398 3.883,-0.432 3.176,0.275 2.21,0.016 "   # baccatin
                 "1.8,1.3 0.55,1.72 -0.5,0.866 -1.5,0.866 -2,0 -1.5,-0.866 0,0 0.866,0.5 0.866,-0.5 -2,1.732 "        # III (C1-
                 "2.917,-2.623 3.883,-2.364 1.951,-2.364 -0.923,-1.772 0.358,-2.64 2.21,-3.33 2.689,0.894"),   # C18, C20,
    # the oxetane O, O4, O1, O2, the 4-acyl C, C19): ring A a hexagon on the left, C11=C12 on top and C15 its right-hand
    # corner; ring C on the right (turned 15 deg), the oxetane a square below it; ring B round C15 on longer
    # (perspective) bonds, so C15's methyls stand inside it (a wedge and a hash, as textbooks draw them) and HO, BzO and
    # AcO below it step down clear of one another
    "baccatin_1h": ("C12C%12C3C49C5CCC3%13CCC6C7CC1.C26(C)C.C7.C4O5.O9%10.O%12.C%10.C%13",   # the same with no 1-O
                    "-0.5,-0.866 0.7,-1.7 1.951,-0.95 2.658,-1.657 3.624,-1.398 3.883,-0.432 3.176,0.275 2.21,0.016 "   # (1-
                    "1.8,1.3 0.55,1.72 -0.5,0.866 -1.5,0.866 -2,0 -1.5,-0.866 0,0 0.866,0.5 0.866,-0.5 -2,1.732 "   # dehydroxy-
                    "2.917,-2.623 3.883,-2.364 1.951,-2.364 0.358,-2.64 2.21,-3.33 2.689,0.894"),   # baccatin VI: the 4-OAc
    "taxane": ("C12CC3CCCCC38CCC6C7CC1.C26(C)C.C7.C8",   # the same without the oxetane and O's (taxadiene)
               "-0.5,-0.866 0.7,-1.7 1.951,-0.95 2.658,-1.657 3.624,-1.398 3.883,-0.432 3.176,0.275 2.21,0.016 "
               "1.8,1.3 0.55,1.72 -0.5,0.866 -1.5,0.866 -2,0 -1.5,-0.866 0,0 0.866,0.5 0.866,-0.5 -2,1.732 2.689,0.894"),
    # -- tropanes --
    "scopine": ("CN1C2CCCC1C3OC23",                # scopolamine: the tropane's drawing, its 6,7-epoxide O inside under N8
                "0,2 0,1 -1,0 -0.866,-1 0,-1.5 0.866,-1 1,0 0.5,-0.45 0,0.15 -0.5,-0.45"),
    "tropane": ("CN1C2CCCC1CC2",                   # cocaine, atropine, tropinone (N-Me, N8, C1-C7): the piperidine
                "0,2 0,1 -1,0 -0.866,-1 0,-1.5 0.866,-1 1,0 0.5,-0.45 -0.5,-0.45"),   # ring the outline, C3 at the
    # bottom; the N-bridge in front on longer (perspective) bonds, N-Me straight up; the C6-C7 bridge behind it, inside
    # the ring, on short ones; the bridgeheads' marks on the N-bridge (wedged: the drawing turned over if they come out
    # hashed)
    "spirotropane": ("[N+]12(CCCC1)C3CCCC2CC3",   # trospium: the tropane's drawing, the spiro pyrrolidine standing on N8
                     "0,1 -0.809,1.588 -0.5,2.539 0.5,2.539 0.809,1.588 -1,0 -0.866,-1 0,-1.5 0.866,-1 1,0 0.5,-0.45 "
                     "-0.5,-0.45"),
    "nortropane": ("N1C2CCCC1CC2",                 # noratropine, nortropinone, norcocaine: the same without
                   "0,1 -1,0 -0.866,-1 0,-1.5 0.866,-1 1,0 0.5,-0.45 -0.5,-0.45"),   # the N-Me
    # -- cephems and carbapenems --
    "cephem": ("*1CCCN2C1CC2=O",                    # cefalexin, cefazolin, ceftriaxone (S1, C2-C4, N5, C6, C7, C8=O;
               "0.866,1.5 1.732,1 1.732,0 0.866,-0.5 0,0 0,1 -1,1 -1,0 -1.71,-0.71"),   # loracarbef's C1, latamoxef's O1)
    "carbapenem": ("*1CCN2C1CC2=O",                 # imipenem, meropenem (C1-C3, N4, C5, C6, C7=O; clavulanic acid's O1)
                   "0.95,1.31 1.54,0.5 0.95,-0.31 0,0 0,1 -1,1 -1,0 -1.71,-0.71"),
    # both in the penam's drawing, so the three classes read alike: the beta-lactam square upright, its C=O down-left,
    # atom 1 (a cephem's S) on top of the other ring; a cephem's six-ring a regular hexagon on the square's right-hand
    # edge, its 3-group leaving down-right and 4-CO2H straight down; a carbapenem's five-ring the penam's pentagon
    # -- ergolines --
    "ergoline": ("N1CC2CC3NCCCC3C4CCCC1C24",       # LSD, lysergic acid, ergotamine, pergolide (N1, C2-C16): flat, the
                 "-1.366,-1.931 -0.366,-1.931 0,-1 0.866,-0.5 0.866,0.5 1.732,1 1.732,2 0.866,2.5 0,2 0,1 -0.866,0.5 "
                 "-1.732,1 -2.598,0.5 -2.598,-0.5 -1.732,-1 -0.866,-0.5"),   # benzene ring on the left, the pyrrole below
    # between it and ring C (NH at the bottom), ring D up on the right with N6 its lower right-hand corner and C8 its top,
    # so the C8 group stands straight up; regular hexagons, the pyrrole an equilateral pentagon (120 deg at C16)
    # -- pinanes --
    "pinane": ("CC1(C)C2CCCC1C2",                  # a- and b-pinene, verbenone, nopinone (the methyls, C6, C1-C5, C7)
               "-0.5,2.016 0,1.15 0.5,2.016 -0.866,0.5 -0.866,-0.5 0,-1 0.866,-0.5 0.866,0.5 0,0.1"),
    # as textbooks draw alpha-pinene: the six-ring with C6 a hexagon (C1 left, C5 right, the C2-C4 bridge its lower
    # half, C6 its top corner on a little longer bonds, the gem-dimethyl a V standing up from it), the CH2 bridge (C7)
    # a plain corner near the middle, so the four-ring is a rhombus; the bridgeheads' marks wedges to C6 (in front)
    "naphthacene": ("C1CCC2CC3CC4CCCCC4CC3CC2C1",     # tetracyclines, anthracyclines: four six-rings in a straight row
                    "-3.464,0.5 -3.464,-0.5 -2.598,-1 -1.732,-0.5 -0.866,-1 0,-0.5 0.866,-1 1.732,-0.5 2.598,-1 3.464,-0.5 "
                    "3.464,0.5 2.598,1 1.732,0.5 0.866,1 0,0.5 -0.866,1 -1.732,0.5 -2.598,1"),   # (RDKit bends a heavily
                                                    # substituted one, doxycycline's, and runs its OH labels together)
}
_TMPL_Q = {}
_TROP = {"scopine": (1, 2, 6), "tropane": (1, 2, 6, 7, 8), "spirotropane": (0, 5, 9, 10, 11),   # N8, C1, C5 (C6, C7)
         "nortropane": (0, 1, 5, 6, 7), "pinane": (1, 3, 7)}                    # in each tropane core (a pinane's C6, C1,
                                                                                # C5: its marks on the C6 bridge, in front)
_TMARK = {k: ((4, 5), (17, 6)) for k in ("orvinol", "orvinol_k", "orvinol_b")}   # (centre, neighbour) in a core: the
                                                                        # centre's mark goes on that bond (C14-C19, C6-C18)
_TUNK = ("strychnos", "lupane", "cephem", "carbapenem", "baccatin", "taxane")   # templates whose marks treat a centre
                                                        # the SMILES leaves unassigned as a stereocentre (_clear_wedges;
                                                        # a norbornane adduct's fusion marks read best where they are)
def _clear_wedges(rm, prefer=(), unk=True):
    """Move a stereocentre's wedge where RDKit's choice leaves its other three bonds within 180 deg (a T, which reads as
    ambiguous) to a bond that leaves them spread round it: one to a non-stereocentre first, an exocyclic one before a ring
    bond. On the atoms in prefer (a template's) a wedge joining two stereocentres or on a ring bond moves to a bond out of
    the ring, to a non-stereocentre if there is one (as IUPAC prefers; cholesterol's C17 wedges its side chain, not
    C16-C17), and so does one into an isotope label led by a superscript (^{13}CH3), which can hide it. There a centre
    the SMILES leaves unassigned counts as a stereocentre too (a mark onto it reads as its own: PubChem's strychnines).
    Returns the indices of bonds now wedged from their end atom (their narrow end goes there)."""
    from rdkit import Chem
    BD = Chem.BondDir; cf = rm.GetConformer(); rev = set()
    stereo = {A.GetIdx() for A in rm.GetAtoms() if A.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    sup = {A.GetIdx() for A in rm.GetAtoms() if A.GetIsotope() and A.GetSymbol() != "H"}   # (13C, 15N; D is a plain D)
    unk = {k for k, c in Chem.FindMolChiralCenters(rm, includeUnassigned=True, useLegacyImplementation=False)
           if c == "?"} if prefer and unk else set()
    def gap(c, bs):
        p = cf.GetAtomPosition(c)
        ds = sorted(math.degrees(math.atan2(cf.GetAtomPosition(b.GetOtherAtomIdx(c)).y - p.y,
                                            cf.GetAtomPosition(b.GetOtherAtomIdx(c)).x - p.x)) % 360 for b in bs)
        return max((ds[(k + 1) % len(ds)] - ds[k]) % 360 for k in range(len(ds)))
    for c in sorted(stereo):
        bs = list(rm.GetAtomWithIdx(c).GetBonds())
        own = [b for b in bs if b.GetBeginAtomIdx() == c and b.GetBondDir() in (BD.BEGINWEDGE, BD.BEGINDASH)]
        if len(own) != 1: continue
        st = stereo | unk if c in prefer else stereo
        amb = len(bs) == 4 and gap(c, [b for b in bs if b.GetIdx() != own[0].GetIdx()]) >= 180
        two = (c in prefer and (own[0].GetOtherAtomIdx(c) in st or own[0].IsInRing())) or own[0].GetOtherAtomIdx(c) in sup
        if not (amb or two) or (amb and sum(b.IsInRing() for b in bs) == 2): continue   # (a ring atom's gem pair takes a
        cand = sorted((b for b in bs if (b.GetBondDir() == BD.NONE or not amb) and b.GetBondType() == Chem.BondType.SINGLE
                       and (len(bs) < 4 or gap(c, [x for x in bs if x.GetIdx() != b.GetIdx()]) < 179)   # (a wedge and
                       and (amb or b.GetOtherAtomIdx(c) not in sup and not (b.IsInRing() and b.GetOtherAtomIdx(c) in st))),
                      key=lambda b: (b.GetOtherAtomIdx(c) in sup, b.GetOtherAtomIdx(c) in unk and c in prefer,   # a hash:
                                     not amb and b.IsInRing(),   # below; not to an unassigned centre (a hopane's C22); off a ring
                                     b.GetOtherAtomIdx(c) in st, b.IsInRing(), b.GetIdx()))   # atom, an exocyclic
        if not cand or cand[0].GetIdx() == own[0].GetIdx() or not amb and cand[0].IsInRing() and own[0].IsInRing() \
                and own[0].GetOtherAtomIdx(c) not in st | sup: continue   # bond, to a stereocentre if no other:
                                                                              # steroid C17; else a ring bond stays)
        own[0].SetBondDir(BD.NONE); b = cand[0]
        Chem.WedgeBond(b, c, cf)
        if b.GetBeginAtomIdx() != c: rev.add(b.GetIdx())
    return rev
def _open_marks(rm, rev, fixed=()):
    """At a stereocentre with four bonds, a wedge or hash within 15 deg of straight on from another bond reads as a plus
    sign (IUPAC 2006 ST-1.1: RDKit's even spread sets a cyclopentane's gem pair 12 deg off, a cyclobutane's at 0): the
    centre's free branches (off rings, holding no atom in fixed) are turned, each as a whole and in its order, by the
    least that sets every mark there (and a small ring's gem partner, where it will take the opposite mark) 20 deg (or
    failing that 16) off the other bonds, all 56 deg apart (or as far as they were), and no branch nearer another atom or across a
    bond; where only a free branch can move, the mark goes onto it. A fusion's mark (three ring bonds: the steroid
    convention, straight out of the notch) stays. rev: the marked bonds drawn from their end atom (updated)."""
    from rdkit import Chem
    BD = Chem.BondDir; cf = rm.GetConformer(); P = cf.GetPositions()[:, :2]; fixed = set(fixed)
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds()]
    L0 = float(np.median([norm(P[i] - P[j]) for i, j in E])) if E else 1.5
    marks = {}
    for b in rm.GetBonds():
        if b.GetBondDir() in (BD.BEGINWEDGE, BD.BEGINDASH):
            c = b.GetEndAtomIdx() if b.GetIdx() in rev else b.GetBeginAtomIdx()
            marks.setdefault(c, []).append(b.GetOtherAtomIdx(c))
    def branch(x, c):                                       # atoms reached from x without passing c
        out, todo = {x}, [x]
        while todo:
            for z in rm.GetAtomWithIdx(todo.pop()).GetNeighbors():
                if z.GetIdx() != c and z.GetIdx() not in out: out.add(z.GetIdx()); todo.append(z.GetIdx())
        return out
    hx = [k for k in range(len(P)) if rm.GetAtomWithIdx(k).GetSymbol() != "C" and rm.GetAtomWithIdx(k).GetTotalNumHs()]
    def seg(q, a, b):                                       # point q's distance from segment a-b
        t = np.clip((q - a) @ (b - a) / max((b - a) @ (b - a), 1e-9), 0, 1); return norm(q - (a + t * (b - a)))
    def room(S_, c, Q):                                     # a branch's clearance from the other atoms and bonds (an NH's
        pt = lambda ks: [Q[k] for k in ks] + [Q[k] + (s * 0.4 * L0, 0) for k in hx if k in ks for s in (-1, 1)]   # or
        R_ = [k for k in range(len(Q)) if k not in S_ and k != c]                     # OH's H on either side), and its
        d = min([norm(p - q) for p in pt(S_) for q in pt(R_)]                         # crossings
                + [seg(q, Q[i], Q[j]) for q in pt(S_) for i, j in E if not {i, j} & S_ and c not in (i, j)]
                + [seg(q, Q[i], Q[j]) for q in pt(R_) for i, j in E if {i, j} & S_], default=9.0)
        lb = lambda ks: [Q[k] for k in ks if rm.GetAtomWithIdx(k).GetSymbol() != "C"] + \
            [Q[k] + (s * 0.4 * L0, 0) for k in hx if k in ks for s in (-1, 1)]               # its labels on one line
        run = sum(abs(p[1] - q[1]) < 0.3 * L0 and abs(p[0] - q[0]) < 0.85 * L0 for p in lb(S_) for q in lb(R_ + [c]))   # with
        return d, run + sum(_seg_x(Q[i], Q[j], Q[k], Q[l]) for i, j in E if i in S_ or j in S_   # another's, close enough
                            for k, l in E if not ({k, l} & S_) and not {i, j} & {k, l})          # to read as one word
                                                                                                 # (sofosbuvir's HN, OPh)
    off = lambda T, s, j: 180 - np.abs((T[:, j] - T[:, s] + 180) % 360 - 180)   # deg off straight on, bonds s and j
    for c in sorted(marks):
        nb = sorted(x.GetIdx() for x in rm.GetAtomWithIdx(c).GetNeighbors())
        if len(nb) != 4: continue
        ring = [k for k, x in enumerate(nb) if rm.GetBondBetweenAtoms(c, x).IsInRing()]
        exo = [k for k in range(4) if k not in ring]; ms = [nb.index(s) for s in marks[c]]
        t0 = np.array([ang(P[x] - P[c]) % 360 for x in nb])
        Bs = {k: branch(nb[k], c) for k in exo}
        free = [k for k in exo if not Bs[k] & fixed]
        if len(free) == 4: free.remove(max(free, key=lambda k: (len(Bs[k]), k)))   # (an open centre: its largest stays)
        hold = [k for k in exo if Bs[k] & fixed]; rest = branch(c, -1) - {c} - (Bs[hold[0]] if hold else set())
        turn = hold[0] if len(hold) == 1 and not rest & fixed else None   # (a centre hanging off a template by one
        if turn is not None: free.append(turn)              # branch, an ergopeptide's C2' by its NH: the rest of it,
                                                            # rings and all, turns round it instead)
        sm = [k for k in range(4) if any(rm.GetBondBetweenAtoms(c, nb[k]).IsInRingSize(n) for n in range(3, 9))]
        def worst(T, ms):                                   # each row's mark nearest straight on from another bond
            w = np.min([off(T, s, j) for s in ms for j in range(4) if j != s], 0)
            if len(ms) != 1: return w
            tr = np.sort(T[:, [k for k in range(4) if k != ms[0]]], 1)   # (the three plain bonds within 180 deg: the
            tg = np.max(np.stack([tr[:, 1] - tr[:, 0], tr[:, 2] - tr[:, 1], tr[:, 0] + 360 - tr[:, 2]], 1), 1)   # mark
            p = [k for k in range(4) if k not in sm + ms]   # ambiguous, as check() reads it; but a gem partner on a small
            if not (len(sm) == 2 and len(p) == 1 and ms[0] not in sm): return np.where(tg >= 180 - 1e-6, -1.0, w)
            held = (tg >= 180 - 1e-6) | (p[0] in free and tg0 >= 180 - 1e-6)   # ring, as m.ring_of sees it, takes the
            return np.where(held, np.minimum(w, np.min([off(T, p[0], j) for j in range(4) if j != p[0]], 0)), w)   # other
                                                            # mark there, and a free one is held clear where it was: the
                                                            # 7-OMe of cefoxitin)
        tr0 = np.sort(t0[[k for k in range(4) if k not in ms]]); tg0 = max(list(np.diff(tr0)) + [360 - tr0[-1] + tr0[0]])
        if worst(t0[None], ms)[0] >= 15 or len(ring) == 3 and not set(ms) & set(ring): continue
        if not free: continue
        cyc = list(np.argsort(t0, kind="stable"))           # the bonds' order round c, kept: the marks mean what they did
        gap = lambda T: (T[:, cyc[1:] + cyc[:1]] - T[:, cyc]) % 360
        g0 = float(gap(t0[None]).min())
        sh = np.array(list(itertools.product(range(-40, 41), repeat=len(free))), float)
        T = np.repeat(t0[None], len(sh), 0); T[:, free] = (T[:, free] + sh) % 360; G = gap(T)
        shape = (np.abs(G.sum(1) - 360) < 1e-6) & (G.min(1) >= min(56, g0) - 1e-6)
        if len(sm) == 2:                                    # a gem pair stays as symmetric about the ring's exterior
            u = -(dirv(t0[sm[0]]) + dirv(t0[sm[1]]))        # bisector as check() holds it (12 deg), or as it was
            ex = [k for k in range(4) if k not in sm]; bis = ang(u) if norm(u) > 1e-6 else t0[ex].mean()
            if abs(adiff(t0[ex[0]], bis)) > 90: bis += 180
            asym = lambda T: np.abs(sum((T[:, k] - bis + 180) % 360 - 180 for k in ex))
            shape &= asym(T) <= max(11.0, float(asym(t0[None])[0]))
        chi = lambda y: rm.GetAtomWithIdx(y).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        flips = [()] + [(k,) for k in free if k != turn and len(Bs[k]) > 1 and not any(chi(y) for y in Bs[k])][:2]   # (failing room, a
        alt = [[k] for k in sorted(free, key=lambda k: (chi(nb[k]), k))     # branch with no centre of its own turned
               if len(ms) == 1 and k not in ms and rm.GetBondBetweenAtoms(c, nb[k]).GetBondType() == Chem.BondType.SINGLE]
        done = False                                        # over about its bond: cefoxitin's OMe; the mark where it is,
        for mk, want, fl in itertools.product([ms] + alt, (20, 16), flips):   # else on a free branch, a non-stereo-
            ok = shape & (worst(T, mk) >= want)                                 # centre first; 20 deg off where it can
                                                                                # be, as a cyclohexane's gem pair is)
            for r in np.flatnonzero(ok)[np.argsort((sh[ok] ** 2).sum(1), kind="stable")][:30]:
                Q = P.copy()
                for k, s in zip(free, sh[r]):
                    cs, sn = math.cos(math.radians(s)), math.sin(math.radians(s))
                    for y in Bs[k]: v = P[y] - P[c]; Q[y] = P[c] + np.array([cs * v[0] - sn * v[1], sn * v[0] + cs * v[1]])
                    if k in fl:
                        w = unit(Q[nb[k]] - P[c])
                        for y in Bs[k]: v = Q[y] - P[c]; Q[y] = P[c] + 2 * (v @ w) * w - v
                if turn is not None:                        # (the whole turned back: the template stays put)
                    cs, sn = math.cos(math.radians(-sh[r][-1])), math.sin(math.radians(-sh[r][-1]))
                    for y in rest | Bs[turn]: v = Q[y] - P[c]; Q[y] = P[c] + np.array([cs * v[0] - sn * v[1], sn * v[0] + cs * v[1]])
                if any(x1 > x0 or d1 < min(d0, 0.6 * L0) - 1e-6 for (d0, x0), (d1, x1)
                       in ((room(Bs[k], c, P), room(Bs[k], c, Q)) for i, k in enumerate(free) if sh[r][i] or k in fl)):
                    continue
                for y in set().union(rest if turn is not None else set(), *(Bs[k] for k in free)):
                    cf.SetAtomPosition(y, (float(Q[y][0]), float(Q[y][1]), 0.0))
                P = Q; done = True
                if mk != ms:
                    b0 = rm.GetBondBetweenAtoms(c, nb[ms[0]]); b0.SetBondDir(BD.NONE); rev.discard(b0.GetIdx())
                    b = rm.GetBondBetweenAtoms(c, nb[mk[0]]); Chem.WedgeBond(b, c, cf)
                    if b.GetBeginAtomIdx() != c: rev.add(b.GetIdx())
                p = [k for k in range(4) if k not in sm + mk]   # (a held gem partner keeps the opposite mark it had)
                if len(sm) == 2 and len(mk) == 1 and len(p) == 1 and mk[0] not in sm and p[0] in free and tg0 >= 180 - 1e-6:
                    d0 = rm.GetBondBetweenAtoms(c, nb[mk[0]]).GetBondDir(); b = rm.GetBondBetweenAtoms(c, nb[p[0]])
                    b.SetBondDir(BD.BEGINDASH if d0 == BD.BEGINWEDGE else BD.BEGINWEDGE)
                    if b.GetBeginAtomIdx() != c: rev.add(b.GetIdx())
                break
            if done: break
def _template_map(rm):
    """({atom index: (x, y)} (BU), {atom indices drawn in perspective}, name, [each copy's atoms in the core's order]) for
    the atoms of rm that make up the first TEMPLATES skeleton it contains (once in each fragment that has it), or None.
    A template bond not 1 BU long is a perspective bond (a bridge drawn standing out of the page): its atoms are drawn
    as a cage's are (free bonds, the depth read from a 3D conformer)."""
    from rdkit import Chem
    for name, (core, pts) in TEMPLATES.items():
        if name not in _TMPL_Q:
            p = Chem.AdjustQueryParameters(); p.makeBondsGeneric = True; p.aromatizeIfPossible = False
            p.adjustDegree = False; p.adjustRingCount = False
            cm = Chem.MolFromSmiles(core); P = [tuple(float(v) for v in c.split(",")) for c in pts.split()]
            per = {k for b in cm.GetBonds() for k in (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
                   if abs(norm(np.subtract(P[b.GetBeginAtomIdx()], P[b.GetEndAtomIdx()])) - 1) > 0.03}
            _TMPL_Q[name] = (Chem.AdjustQueryProperties(cm, p), P, per)
        q, P, per = _TMPL_Q[name]
        ends = [a.GetIdx() for a in q.GetAtoms() if a.GetDegree() == 1 and a.GetAtomicNum()]   # (a template's methyl
                                                            # is no ring atom; an end written * may be: nepenthone's Ph)
        cr = [k for k in range(q.GetNumAtoms()) if q.GetRingInfo().NumAtomRings(k)]; rr = rm.GetRingInfo().AtomRings()
        hits = [h for h in rm.GetSubstructMatches(q, uniquify=False) if not any(rm.GetAtomWithIdx(h[k]).IsInRing()
                and not rm.GetAtomWithIdx(h[k]).IsInRingSize(3) for k in ends[name == "bornane":])]   # (camphorsultam's
                                                            # C10 is in its sultam ring; larotaxel's C19 in a cyclopropane)
        on = lambda h, ks=per: sum(nb.GetIdx() not in h for k in ks for nb in rm.GetAtomWithIdx(h[k]).GetNeighbors())
        a = {"oleanane": (2, 3, 7, 9), "orvinol": (22,), "orvinol_k": (22,)}.get(name, ())   # (a triterpene's C3, C4,
                                                            # C8, C10: the end with the angular methyls is ring A; an
                                                            # orvinol's slot for its larger C20 group: tBu, not Me)
        key = lambda h: (on(h), -on(h, a))
        hit = min(hits, key=key, default=None)              # of the ways it sits on a symmetric skeleton,
                                                            # the one with fewest substituents on perspective atoms (camphor's
                                                            # C=O in front), then most on ring A's end of a triterpene's
        bad = lambda h: ("bornane" in name and on(h)        # (a bornane's back bridge has no room for a group: 5-exo-
                         or name in _TROP and on(h, _TROP[name][3:])   # hydroxycamphor, RDKit's own layout; nor a
                         or any(not set(r) <= set(h) and sum(h[k] in r for k in cr) >= 3 for r in rr))   # (nor a ring
        if hit is None or bad(hit): continue                # tropane's C6-C7 inside its ring: anisodamine's 6-OH)
                                                            # through atoms of its own across three ring atoms or more,
                                                            # a bridge the drawing has no room for: aldrin's second
                                                            # norbornane, ergosterol peroxide's O-O; a 3,5-cyclosteroid's
                                                            # and tricyclene's cyclopropanes add only a bond, and
                                                            # camphorsultam's ring takes C10, no ring atom of the bornane)
        fr = {i: k for k, f in enumerate(Chem.GetMolFrags(rm)) for i in f}; hs = [hit]
        for h in sorted(hits, key=key):                     # a salt's other copies (morphine sulfate's two morphines),
            if fr[h[0]] not in {fr[x[0]] for x in hs} and not bad(h): hs.append(h)   # each in its own place (100 BU
        pos = {i: (P[k][0] + 100.0 * n, P[k][1]) for n, h in enumerate(hs) for k, i in enumerate(h)}   # apart, packed
        for i in (h[k] for h in hs for k in ends):          # into a row once laid out; an end atom closing a three-ring
            r = next((r for r in rr if len(r) == 3 and i in r and all(j in pos for j in r)), None)   # on a template bond
            if r:                                           # (larotaxel's C19 on C7-C8) at the apex of a 1 BU triangle
                a_, b_ = (np.array(pos[j]) for j in r if j != i); M = (a_ + b_) / 2; v = rotv(unit(b_ - a_), 90) * 0.866
                pos[i] = tuple(M + v if v @ (np.array(pos[i]) - M) > 0 else M - v)   # on the side its place was
        return pos, {h[k] for h in hs for k in per}, name, hs
    return None
def _wedge_ok(rm, pos, c, n):
    """True if a wedge from stereocentre c to n, c's neighbours where pos {index: (x, y)} puts them, keeps c's
    configuration (False: it would have to be a hash)."""
    from rdkit import Chem
    t = Chem.Mol(rm); t.RemoveAllConformers(); cf = Chem.Conformer(t.GetNumAtoms()); z = np.zeros(2)
    for x in t.GetAtomWithIdx(c).GetNeighbors():
        k = x.GetIdx(); p = np.subtract(pos[k], pos[c]) if k in pos and c in pos else z
        cf.SetAtomPosition(k, (float(p[0]), float(p[1]), 1.0 if k == n else 0.0))
    cf.SetAtomPosition(c, (0.0, 0.0, 0.0)); cf.Set3D(True); t.AddConformer(cf)
    Chem.AssignStereochemistryFrom3D(t)
    return t.GetAtomWithIdx(c).GetChiralTag() == rm.GetAtomWithIdx(c).GetChiralTag()
def _desc_face(m):
    """m mirrored top to bottom when that turns more bonds off a label led by a metal whose g hangs below the line (Mg,
    Hg, Ag) away from the down-right, where the g's tail cuts the bond to a stub (BrMg on a zigzag chain), than into it."""
    ks = [a for a in m.atoms if a.drawn and not a.hidden and label_units(a.label)[:1] in (["Mg"], ["Hg"], ["Ag"])]
    bad = lambda sg: sum(290 <= (sg * ang(n.xy - a.xy)) % 360 <= 345 for a in ks for n in m.nbrs(a))
    if ks and bad(-1) < bad(1): m.flip(vertical=True)
    return m
def from_smiles(smi, rotate=0.0, flip=False, align=None, at=(0, 0), labels=None, explicit_h=False, abbrev="auto", like=None,
                xy=None, wedges=None, _fh=None):
    """Mol with RDKit 2D coordinates scaled to bond length 1. align=(i, j, deg) rotates so atom i->j
    points along deg; align=(i, j, deg, k) also puts atom k on the left-hand side of the bond i->j (above it when the
    bond points right), mirroring the drawing about the bond if needed. flip=True then mirrors the drawing left-right (a
    bond aligned at deg ends up at 180 - deg). labels={atom_index:
    'Ar'} relabels atoms (e.g. dummy '*'). Atom names = RDKit index.
    abbrev: groups drawn as one label. "auto" (default) contracts those a scheme always writes as a label: NO2, silyl
    (OSiMe3, OTBS, TIPS ...), SnBu3, B(OH)2, Bpin, OTf/OTs/OMs, Ts, CF3, CCl3, OLi, MgBr ...; True also esters and
    ethers and other usual labels (CO2Me, CO2Et, CO2H, OMe, OEt, OAc, NHBoc, Boc, NHAc, NMe2, SMe, SO2Ph, CN); a list
    picks names; False draws every atom. like=other (a Mol already drawn): lay the part this molecule shares with
    `other` out exactly as it is drawn there (same orientation, same zigzag), so a product matches its starting
    material; other atoms are placed around it. xy={atom_index: (x, y)} pins atoms where a drawing puts them (BU, y up),
    for a perspective cage read off a slide or a sketch; the rest is laid out around them. Bonds between two pinned
    atoms are drawn plain (the picture's perspective carries the depth); wedges="exo" keeps the wedges of pinned
    substituents (OH, OAc on a pinned cage) and wedges=True keeps every wedge. A bridged or caged system
    takes a curated layout (TEMPLATES: penam, cephem, carbapenem, morphinan, 14-hydroxymorphinan, orvinol
    (buprenorphine, etorphine), strychnos, bornane
    for camphor and borneol, norbornanes, taxane, tropane, ergoline, pinane) or RDKit's
    ring-system template where one exists (norbornane, adamantane, cubane), a steroid the gonane one (ring A lower left,
    C18 and C19 straight up), an oleanane triterpene the oleanane one, a lupane or hopane the lupane one; where bonds of the result cross, the one behind is broken, read from a 3D conformer
    fitted to the drawing."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    if not isinstance(smi, str):
        raise TypeError(f"from_smiles: give a SMILES string ('CC(=O)O'), not {type(smi).__name__}" +
                        (" (this is a drawn molecule already: use it, or its copy())" if isinstance(smi, Mol) else ""))
    if not smi.strip(): raise ValueError("from_smiles: the SMILES is empty")
    if align is not None and not (isinstance(align, (tuple, list)) and len(align) in (3, 4)):
        raise ValueError(f"from_smiles: align={align!r}: give (i, j, deg) or (i, j, deg, k), atom indices i, j in SMILES order")
    if not isinstance(rotate, (int, float, np.integer, np.floating)): raise TypeError(f"from_smiles: rotate= is an angle in degrees, not {rotate!r}")
    if like is not None and not isinstance(like, Mol):
        raise TypeError(f"from_smiles: like= takes a drawn molecule (a Mol from from_smiles()), not {type(like).__name__}")
    pins = {int(k): v for k, v in xy.items()} if xy else None
    given = (smi, rotate, flip, align, at, labels, explicit_h, abbrev, like, pins, wedges)   # (indices as the user gave them)
    rdDepictor.SetPreferCoordGen(True)
    if not (isinstance(explicit_h, (bool, np.bool_)) or (isinstance(explicit_h, str) and explicit_h == "CHO")):
        raise ValueError("from_smiles: explicit_h is True, False or 'CHO'")   # (1 == True: not let through as False)
    ps = Chem.SmilesParserParams(); ps.removeHs = isinstance(explicit_h, str) or not explicit_h
    rm = Chem.MolFromSmiles(smi, ps)
    if rm is not None and ps.removeHs and ":" in smi:      # an [H:3] with a map number stays drawn: a handle for an arrow
        ps.removeHs = False; raw = Chem.MolFromSmiles(smi, ps)
        if any(a.GetAtomicNum() == 1 and a.GetAtomMapNum() for a in raw.GetAtoms()):
            rp = Chem.RemoveHsParameters(); rp.removeMapped = False; rm = Chem.RemoveHs(raw, rp)
    if rm is None:                                         # why: a syntax error, or a valence or aromaticity RDKit refuses
        raw = Chem.MolFromSmiles(smi, sanitize=False); why = "a syntax error (an unclosed ring or bracket, an unknown element)"
        if raw is not None:
            try: Chem.SanitizeMol(raw)
            except Exception as e: why = str(e).strip()
        raise ValueError(f"from_smiles: RDKit cannot parse {smi!r}: {why}")
    maps = {a.GetIdx(): a.GetAtomMapNum() for a in rm.GetAtoms() if a.GetAtomMapNum()}   # [OH-:1]: Mol.map(1) finds it;
    for a in rm.GetAtoms(): a.SetAtomMapNum(0)               # the layout is the unmapped SMILES's
    if explicit_h == "CHO":                                # an aldehyde's H drawn on its own bond, C(=O)H, as textbooks do
        cho = tuple(a.GetIdx() for a in rm.GetAtoms() if a.GetSymbol() == "C" and a.GetTotalNumHs() >= 1 and not a.IsInRing()
                    and any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol() == "O" for b in a.GetBonds()))
        if cho: rm = Chem.AddHs(rm, onlyOnAtoms=cho)
    if labels:
        bad = [i for i in labels if not 0 <= int(i) < rm.GetNumAtoms()]
        if bad: raise ValueError(f"from_smiles labels: no atom {bad[0]} (atom indices follow the SMILES string from 0; "
                                 f"this one has {rm.GetNumAtoms()} atoms, 0-{rm.GetNumAtoms() - 1})")
    str_bd = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds()]
    rm, str_ix = _house_order(rm); new_ix = {o: k for k, o in enumerate(str_ix)}   # one atom order however the SMILES is written:
    maps = {new_ix[i]: v for i, v in maps.items()}             # the layout is the molecule's, not the string's. Atoms get
    if labels: labels = {new_ix[int(i)]: v for i, v in labels.items()}   # the string's indices back as names at the end
    if pins: pins = {new_ix.get(i, i): v for i, v in pins.items()}
    if align: align = [new_ix.get(k, k) if n != 2 else k for n, k in enumerate(align)]
    clab, drop = _contract_plan(rm, abbrev, keep=set(labels or ()), handles=set(maps))   # (aromatic patterns match before kekulisation)
    cmap = _like_map(rm, like) if like is not None else None
    cage = set(pins) if pins else set()                     # atoms drawn as a picture has them (a template, pins): their
    if cmap:                                                # bonds keep the lengths and angles of that perspective; a
        cxy = {tuple(a.xy) for a in like.atoms if getattr(a, "_tmpl", None) == "cage"}   # like= product, those it shares
        cage |= {i for i, p in cmap.items() if p in cxy}    # with its reference's cage (morphine's to codeine)
    if pins:
        bad = [i for i in pins if not 0 <= i < rm.GetNumAtoms()]
        if bad: raise ValueError(f"from_smiles xy: no atom {bad[0]} (atom indices follow the SMILES string from 0)")
        cmap = dict(cmap or {}); cmap.update({i: (float(v[0]), float(v[1])) for i, v in pins.items()})
    tpl = _template_map(rm) if cmap is None else None      # a curated skeleton (TEMPLATES), drawn as textbooks draw it
    if tpl: cmap = {**tpl[0], **_tmpl_groups(rm, *tpl[:2], heads=[i for h in tpl[3] for i in h] if tpl[2] in _TROP
                                             or tpl[2] == "taxane" else ())}
    if tpl: cage |= tpl[1]                                  # (its perspective bonds free, as a pinned
                                                            # cage's; a flat one's lone groups set as textbooks set them)
    tfit = _template_map(rm) if like is not None and cmap and not pins else None   # a like= product on a template whose
    sh = [i for i in tfit[0] if i in cmap] if tfit else []  # atoms the reference lacks (scopolamine like= hyoscyamine: the
    if tfit and tfit[2] in _TROP:                           # (a tropane's N-bridge in front: where its marks would come
        n8, c1, c5 = (tfit[3][0][k] for k in _TROP[tfit[2]][:3])   # out hashed, the like= map turned by the
        if {c1} | {x.GetIdx() for x in rm.GetAtomWithIdx(c1).GetNeighbors()} <= set(cmap) and not _wedge_ok(rm, cmap, c1, n8):
            aut = next((a for a in rm.GetSubstructMatches(rm, uniquify=False, maxMatches=256) if a[c1] == c5), None)
            if aut: cmap = {aut[i]: p for i, p in cmap.items()}; cage = {aut[i] for i in cage}   # molecule's own symmetry,
                                                            # C1 and C5 swapped, if it has it)
    if 3 <= len(sh) < len(tfit[0] if tfit else ()):          # epoxide O): the template fitted onto the shared atoms (if
        T = np.array([tfit[0][i] for i in sh], float); C = np.array([cmap[i] for i in sh], float); tc, cc = T.mean(0), C.mean(0)
        for f in ((1, 1), (-1, 1)):                          # the reference draws them as it does), its other atoms added
            U, _, Vt = np.linalg.svd(((T - tc) * f).T @ (C - cc)); R = U @ Vt
            if np.linalg.det(R) > 0 and np.abs((T - tc) * f @ R + cc - C).max() < 0.05: break
        else: tfit = None
        if tfit:
            cmap.update({i: tuple((np.array(p) - tc) * f @ R + cc) for i, p in tfit[0].items() if i not in cmap})
            cage |= tfit[1]
    else: tfit = None
    if cmap:
        from rdkit.Geometry import Point2D
        rdDepictor.SetPreferCoordGen(False)                  # coordMap is honoured by RDKit's own depiction
        from rdkit import rdBase
        quiet = rdBase.BlockLogs()                           # (RDKit's own banner for a failure: the error below says it)
        try: rdDepictor.Compute2DCoords(rm, coordMap={i: Point2D(float(x) * 1.5, float(y) * 1.5) for i, (x, y) in cmap.items()})
        except RuntimeError:
            if not pins: raise
            raise ValueError("from_smiles xy: RDKit cannot lay the molecule out around these pins; check the indices (they "
                             "follow the SMILES string from 0): " + ", ".join(f"{i} is {rm.GetAtomWithIdx(i).GetSymbol()}"
                             + (" (bonded to " + ", ".join(str(n.GetIdx()) for n in rm.GetAtomWithIdx(i).GetNeighbors()) + ")")
                             for i in sorted(pins))) from None
        finally: rdDepictor.SetPreferCoordGen(True); del quiet
        T_ = {i: (x * 1.5, y * 1.5) for i, (x, y) in cmap.items()}; P_ = rm.GetConformer().GetPositions()[:, :2]
        if max(norm(P_[i] - np.array(t)) for i, t in T_.items()) > 0.05:   # RDKit can hand the fixed atoms back mirrored
            _fit_layout(rm, Chem.Mol(rm), T_)                # (ertapenem's carbapenem upside down): turned back onto them
        t = tpl or tfit                                     # (the bonds a template or a like= cage draws as laid out)
        fx = {frozenset((h[b.GetBeginAtomIdx()], h[b.GetEndAtomIdx()])) for h in t[3] for b in _TMPL_Q[t[2]][0].GetBonds()} if t else set()
        ref = {frozenset((tuple(b.a.xy), tuple(b.b.xy))) for b in like.bonds if "cage" in {getattr(b.a, "_tmpl", None),
               getattr(b.b, "_tmpl", None)}} if like is not None else set()   # (a like= cage's bonds, and those off it)
        fx |= {frozenset(e) for b in rm.GetBonds() for e in [(b.GetBeginAtomIdx(), b.GetEndAtomIdx())]
               if set(e) <= set(cmap) and frozenset(tuple(cmap[k]) for k in e) in ref}
                                                            # like= or a template: where fitting the shared part to the
        if not pins and _layout_bad(rm, drop, fixed=fx):     # drawing bends the rest out of shape (a ring the drawing
            alt = Chem.Mol(rm); rdDepictor.Compute2DCoords(alt)   # lacks; a template's or like= cage's own bonds count as
            if any(_layout_bad(rm, drop, a, fx) and not _layout_bad(alt, drop, a) for a in (55, 40)):   # drawn), the
                _fit_layout(rm, alt, {i: (x * 1.5, y * 1.5) for i, (x, y) in cmap.items()}); cage = set()   # molecule's
                                                            # own layout turned onto the shared atoms (if in shape where the
                                                            # fit is not, at check()'s limits or failing that looser ones)
        if pins or (like is not None and cage): _place_free(rm, set(pins or ()) | cage)   # (a group laid into a pinned
                                                            # or like= cage is turned out of it)
        elif like is not None: _place_free(rm, set(cmap))   # (or onto another free group: THG like= testosterone, its
                                                            # 13-ethyl's CH3 on its 17-ethyl)
        elif tpl and not tpl[1]: _tmpl_clear(rm, set(cmap))   # (a steroid's C17 side chain off its C18 methyl)
        _keep_ez(rm, set(cmap), set(pins or ()))
        if tpl: _pack_row(rm)                               # (a salt of a templated molecule: its parts side by side)
    else:
        full, keep_ = rm, None                               # where the whole molecule lays out uneven, a contracted
        cp_ = _contract_plan(rm, abbrev, set(labels or ()), set(maps), crowd=True) if abbrev == "auto" else (clab, drop)
        if drop or cp_[1]:                                   # group is laid out as its label (the crowding of its own
            t_ = Chem.Mol(rm); rdDepictor.Compute2DCoords(t_); P_ = t_.GetConformer().GetPositions()[:, :2]   # atoms,
            L_ = [norm(P_[b.GetBeginAtomIdx()] - P_[b.GetEndAtomIdx()]) for b in rm.GetBonds()   # not drawn, bends the
                  if not {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & drop]                       # rest: a 4-aryl-DHP's
            if L_ and (max(L_) / max(min(L_), 1e-6) > 1.05 or _layout_bad(t_, drop)):       # ester C=O squashed), and
                clab, drop = cp_                             # "auto" writes a phosphine's PPh2, PCy2 as a label (BINAP)
                rm, keep_ = _skeleton(rm, drop, set(clab)); clab = {keep_.index(i): t for i, t in clab.items()}
                drop = {k for k, i in enumerate(keep_) if i in cp_[1]}
        clab0, drop0 = cp_ if keep_ is not None else (clab, drop)
        from rdkit import rdBase
        quiet = rdBase.BlockLogs()                           # (CoordGen's "unrecognized bond type" for a dative bond)
        rdDepictor.Compute2DCoords(rm); del quiet           # CoordGen first (it lays out most systems best) ...
        if not np.isfinite(rm.GetConformer().GetPositions()).all():   # (hydrogens alone, H+ or H2, it puts at NaN:
            rdDepictor.SetPreferCoordGen(False); rdDepictor.Compute2DCoords(rm); rdDepictor.SetPreferCoordGen(True)   # RDKit's own)
        def quality(m):                                      # (bonds crossing, longest / shortest bond)
            c = m.GetConformer(); P = np.array([[c.GetAtomPosition(i).x, c.GetAtomPosition(i).y] for i in range(m.GetNumAtoms())])
            E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
            L = np.array([norm(P[i] - P[j]) for i, j in E])
            ns = nc = 0; nx = sum(_seg_x(P[i], P[j], P[k], P[l]) for (i, j), (k, l) in itertools.combinations(E, 2) if not {i, j} & {k, l})
            med = float(np.median(L)) if len(L) else 1.0     # labels that would land on one another (HO onto OMe) or
            bx = {}; sk = set(); hh = set()                  # on a bond count as crossings too
            for A in m.GetAtoms():
                i = A.GetIdx()
                if i in drop or (A.GetSymbol() == "C" and i not in clab): continue
                nh = A.GetTotalNumHs(); lab = clab.get(i) or (A.GetSymbol() + ("H" if nh == 1 else f"H{nh}" if nh else ""))
                ext = (0.45 * (len(re.sub(r"[^A-Za-z]", "", lab)) - 1) + 0.3 * len(re.sub(r"\D", "", lab))) * med   # first letter
                h = 0.225 * med                                  # on the atom (a digit narrower, as drawn: NH2),
                vs = [unit(P[x.GetIdx()] - P[i]) for x in A.GetNeighbors() if x.GetIdx() not in drop]   # the rest on the
                sx, sy = sum(v[0] for v in vs), sum(v[1] for v in vs)                            # side Scene._ldir writes
                d = ("left" if sx > 0.3 else "right" if sx < -0.3 else "down" if len(vs) > 1 and sy > 0.5   # it: an NH
                     else "up" if len(vs) > 1 and sy < -0.5 else "right")         # between two bonds stacks its H below or
                x_, y_ = P[i]; w_ = max(h, ext / 2)                             # above, its row ~0.8 bond from the atom
                if d in ("up", "down") and ext: sk.add(i)
                if A.GetSymbol() in ("N", "O") and nh and i not in clab and len(vs) > 1: hh.add(i)   # (an NH between two
                                                                     # bonds: its H runs out over a neighbour, Ac-Phe-NHMe's HN
                                                                     # onto its C=O; a terminal NH2 or OH _relieve_labels turns)
                bx[i] = ((x_ - w_, y_ - 0.8 * med, x_ + w_, y_ + 0.31 * med) if d == "down" and ext else
                         (x_ - w_, y_ - 0.31 * med, x_ + w_, y_ + 0.8 * med) if d == "up" and ext else
                         (x_ - h - (ext if d == "left" else 0), y_ - 0.31 * med, x_ + h + (0 if d == "left" else ext), y_ + 0.31 * med))
            ks = sorted(bx)
            for x, y in itertools.combinations(ks, 2):
                a_, b_ = bx[x], bx[y]
                if not (a_[2] < b_[0] or b_[2] < a_[0] or a_[3] < b_[1] or b_[3] < a_[1]): nx += 1; ns += bool({x, y} & (sk | hh))
            for i in ks:
                for j, k in E:
                    if i not in (j, k) and j not in drop and k not in drop and \
                            seg_box_gap(P[j], P[k], bx[i]) < (0.25 if i in sk else 0.02) * med:   # (a stacked H near a
                                                                     # bond end reads as bonded to it: Ala-Phe-Gly's NH)
                        nx += 1; ns += i in sk
            nbs = [{x.GetIdx() for x in A.GetNeighbors()} for A in m.GetAtoms()]   # a bond's end nearly touching an atom
            for i, j in itertools.combinations([k for k in range(len(P)) if k not in drop], 2):   # it is not bonded to,
                if j not in nbs[i] and norm(P[i] - P[j]) < 0.2 * med: nx += 1   # (two atoms on one spot, as RDKit stacks
                                                                     # triptycene's third ring on another: crossed)
                if (len(nbs[i]) == 1 or len(nbs[j]) == 1) and norm(P[i] - P[j]) < TOUCH * med and \
                        j not in nbs[i] and not nbs[i] & nbs[j]: nc += 1   # (check() names a bare end's; a label's counts here too), last
            return (_ez_wrong(m), nx, round(float(L.max() / L.min()), 2) if len(L) and L.min() > 0 else 1.0, ns, nc)
        q = quality(rm)
        br_ = bool(_bridged_systems(rm))                     # (a cage's sharp angles are its perspective)
        odd = lambda m, q: (lambda o: (q[0], q[1] + o[0], q[2], q[3], q[4] + o[1]))(_odd_turns(m, drop, br_))
        rank = lambda m, q: (_layout_bad(m, drop), *odd(m, q))   # CoordGen's result hangs on
        c0 = rank(rm, q)                                     # the order of the atoms: where the canonical one lays out
        if (any(c0[:3]) or q[2] > 1.05 or q[4]) and rm.GetNumAtoms() > 4 and not br_:   # badly, eight others, the best of them kept
            src = Chem.Mol(rm); quiet = rdBase.BlockLogs()
            for k in range(1, 9):
                alt = _laid(src, k)
                if alt is None: continue
                qa = quality(alt); ca = rank(alt, qa)
                if ca < c0: rm, q, c0 = alt, qa, ca
            del quiet
                                                             # ... but it can draw a medium ring's E alkene Z (trans-
        nr = rm.GetRingInfo().NumRings()                     # cyclooctene), bonds uneven, a ring system crossed, and in a
        if q[0] or q[1] and (nr > 1 or q[3]) or q[2] > 1.05 or q[4]:   # chain a stacked H on a label or bond, or an
            alt = Chem.Mol(rm); rdDepictor.SetPreferCoordGen(False)   # NH or OH on a label, and anything crossed or a label on a label (aspartame's NH
                                                                      # on its acid's C=O): RDKit's own depiction is the second
            rdDepictor.Compute2DCoords(alt)                           # opinion (an E/Z the SMILES has counts first)
            qa = quality(alt)                                # (a label hit is not worth uneven bonds)
            if odd(alt, qa) < odd(rm, q) and (qa[0] < q[0] or qa[2] <= max(q[2], 1.05)): rm, q = alt, qa
            for k in (1, 2, 3, 4) if odd(rm, q)[4] else ():  # (RDKit's too hangs on the order: a periodinane)
                alt = _laid(rm, k); qa = quality(alt)
                if odd(alt, qa) < odd(rm, q) and qa[2] <= max(q[2], 1.05): rm, q = alt, qa
            for sd in (1, 2, 3, 4, 5, 6):                    # still crossed, a label on a label or bonds uneven: RDKit's
                if not (odd(rm, q)[1] or odd(rm, q)[4] or q[2] > 1.05): break  # sampled layouts (seeded, so still deterministic)
                alt = Chem.Mol(rm); rdDepictor.Compute2DCoords(alt, nFlipsPerSample=1, nSample=12, sampleSeed=sd)
                qa = quality(alt)                            # (for bonds uneven alone, one at least twice as even: a
                if odd(alt, qa) < odd(rm, q) and (qa[0] < q[0] or qa[2] <= max(q[2] if q[1] or q[4] else (1 + q[2]) / 2, 1.05)): rm, q = alt, qa
            rdDepictor.SetPreferCoordGen(True)                   # sample a little less uneven can bring a label against
                                                                 # a bond, cannabidiol's HO onto its =CH2; amphotericin
                                                                 # B's 5.3 BU bond is worth it)
            if q[2] > 1.05 and not _bridged_systems(rm):     # (still uneven: a stretched link set back where it fits;
                rm, q = _even_links(rm, quality, q, set(drop))   # a cage has its own perspective)
        rm, q = _square_rings(rm, quality, q, set(drop))     # (a ring or a branch turned 15 deg off square)
        _straight_cations(rm)
        if rm.GetRingInfo().NumRings() > 1:
            sysb = _bridged_systems(rm)
            if sysb:                                         # a curated template for the cage, when RDKit has one,
                rdDepictor.SetPreferCoordGen(False)          # is the drawing chemists know (morphinan, cubane...)
                plain = Chem.Mol(rm); rdDepictor.Compute2DCoords(plain)
                tm = Chem.Mol(rm); rdDepictor.Compute2DCoords(tm, useRingTemplates=True); rdDepictor.SetPreferCoordGen(True)
                pa, pb = plain.GetConformer().GetPositions(), tm.GetConformer().GetPositions()
                hit = [S_ for S_ in sysb if np.abs(pa[list(S_)] - pb[list(S_)]).max() > 1e-3]
                if hit: rm = tm
                P_ = rm.GetConformer().GetPositions()[:, :2]
                for S_ in sysb:                              # a cage drawn in perspective (a template, or RDKit's own
                    Sl = sorted(S_); E_ = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds()   # adamantane):
                                           if b.GetBeginAtomIdx() in S_ and b.GetEndAtomIdx() in S_]          # foreshortened
                    L_ = np.array([norm(P_[i] - P_[j]) for i, j in E_]); L_ = L_ / np.median(L_)   # bonds and sharp
                    nb_ = {frozenset(e) for e in E_}                                               # angles by design,
                    far = min([norm(P_[i] - P_[j]) / np.median([norm(P_[x] - P_[y]) for x, y in E_])   # but no atom on
                               for i, j in itertools.combinations(Sl, 2) if frozenset((i, j)) not in nb_] + [9])   # another
                    if (S_ in hit or L_.max() / L_.min() > 1.15) and L_.min() >= 0.5 and far >= 0.45: cage |= set(S_)
    if not cmap:
        _square_metals(rm)
        fr_ = Chem.GetMolFrags(rm)                           # a salt's parts RDKit sets under 1.6 BU apart (Et3O+ BF4-,
        if len(fr_) > 1:                                     # an ArN2+'s BF4- 0.8 BU off its N, PCC), or on one another:
            br_ = set().union(*_bridged_systems(rm))         # (each turned as it would stand alone first)
            if keep_ is None and not cage:
                for f in fr_:
                    if len(f) > 1 and not br_ & set(f): _house_pose(rm, clab, drop, part=f)
            P_ = rm.GetConformer().GetPositions()[:, :2]; fi = {i: k for k, f in enumerate(fr_) for i in f}   # side by side
            big = [i for i in range(len(P_)) if len(fr_[fi[i]]) > 3]   # (an ion of up to three atoms: _place_ions)
            hx = big and any(len(f) <= 3 and not sum(rm.GetAtomWithIdx(i).GetFormalCharge() for i in f) for f in fr_)
            if _frags_touch(rm) or hx or min([norm(P_[i] - P_[j]) for i, j in itertools.combinations(big, 2)
                                              if fi[i] != fi[j]] + [9]) < 2.4:   # (a neutral HCl, HBr, H2O of a salt
                _pack_row(rm, 2.6 if hx else 2.0)                                # or hydrate: on the line after it,
                                                                                 # clear of an OH there)
        if keep_ is not None:
            rm = _unskeleton(full, rm, keep_); clab, drop = clab0, drop0; cage = {keep_[i] for i in cage}
        if not cage and len(fr_) == 1 and not _bridged_systems(rm):
            aim = align[:3] if align and len(align) == 3 else None; qf = quality if keep_ is None else None
            _straight_chains(rm)
            best = _house_pose(rm, clab, drop, qf, aim)
            if qf and not rm.GetRingInfo().NumRings() and not any(_is_tm(A.GetAtomicNum()) for A in rm.GetAtoms()):
                alt = Chem.Mol(rm); rdDepictor.SetPreferCoordGen(False); rdDepictor.Compute2DCoords(alt); rdDepictor.SetPreferCoordGen(True)
                if rank(alt, quality(alt)) <= rank(rm, quality(rm)):   # an open chain: RDKit's own layout too, the one of
                    _straight_chains(alt); got = _house_pose(alt, clab, drop, qf, aim)        # the two that stands better (an aldol's, level)
                    if got[0] < best[0] or got[0] == best[0] and got[1] > best[1] + 0.05: rm = alt
    if tpl or not cmap and keep_ is None: _straight_chains(rm, set(cmap or ()) | cage)
    # a stereocentre at a ring fusion (three ring bonds and an H) shows that H on the wedge or hash, pointing out of the
    # notch opposite the fusion bond on a shorter bond (the steroid convention), rather than wedging a ring bond
    fus0 = [A.GetIdx() for A in rm.GetAtoms() if A.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED and A.GetTotalNumHs() == 1
            and A.GetDegree() == 3 and all(b.IsInRing() for b in A.GetBonds())]
    fus = [i for i in fus0 if _fh and i in _fh]               # (decided on a first build, in the final orientation)
    if fus:
        ri = rm.GetRingInfo(); cf0 = rm.GetConformer()
        P0 = np.array([[cf0.GetAtomPosition(i).x, cf0.GetAtomPosition(i).y] for i in range(rm.GetNumAtoms())])
        med = float(np.median([norm(P0[b.GetBeginAtomIdx()] - P0[b.GetEndAtomIdx()]) for b in rm.GetBonds()]))
        rh = Chem.AddHs(rm, onlyOnAtoms=fus); from rdkit.Geometry import Point3D; cfh = rh.GetConformer()
        for H in rh.GetAtoms():
            if H.GetIdx() < rm.GetNumAtoms(): continue
            c = H.GetNeighbors()[0].GetIdx(); A = rm.GetAtomWithIdx(c)
            fb = [b for b in A.GetBonds() if ri.NumBondRings(b.GetIdx()) >= 2]
            if fb: u = -unit(P0[fb[0].GetOtherAtomIdx(c)] - P0[c])
            else:
                v = -sum(unit(P0[n.GetIdx()] - P0[c]) for n in A.GetNeighbors()); u = unit(v) if norm(v) > 1e-6 else np.array([0.0, 1.0])
            q = P0[c] + u * 0.8 * med; cfh.SetAtomPosition(H.GetIdx(), Point3D(float(q[0]), float(q[1]), 0.0))
        fus_h = list(range(rm.GetNumAtoms(), rh.GetNumAtoms())); rm = rh
    else: fus_h = []
    Chem.Kekulize(rm, clearAromaticFlags=True)
    Chem.WedgeMolBonds(rm, rm.GetConformer())
    rev = _clear_wedges(rm, set((tpl or tfit)[0]) if tpl or tfit else (),   # (a wedge that left its centre as a T, moved)
                        unk=any(k in (tpl or tfit)[2] for k in _TUNK) if tpl or tfit else False)
    for ks in ([[h[k] for k in _TROP[tpl[2]]] for h in tpl[3]]   # a tropane's bridgeheads (C1, C5: ring
               if tpl and tpl[2] in _TROP else []):         # bonds and an H) carry their marks on the
        BD = Chem.BondDir                                   # N-bridge, a pinane's on its C6 bridge (wedged, in front), as
        for c in ks[1:3]:                                   # textbooks draw them, not on whichever ring bond RDKit picked
            A = rm.GetAtomWithIdx(c); b = rm.GetBondBetweenAtoms(c, ks[0])
            own = [x for x in A.GetBonds() if x.GetBondDir() in (BD.BEGINWEDGE, BD.BEGINDASH)   # (one _clear_wedges moved
                   and (x.GetBeginAtomIdx() == c) != (x.GetIdx() in rev)]                       # may run from its end)
            if A.GetDegree() != 3 or len(own) != 1 or own[0].GetIdx() == b.GetIdx(): continue
            own[0].SetBondDir(BD.NONE); rev.discard(own[0].GetIdx()); Chem.WedgeBond(b, c, rm.GetConformer())
            if b.GetBeginAtomIdx() != c: rev.add(b.GetIdx())
    for h, (i, j) in ((h, ij) for h in (tpl[3] if tpl else ()) for ij in _TMARK.get(tpl[2], ())):   # an orvinol's
        c, n = h[i], h[j]; BD = Chem.BondDir                # bridgeheads (C14, C6), in every copy of a salt, carry their
                                                            # marks on the 6,14-bridge (hashed: behind ring C), not on a
        b = rm.GetBondBetweenAtoms(c, n)                    # bond of ring B or C
        own = [x for x in rm.GetAtomWithIdx(c).GetBonds() if x.GetBondDir() in (BD.BEGINWEDGE, BD.BEGINDASH)
               and (x.GetBeginAtomIdx() == c) != (x.GetIdx() in rev)]
        if len(own) != 1 or own[0].GetIdx() == b.GetIdx(): continue
        own[0].SetBondDir(BD.NONE); rev.discard(own[0].GetIdx()); Chem.WedgeBond(b, c, rm.GetConformer())
        if b.GetBeginAtomIdx() != c: rev.add(b.GetIdx())
    _open_marks(rm, rev, set(cmap or ()) | cage)            # (a mark straight on from another bond: its branches turned)
    cf = rm.GetConformer()
    xy = np.array([[cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y] for i in range(rm.GetNumAtoms())])
    if rm.GetNumBonds():
        if cmap: xy /= 1.5
        else:                                               # (a template's cage keeps its own proportions: the scale comes
            bl = [norm(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()]) for b in rm.GetBonds()   # from the bonds outside it)
                  if not (b.GetBeginAtomIdx() in cage and b.GetEndAtomIdx() in cage)]
            xy /= np.median(bl or [norm(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()]) for b in rm.GetBonds()])
    m = Mol(); amap = {}
    for A in rm.GetAtoms():
        if A.GetIdx() in drop: continue
        s, h = A.GetSymbol(), A.GetTotalNumHs()
        lone = not any(x.GetIdx() not in drop for x in A.GetNeighbors())   # a carbon with no bonds: CH4, CH3, CH2
        lab = "R" if s == "*" else ("C" if s == "C" and not lone else s + ("H" if h == 1 else f"H{h}" if h else ""))
        if lone and h == 1 and not A.GetFormalCharge() and s in ("F", "Cl", "Br", "I"):
            lab = "H" + s                                   # a salt's HCl as written (stored ClH, drawn as typed)
        if A.GetIsotope() and s != "*": lab = _iso_label(s, A.GetIsotope(), h, A.GetDegree())   # D, ^{13}C: drawn
        if A.GetIdx() in clab: lab = clab[A.GetIdx()]
        if labels and A.GetIdx() in labels:
            lab = labels[A.GetIdx()]; deg = sum(1 for x in A.GetNeighbors() if x.GetIdx() not in drop)
            if deg > 1 + (A.GetFormalCharge() > 0 and A.GetSymbol() in ("N", "O", "S", "P", "Se")) and lab in ONE_BOND:   # e.g.
                                                           # "Me" on a ring carbon: the index is off (indices follow
                raise ValueError(f"labels={{{str_ix[A.GetIdx()]}: {lab!r}}}: atom {str_ix[A.GetIdx()]} ({A.GetSymbol()}) has {deg} bonds, "
                                 f"but {lab} is a one-bond group; atom indices follow the SMILES string from 0")   # the SMILES)
        a = m.atom(lab, xy[A.GetIdx()], name=A.GetIdx()); amap[A.GetIdx()] = a
        if A.HasProp("_bl_turned"): a.deliberate = True             # (turned off its bisector to make room: _even_links)
        a.charge = 0 if A.GetIdx() in clab else A.GetFormalCharge(); a.radical = A.GetNumRadicalElectrons() > 0
        if _nb_read(a, s, A.GetNumRadicalElectrons(), h):   # a carbene or nitrene: its two non-bonding electrons a pair (a
                                                           # nitrene's or an anion's own too;
            a.show = a.show or (lone and lab == "C")       # atomic carbon [C] two pairs, its C shown)
    BT, BS = Chem.BondType, Chem.BondStereo
    for B in rm.GetBonds():
        i, j = B.GetBeginAtomIdx(), B.GetEndAtomIdx()
        if i in drop or j in drop: continue
        if B.GetIdx() in rev: i, j = j, i
        t = B.GetBondType(); d = B.GetBondDir()
        sty = ("wedge" if d == Chem.BondDir.BEGINWEDGE else "hash" if d == Chem.BondDir.BEGINDASH
               else "dative" if t == BT.DATIVE else "plain")
        order = {BT.DOUBLE: 2, BT.TRIPLE: 3}.get(t, 1)
        bd = m.bond(amap[i], amap[j], order, sty); s_ = list(B.GetStereoAtoms())
        ez = {BS.STEREOE: "E", BS.STEREOZ: "Z", BS.STEREOTRANS: "trans", BS.STEREOCIS: "cis"}.get(B.GetStereo())
        if ez and len(s_) == 2 and all(k in amap for k in s_):   # the SMILES's E/Z (its two atoms trans for E), for
            bd._ez = (amap[s_[0]], amap[s_[1]], ez)              # check() to hold the drawing to
    for k, a in amap.items():                               # a skeletal carbon's H count, while its bonds and charge are
        if a.label == "C" and rm.GetAtomWithIdx(k).GetSymbol() == "C":   # as the SMILES has them: a lone pair or radical
            a._h0 = (rm.GetAtomWithIdx(k).GetTotalNumHs(), _bsum(m, a), a.charge)   # added there that leaves no room is a slip
    for k in cage:
        if k in amap: amap[k]._tmpl = "cage"
    for b in list(m.bonds):                                 # a substituent on a cage stands at the usual 1 BU (a template
        c, x = (b.a, b.b) if getattr(b.a, "_tmpl", None) == "cage" else (b.b, b.a)   # can leave it long)
        if getattr(c, "_tmpl", None) != "cage" or getattr(x, "_tmpl", None) == "cage" or (pins and x.name in pins): continue
        seen, todo = {x.uid}, [x]
        while todo:
            y = todo.pop()
            for z in m.nbrs(y):
                if z is not c and z.uid not in seen: seen.add(z.uid); todo.append(z)
        if any(getattr(z, "_tmpl", None) == "cage" for z in m.atoms if z.uid in seen): continue
        d = unit(x.xy - c.xy) * (1.0 - norm(x.xy - c.xy))
        for z in m.atoms:
            if z.uid in seen: z.xy = z.xy + d
        _cage_turn(m, c, x, seen)                           # (and turned off whatever it lands on)
    for b in m.bonds:
        if getattr(b.a, "_tmpl", None) == "cage" and getattr(b.b, "_tmpl", None) == "cage":
            b.free = True
            if pins and wedges is not True and b.style in ("wedge", "hash"):          # a perspective drawing's own
                rb = rm.GetBondBetweenAtoms(int(b.a.name), int(b.b.name))                # depth; wedges="exo" keeps
                if wedges != "exo" or (rb is not None and rb.IsInRing()): b.style = "plain"   # the substituents' wedges
            elif like is not None and not pins and b.style in ("wedge", "hash"):   # (a like= product's cage bond as
                ra, rb_ = (next((x for x in like.atoms if norm(x.xy - y.xy) < 0.15), None) for y in (b.a, b.b))   # its
                if ra and rb_ and getattr(like.find(ra, rb_), "style", None) == "plain" and not any(   # drawing has it;
                        x.a is ra and x.style in ("wedge", "hash") for x in like.bonds) and \
                        len(like.nbrs(ra)) == len(m.nbrs(b.a)): b.style = "plain"   # a centre the drawing marks on
                                                            # another bond keeps it, for _like_marks to move there:
                                                            # tropine like= tropinone, its N-bridge wedges; so does a
                                                            # new one: scopolamine's C6, C7 like= hyoscyamine)
    if pins and wedges is not True:                         # a pinned bridgehead drawn in perspective (its ring bonds
        def _head(x):                                       # all on one side, as camphor's): the cage carries its
            if x is None or int(x.name) not in pins: return False   # configuration and a wedge on its substituent says
            ra = rm.GetAtomWithIdx(int(x.name))                    # nothing more; a flat drawing's (taxol's C1) stays
            nb = [rb.GetOtherAtomIdx(ra.GetIdx()) for rb in ra.GetBonds() if rb.IsInRing() and rb.GetOtherAtomIdx(ra.GetIdx()) in pins]
            if len(nb) < 3: return False
            ds = sorted(ang(np.asarray(pins[j], float) - np.asarray(pins[int(x.name)], float)) % 360 for j in nb)
            return max(((ds[(i + 1) % len(ds)] - ds[i]) % 360) for i in range(len(ds))) >= 180
        for b in m.bonds:
            if b.style in ("wedge", "hash") and (_head(b.a) or _head(b.b)): b.style = "plain"
    turned = False
    if tpl and "bornane" in tpl[2]:                         # the bornane template's back bridge (camphor's C5-C6) a
        bk = {k for k in tpl[1] if sum(n.GetIdx() in tpl[0] for n in rm.GetAtomWithIdx(k).GetNeighbors()) == 2}   # wedge
        if any(b.style == "wedge" and b.b.name in bk and b.a.name not in bk for b in m.bonds): m.flip(); turned = True   # brings to the
                                                            # front: the mirror-image drawing, its marks hashes (the
                                                            # enantiomer drawn as textbooks draw it, C1 on the right)
    if tpl and tpl[2] in _TROP:                             # a tropane's N-bridge (a pinane's C6) hashed: the drawing
        ks = [tpl[3][0][k] for k in _TROP[tpl[2]]]          # turned over, the bridge wedged in front as textbooks have it
        if any(b.style == "hash" and b.a.name in ks[1:3] and b.b.name == ks[0] for b in m.bonds): m.flip(); turned = True
    if like is not None: _like_marks(m, like)               # a like= product's wedges on the bonds its drawing has them
    if tpl:                                                 # a template's gem-dimethyl standing inside a ring (a taxane's
        import matplotlib.path as _mp                       # C15, the bridge): plain, the pair reads as a cross of ring
        rs = [[amap[k].xy for k in r] for r in rm.GetRingInfo().AtomRings() if all(k in amap for k in r)]   # bonds, so
        for k in tpl[0]:                                    # it is drawn as textbooks draw it, the upper methyl (in the
            c = amap.get(k); me = [x for x in m.nbrs(c) if x.name in tpl[0] and x.label == "C" and len(m.nbrs(x)) == 1] if c else []
            if len(me) != 2 or any(m.find(c, x).style != "plain" for x in me) or not all(   # template's frame) on a
                    any(_mp.Path(r).contains_point(x.xy) for r in rs) for x in me): continue   # wedge, the lower on a hash
            for x, st in zip(sorted(me, key=lambda x: -tpl[0][x.name][1]), ("wedge", "hash")):
                e = m.find(c, x); e.style = st
                if e.a is not c: e.a, e.b = e.b, e.a
            for b in [b for b in m.bonds if b.b is c and b.style in ("wedge", "hash") and len(m.nbrs(b.a)) == 3]:
                x = b.a; alt = sorted((n for n in m.nbrs(x) if n is not c and m.find(x, n).style == "plain" and m.find(x, n).order == 1),
                                      key=lambda n: (rm.GetAtomWithIdx(n.name).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED,
                                                     getattr(n, "_tmpl", None) == "cage", n.name))   # (a 1 BU bond first)
                if not alt: continue                        # a mark from a stereocentre beside it (taxadiene's C1, its H
                e = m.find(x, alt[0]); e.style, b.style = b.style, "plain"   # unseen) goes on another of its bonds: the
                if e.a is not x: e.a, e.b = e.b, e.a        # same H down or up
    for c in m.atoms:                                       # a ring atom whose two exocyclic groups sit as a gem pair, one
        ex = [b for b in m.bonds if c in (b.a, b.b) and not m.ring_of(b)]   # wedged and one plain, can leave its three
        rb = [b for b in m.bonds if c in (b.a, b.b) and m.ring_of(b)]       # plain bonds within 180 deg (a small ring):
        sb = [b for b in ex if b.style in ("wedge", "hash") and b.a is c]   # the other one takes the opposite mark, as
        pl = [b for b in ex if b.style == "plain" and b.order == 1]         # IUPAC draws two exocyclic groups
        if len(ex) != 2 or len(rb) != 2 or len(sb) != 1 or len(pl) != 1: continue
        ds = sorted(ang((b.b if b.a is c else b.a).xy - c.xy) % 360 for b in rb + pl)
        if max((ds[(k + 1) % 3] - ds[k]) % 360 for k in range(3)) < 180 - 1e-6: continue
        x = pl[0].b if pl[0].a is c else pl[0].a
        m.bonds.remove(m.find(c, x)); m.bond(c, x, 1, "hash" if sb[0].style == "wedge" else "wedge")
    E = [(b.a.xy, b.b.xy, b) for b in m.bonds]
    if any(_seg_x(p0, p1, q0, q1) for (p0, p1, b1), (q0, q1, b2) in itertools.combinations(E, 2)
           if not {b1.a, b1.b} & {b2.a, b2.b}):            # bonds cross (a cage, a pinned perspective drawing): their
        Z = _depth(rm, xy)                                  # depths say which is in front, and that one stays whole
        if Z is not None and turned: Z = -Z                 # (the drawing turned over above: what was behind is in front)
        if Z is not None:
            for k, a in amap.items(): a.z = float(Z[k])
    if pins:                                                # a pinned centre drawn with no wedge (the perspective carries
        CW_ = Chem.ChiralType.CHI_TETRAHEDRAL_CW                # it) keeps the SMILES's configuration for export: its
        for k, a in amap.items():                           # neighbours in RDKit's order, CW or not, its H count and label
            A = rm.GetAtomWithIdx(k)                        # (to_rdkit uses it while all four are still so, and no mark)
            if A.GetChiralTag() not in (CW_, Chem.ChiralType.CHI_TETRAHEDRAL_CCW) or any(
                    b.a is a and b.style in ("wedge", "hash", "wavy") for b in m.bonds): continue
            nb = [amap.get(B.GetOtherAtomIdx(k)) for B in A.GetBonds()]
            if None not in nb: a._ktag = (tuple(n.uid for n in nb), A.GetChiralTag() == CW_, A.GetTotalNumHs(), a.label)
    for a in m.atoms:                                          # CH3OH, H2C=O, HC≡N, CO, CH3-MgBr: a carbon that is all there is beside
        nb = m.nbrs(a)                                         # one label is written out, never a bare line end
        if a.label == "C" and not a.show and a.name not in (labels or {}) and len(nb) == 1 and nb[0].drawn and nb[0].label != "H" \
                and m.nbrs(nb[0]) == [a]: a.label = _lone_c(a, _bsum(m, a)); a.show = a._pairc = True
    for a in m.atoms: a.mapno = maps.get(a.name) if isinstance(a.name, int) else None   # (before the pinned return)
    if pins and not (align or rotate or flip): return _string_order(m, str_ix, str_bd)   # (like= goes on: its fusion H's as the drawing it copies)
    if not cmap: _iso_face(m); _desc_face(m)                # (a ^{13}C label's bonds clear of its superscript, MgBr's of
                                                            # its g)
    if align:
        for k in (*align[:2], *align[3:4]):                # (a list as well as a tuple)
            if k not in amap:
                raise ValueError(f"from_smiles align: atom {str_ix[k] if 0 <= k < len(str_ix) else k} " + (f"is part of an abbreviation here ({clab[next(c for c in clab if k in _members(rm, c, drop))]})"
                                 if k in drop else "is not in the molecule") + "; name a drawn atom, or pass abbrev=False")
        i, j, deg = align[:3]; m.rotate(deg - ang(amap[j].xy - amap[i].xy))
        if len(align) > 3 and cross(dirv(deg), amap[align[3]].xy - amap[i].xy) < 0:   # atom k to the left of i->j
            m.rotate(-deg); m.flip(vertical=True); m.rotate(deg)
    if rotate: m.rotate(rotate)
    if flip: m.flip()
    if _fh is None and fus0:                                  # ring-fusion stereocentres drawn as in the textbooks (one bond
        ok, hq = [], []                                       # near vertical, the others at 120 deg): rebuilt with their H
        for i in fus0:
            if i not in amap: continue
            c = amap[i]; ts = sorted(ang(n.xy - c.xy) % 360 for n in m.nbrs(c))
            if len(ts) != 3: continue
            if min(min(abs(adiff(t, 90)), abs(adiff(t, 270))) for t in ts) > 12: continue
            tv = min(ts, key=lambda t: min(abs(adiff(t, 90)), abs(adiff(t, 270))))
            o1, o2 = [t for t in ts if t != tv][:2]; a_ = (o2 - o1) % 360          # the arc between the other two bonds,
            g0, w0 = (o2, 360 - a_) if (tv - o1) % 360 < a_ else (o1, a_)          # across from the vertical one: wide
            if w0 < 110: continue                                                  # enough for the H (6/6, 5/7, 4/7)
            q = c.xy + dirv(g0 + w0 / 2) * FUSION_H           # where the H would stand: clear of every other atom and of
            if all(norm(q - x.xy) >= 0.8 for x in m.atoms if x is not c and x not in m.nbrs(c)) and all(norm(q - p) >= 0.8 for p in hq):
                ok.append(i); hq.append(q)                    # the H's already taken (two pointing into one ring)
        if ok:
            return from_smiles(*given, _fh=set(ok))
    for k in fus_h:                                           # the ring-fusion H stands straight up or down, opposite the
        if k not in amap: continue                            # centre's most nearly vertical bond (the steroid drawing)
        h = amap[k]; c = m.nbrs(h)[0]; ns = [n for n in m.nbrs(c) if n is not h]
        ts = sorted(ang(n.xy - c.xy) % 360 for n in ns); gaps = [((ts[(i + 1) % 3] - ts[i]) % 360, ts[i]) for i in range(3)]
        v = min(ns, key=lambda n: min(abs(adiff(ang(n.xy - c.xy), 90)), abs(adiff(ang(n.xy - c.xy), 270))))
        tv = ang(v.xy - c.xy) % 360                           # H across from the most vertical bond, in the middle of the
        g, t0 = next(((g, t0) for g, t0 in gaps if abs(adiff(t0, tv)) > 1 and abs(adiff((t0 + g) % 360, tv)) > 1),
                     max(gaps))                               # gap between the other two (straight up on a 6/6 fusion)
        t = (t0 + g / 2) % 360                                # the free sector's middle; within 15 deg of vertical it
        for v_ in (90.0, 270.0):                              # is drawn vertical (a 6/5 fusion's sector leans a few deg)
            if abs(adiff(t, v_)) <= 15: t = v_
        h.xy = c.xy + dirv(t) * FUSION_H; m.find(c, h).free = True   # shorter than a bond, so it fits inside a ring
    _place_ions(m); _relieve_labels(m, turn=like is None and not pins)
    for b in m.bonds: b._smiles = True                      # (check() then knows a stretched bond is RDKit's layout)
    return _string_order(m, str_ix, str_bd).move(*(np.array(at, float) - m.center()))
def _string_order(m, ix, bonds):
    """Atoms named by their index in the SMILES as written; atoms and bonds listed (and plain bonds running) as there."""
    for a in m.atoms:
        if a.name < len(ix): a.name = ix[a.name]
    m.atoms.sort(key=lambda a: a.name); at = {frozenset(e): (k, e[0]) for k, e in enumerate(bonds)}
    m.bonds.sort(key=lambda b: at.get(frozenset((b.a.name, b.b.name)), (len(bonds),))[0])
    for b in m.bonds:
        e = at.get(frozenset((b.a.name, b.b.name)))
        if e and b.a.name != e[1] and b.style == "plain" and b.side is None: b.a, b.b = b.b, b.a
    return m
FUSION_H = 0.9    # BU from a ring-fusion centre to its H: about half a bond shows past the H's letter


def _tmpl_groups(rm, pos, per, heads=()):
    """Where from_smiles starts the lone group on a flat template's atom with three template bonds (a steroid's C18 and
    C19, dexamethasone's 9a-F): opposite the atom's most nearly upright bond, as a fusion H stands, where RDKit's coordMap
    layout can put it inside a ring. A perspective template (per: morphinan, bornane) keeps RDKit's placement, but
    for a ring fused or spiro on it (camphorsultam's, an epoxide, a pinanediol ester's, a spirohydantoin), the group
    beside one, a one-atom group on an atom with three template bonds (metopon's 5-Me), and a lone group on an atom of
    heads with three template bonds (a tropane's C1 and C5: calystegine's 1-OH; a taxane's 1-OH), set in the middle of
    its widest gap."""
    out = {}
    for c in heads:                                         # (RDKit can lay it between two ring bonds, 23 deg from
        fr = [n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() not in pos]   # one, and the mark
        sp = len(fr) == 2 and rm.GetBondBetweenAtoms(*fr) is not None   # (or a spiro three-ring's two atoms, as a
        if not (sp or len(fr) == 1 and not rm.GetBondBetweenAtoms(c, fr[0]).IsInRing()) or rm.GetAtomWithIdx(c).GetDegree() \
                != 4 or 4 - len(fr) != 3 - sp: continue                    # 1 BU triangle there: a baccatin
        ts = sorted(ang(np.subtract(pos[n.GetIdx()], pos[c])) % 360 for n in rm.GetAtomWithIdx(c).GetNeighbors()   # I's
                    if n.GetIdx() in pos)                                       # 4,20-epoxide; the mark chosen on
        g, t0 = max(((ts[(i + 1) % len(ts)] - ts[i]) % 360 or 360, ts[i]) for i in range(len(ts)))   # RDKit's layout
        for k, x in enumerate(fr): out[x] = tuple(np.add(pos[c], dirv(t0 + g / 2 + (30 - 60 * k if sp else 0))))   # can read
                                                                                                     # as ambiguous)
    cen = [(np.mean([pos[k] for k in r], 0), len(r)) for r in rm.GetRingInfo().AtomRings() if all(k in pos for k in r)]
    for c, p in (() if per else pos.items()):
        nb = [n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors()]; fr = [k for k in nb if k not in pos]
        if len(nb) == 4 and len(fr) == 1 and not rm.GetBondBetweenAtoms(c, fr[0]).IsInRing():
            us = sorted((unit(np.subtract(pos[k], p)) for k in nb if k != fr[0]), key=lambda u: abs(u[0]))
            q = np.subtract(p, us[0]); A = rm.GetAtomWithIdx(fr[0])   # (a carbon group that would stand in a ring's
            if min([norm(q - z) for z, n in cen if A.GetDegree() > 1 or A.GetSymbol() == "C" and n < 6] or [9]) < 0.5:   # middle
                q = max((np.subtract(p, u) for u in us[1:]), key=lambda q: min(norm(q - np.asarray(v)) for v in pos.values()))
            elif min(abs(adiff(ang(q - p), ang(u))) for u in us[1:]) < 55:   # (opposite a bond off upright, under 55 deg
                o1, o2 = sorted(ang(u) % 360 for u in us[1:])               # from another: hopane's 28-methyl, in the
                t = (o1 + o2) / 2 + (180 if o2 - o1 > 180 else 0)            # middle of the gap there instead)
                q = np.add(p, dirv(t))
            out[fr[0]] = tuple(q)                           # goes opposite another bond: oleanolic acid's CO2H, and a
                                                            # methyl so in a five-ring, lupeol's 28-methyl; a lone atom
                                                            # stands there as a fusion H would, a 9a-F in ring B, an
                                                            # oleanane's 26-methyl in ring C)
            nx = [n.GetIdx() for n in rm.GetAtomWithIdx(fr[0]).GetNeighbors() if n.GetIdx() != c]
            if len(nx) == 1:                                # a chain's next atom (a 13-ethyl's CH3) bends over the ring
                d = np.subtract(out[fr[0]], p)              # neighbour with fewer groups (C12, not C17 and its ethynyl)
                sd = [(min(norm(np.add(out[fr[0]], rotv(d, 60 if cross(d, np.subtract(pos[k], p)) > 0 else -60)) - v)   # (not
                           for v in np.array(list(pos.values()), float)) < 0.5, len(rm.GetAtomWithIdx(k).GetNeighbors()), k)   # onto
                      for k in nb if abs(cross(d, np.subtract(pos.get(k, p), p))) > 0.3]                  # a template atom)
                t = 60 if sd and cross(d, np.subtract(pos[min(sd)[2]], p)) > 0 else -60
                out[nx[0]] = tuple(np.add(out[fr[0]], rotv(d, t)))
                k2 = min(sd)[2] if sd else None             # that neighbour's own lone group (ouabain's 1b-OH under its
                sb = [n.GetIdx() for n in rm.GetAtomWithIdx(k2).GetNeighbors() if n.GetIdx() not in pos] if sd else []   # 19-OH)
                if len(sb) == 1 and sb[0] not in out and not rm.GetBondBetweenAtoms(k2, sb[0]).IsInRing():   # takes the
                    P2 = np.asarray(pos[k2]); Q = [np.asarray(v) for v in [*pos.values(), *out.values()]]   # middle of a
                    ts = sorted(ang(np.subtract(v, P2)) % 360 for v in [out[nx[0]]] + [pos[n.GetIdx()]   # gap clear of
                                for n in rm.GetAtomWithIdx(k2).GetNeighbors() if n.GetIdx() in pos])     # them all
                    out[sb[0]] = tuple(max((P2 + dirv(ts[i] + ((ts[(i + 1) % len(ts)] - ts[i]) % 360 or 360) / 2) for i in range(len(ts))),
                                           key=lambda q: min(norm(q - v) for v in Q)))
    for r in rm.GetRingInfo().AtomRings():                  # a ring the template closes on three of its atoms or more
        fr = [k for k in r if k not in pos]                 # (camphorsultam's sultam on C10, C1 and C2): its two or three
        if not 2 <= len(fr) <= 3 or len(r) - len(fr) < (2 if per else 3):   # other atoms on a regular arc, away from
            continue                                        # the template, where RDKit's layout round the pins stretched
                                                            # it to 3 BU (on a perspective template also a ring fused on
                                                            # one of its bonds: a pinanediol ester's, bent otherwise)
        i = next(j for j in range(len(r)) if r[j] in pos and r[(j + 1) % len(r)] not in pos)
        if {r[(i + 1 + j) % len(r)] for j in range(len(fr))} != set(fr): continue   # (one run of free atoms)
        k = len(fr); a, b = (np.array(pos[r[(i + j) % len(r)]], float) for j in (0, k + 1)); d = norm(b - a); M = (a + b) / 2
        lo, hi = max(d, 1.0) / 2, 50.0
        for _ in range(60):                                 # the radius that fits k + 1 unit chords and the chord ab
            R = (lo + hi) / 2; t = 2 * (k + 1) * np.arcsin(min(1, 0.5 / R)) + 2 * np.arcsin(min(1, d / 2 / R))
            lo, hi = (R, hi) if t > 2 * np.pi else (lo, R)
        n = rotv(unit(b - a), 90)
        ref = [pos[x] for x in r if x in pos]                # (n: towards the free side, away from the template ring
        if len(ref) == 2: ref = next(([pos[x] for x in g] for g in rm.GetRingInfo().AtomRings() if len(g) > 3   # on
                                      and all(x in pos for x in g) and sum(x in r for x in g) == 2), ref)      # that bond)
        if n @ (np.mean(ref, 0) - M) > 0: n = -n
        ph = 2 * np.arcsin(min(1, 0.5 / R)); z = M + n * np.sqrt(max(R * R - d * d / 4, 0)) * (1 if (k + 1) * ph > np.pi else -1)
        sg = 1 if cross(a - z, n) > 0 else -1
        for j, x in enumerate([r[(i + 1 + j) % len(r)] for j in range(k)]):
            out[x] = tuple(z + rotv(a - z, sg * np.degrees(ph) * (j + 1)))
    for r in (rm.GetRingInfo().AtomRings() if per else ()):   # a ring spiro on a perspective template's atom with two
        inn = [k for k in r if k in pos]                    # template bonds (a 6-spirohydantoin): regular, centred on
        if len(inn) != 1 or any(k in out for k in r): continue   # the exterior bisector of those bonds, where RDKit's
        c = inn[0]; tn = [n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() in pos]   # layout
        if len(tn) != 2 or rm.GetAtomWithIdx(c).GetDegree() != 4: continue                              # stretches it
        u = -(unit(np.subtract(pos[tn[0]], pos[c])) + unit(np.subtract(pos[tn[1]], pos[c])))             # across the
        if norm(u) < 1e-6: continue                                                                      # cage
        n = len(r); R = 0.5 / np.sin(np.pi / n); z = np.add(pos[c], unit(u) * R); i = r.index(c)
        for j in range(1, n): out[r[(i + j) % n]] = tuple(z + rotv(np.subtract(pos[c], z), 360.0 * j / n))
    for r in rm.GetRingInfo().AtomRings():                  # an epoxide on a template ring bond whose place outside
        Q = {**pos, **out}                                  # the ring a group already takes is drawn inside it
        if len(r) != 3 or sum(k in Q for k in r) != 2 or per and all(k in per for k in r if k in Q): continue   # (eplerenone's
        x = next(k for k in r if k not in Q); a, b = (np.array(Q[k], float) for k in r if k in Q)   # 9a,11a-epoxide under
        rg = next((g for g in rm.GetRingInfo().AtomRings() if len(g) > 3 and all(k in Q for k in g)   # C19); one on a ring
                   and sum(k in r for k in g) == 2), None)                                     # closed above (the Davis
        if rg is None: continue                                                                # oxaziridine's N=C2)
        mid = (a + b) / 2; n = rotv(unit(b - a), 90) * 0.866                                   # stands outside it
        if n @ (np.mean([Q[k] for k in rg], 0) - mid) > 0: n = -n
        if min(norm(mid + n - np.array(v, float)) for v in Q.values()) < 0.5: out[x] = tuple(mid - n)
        elif per or any(k in out for k in r): out[x] = tuple(mid + n)
    import matplotlib.path as _mp; rr_ = [r for r in rm.GetRingInfo().AtomRings() if all(k in pos for k in r)]
    for c in (sorted(pos) if per else ()):                  # a perspective template's atom with three template bonds:
        nb = [n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors()]  # its lone group in the middle of its widest
        fr = [k for k in nb if k not in pos and k not in out]           # gap, where RDKit can lay it in a ring
        if len(nb) != 4 or len(fr) != 1 or sum(k in pos for k in nb) != 3 or rm.GetAtomWithIdx(fr[0]).GetDegree() > 1:
            continue                                                    # (metopon's 5-Me
        ts = sorted(ang(np.subtract(pos[k], pos[c])) % 360 for k in nb if k in pos)                # in ring C)
        g, t0 = max(((ts[(i + 1) % len(ts)] - ts[i]) % 360 or 360, ts[i]) for i in range(len(ts)))
        q = np.add(pos[c], dirv(t0 + g / 2))               # (not at a flat centre, nor inside a template ring or
        if g >= 140 and not any(_mp.Path(np.array([pos[k] for k in r_])).contains_point(q) for r_ in rr_) and \
                min(norm(q - np.asarray(v)) for k, v in pos.items() if k != c) >= 0.7: out[fr[0]] = tuple(q)   # by its atoms)
    for c in (sorted(pos) if per and out else ()):          # a perspective template's atom whose ring fused on it (an
        Q = {**pos, **out}; nb = [n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors()]   # epoxide, a boronate) is
        fr = [k for k in nb if k not in Q]                  # placed above: its one other group in the middle of its widest
        if len(fr) != 1 or not any(k in out for k in nb) or rm.GetBondBetweenAtoms(c, fr[0]).IsInRing(): continue   # gap,
        ts = sorted(ang(np.subtract(Q[k], Q[c])) % 360 for k in nb if k in Q)   # where RDKit could lay it inside the
        g, t0 = max(((ts[(i + 1) % len(ts)] - ts[i]) % 360 or 360, ts[i]) for i in range(len(ts)))
        out[fr[0]] = tuple(np.add(Q[c], dirv(t0 + g / 2)))   # ring (a pinane oxide's 2-Me)
    for r in (rm.GetRingInfo().AtomRings() if per else ()):   # a three-ring spiro on a perspective template's ring atom
        Q = {**pos, **out}; cs = [k for k in r if k in Q]   # (2,10-epoxypinane's oxirane): an equilateral triangle
        if len(r) != 3 or len(cs) != 1 or any(k in out for k in r): continue   # outside, astride the atom's exterior
        nb = [n.GetIdx() for n in rm.GetAtomWithIdx(cs[0]).GetNeighbors() if n.GetIdx() in pos]   # bisector (RDKit
        if len(nb) != 2: continue                           # squashed it)
        t = ang(sum(unit(np.subtract(Q[cs[0]], Q[k])) for k in nb))
        for k, d in zip((k for k in r if k != cs[0]), (-30, 30)): out[k] = tuple(np.add(Q[cs[0]], dirv(t + d)))
    return out
def _cage_turn(m, c, x, B):
    """A free branch (atom uids B, from x) on a perspective template's atom c, brought in to 1 BU, that lands under
    check()'s TOUCH from another atom or on a bond (a 16-Me on the orvinol's C20 OH): turned as a whole round c within
    its gap between c's other bonds, to the clear place nearest where it was, at least 55 deg from them (the gap is
    kept, so a wedge on it still means what it did)."""
    br = [z for z in m.atoms if z.uid in B]; rest = [z for z in m.atoms if z.uid not in B and z is not c]
    E = [(b.a, b.b) for b in m.bonds]
    def seg(q, a, b):
        t = float(np.clip((q - a) @ (b - a) / max((b - a) @ (b - a), 1e-9), 0, 1)); return norm(q - (a + t * (b - a)))
    def bad():
        if any(norm(y.xy - z.xy) < TOUCH for y in br for z in rest): return True
        return any(seg(z.xy, a.xy, b.xy) < 0.2 for a, b in E if a.uid in B or b.uid in B for z in rest if z not in (a, b)) or \
            any(seg(y.xy, a.xy, b.xy) < 0.2 for a, b in E if a.uid not in B and b.uid not in B for y in br if y not in (a, b))
    if not bad(): return
    os_ = [ang(n.xy - c.xy) for n in m.nbrs(c) if n is not x]; t0 = ang(x.xy - c.xy)
    if not os_: return
    lo = max((adiff(o, t0) for o in os_ if adiff(o, t0) < 0), default=-180.0)   # the gap round x's bond: to the nearest
    hi = min((adiff(o, t0) for o in os_ if adiff(o, t0) > 0), default=180.0)    # other bond on each side
    old = {z.uid: z.xy.copy() for z in br}
    for s in sorted(range(int(lo) + 55, int(hi) - 54, 5), key=abs):
        for z in br: z.xy = c.xy + rotv(old[z.uid] - c.xy, s)
        if not bad(): return
    for z in br: z.xy = old[z.uid]
def _tmpl_clear(rm, fixed):
    """A free branch that RDKit lays onto a flat template's pinned atoms (budesonide's C20=O onto the C18 methyl), or
    under check()'s 55 deg from another bond at the template atom it hangs from, is flipped over its bond or, failing
    that, turned as a whole round that atom within its gap between the atom's other bonds and the pinned atoms near it,
    to the clear place farthest in angle from the atom's other bonds; kept only if that clears it."""
    cf = rm.GetConformer(); P = cf.GetPositions()[:, :2]
    L0 = float(np.median([norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]) for b in rm.GetBonds()]))
    def hit(B):                                             # a pinned atom nearer an atom of B than check()'s TOUCH, or on a
        for x in fixed:                                     # bond as check() sees it (a C=O's second line 0.18 BU off it)
            for y in B:
                if rm.GetBondBetweenAtoms(x, y) is None and norm(P[x] - P[y]) < TOUCH * L0: return True
                for z in B:
                    bd = rm.GetBondBetweenAtoms(y, z) if y < z and x not in (y, z) else None
                    if bd is not None:
                        a, b = P[y], P[z]; t = np.clip((P[x] - a) @ (b - a) / ((b - a) @ (b - a)), 0, 1)
                        if norm(P[x] - (a + t * (b - a))) < (0.15 + 0.18 * (bd.GetBondTypeAsDouble() > 1)) * L0: return True
        return False
    def tight(c, x):                                        # its bond under check()'s 55 deg from another at c
        return any(abs(adiff(ang(P[x] - P[c]), ang(P[n.GetIdx()] - P[c]))) < 55 for n in rm.GetAtomWithIdx(c).GetNeighbors()
                   if n.GetIdx() != x)
    for c in sorted(fixed):
        for x in [n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() not in fixed]:
            B, todo = {x}, [x]
            while todo:
                for n in rm.GetAtomWithIdx(todo.pop()).GetNeighbors():
                    if n.GetIdx() != c and n.GetIdx() not in B: B.add(n.GetIdx()); todo.append(n.GetIdx())
            if B & fixed or not (hit(B) or tight(c, x)): continue
            old = P.copy(); u = unit(P[x] - P[c])           # first flipped over its own bond (a C20=O swapped with its
            if not rm.GetBondBetweenAtoms(c, x).IsInRing():  # CH2OH: no bond angle changes; not a spiro ring) ...
                for y in B: v = P[y] - P[c]; P[y] = P[c] + 2 * (v @ u) * u - v
                if not hit(B) and not tight(c, x): continue
                P[:] = old
            ts = sorted({ang(P[k] - P[c]) % 360 for k in fixed | {n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors()}
                         if k not in B and k != c and norm(P[k] - P[c]) < 1.6 * L0})
            if not ts: continue
            t = ang(P[x] - P[c]) % 360               # (the gap it lies in, not one inside a ring)
            g, t0 = next(((ts[(i + 1) % len(ts)] - ts[i]) % 360 or 360, ts[i]) for i in range(len(ts))
                         if (t - ts[i]) % 360 < ((ts[(i + 1) % len(ts)] - ts[i]) % 360 or 360))
            def spread():                                   # its bond's angle to the nearest other bond at c
                return min([abs(adiff(ang(P[x] - P[c]), ang(P[n.GetIdx()] - P[c])))
                            for n in rm.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() != x] or [360])
            s0, was, best = spread(), hit(B), None          # (the same clear place however the SMILES is written:
            fl = old.copy()                                 # budesonide's C20 below C18, not 45 deg from the ring O;
            for y in B: v = old[y] - old[c]; fl[y] = old[c] + 2 * (v @ u) * u - v   # the branch either way round)
            for f, Q in enumerate((old, fl) if not rm.GetBondBetweenAtoms(c, x).IsInRing() else (old,)):
                for k in range(1, 40):
                    R = rotv(np.eye(2)[0], t0 + g * k / 40 - ang(Q[x] - Q[c])); M = np.array([[R[0], -R[1]], [R[1], R[0]]])
                    for y in B: P[y] = P[c] + M @ (Q[y] - Q[c])
                    if not hit(B) and (best is None or (round(spread()), -f, -abs(k - 20)) > best[0]):
                        best = ((round(spread()), -f, -abs(k - 20)), P.copy())
            P[:] = best[1] if best and (was or best[0][0] > s0) else old
    for k in range(rm.GetNumAtoms()): cf.SetAtomPosition(k, (float(P[k][0]), float(P[k][1]), 0.0))
def _like_map(rm, ref):
    """{atom index in rm: (x, y) in BU} for the atoms rm shares with the drawn Mol `ref` (maximum common substructure,
    elements matched, any bond orders, rings to rings), at their coordinates in `ref`; None if under 3 atoms match.
    A label read as its atoms (Ar as phenyl) counts only where drawn: matched with and without its hidden atoms, the
    match holding more drawn atoms wins (a benzyl product's ring not on the core's Ar, its CH(OH)Me left off the core)."""
    from rdkit import Chem
    rr, idx = to_rdkit(ref); out = _like_map1(rm, ref, rr, idx)
    hid = sorted(set(range(rr.GetNumAtoms())) - set(idx.values()), reverse=True)
    if hid:
        rw = Chem.RWMol(rr)
        for k in hid: rw.RemoveAtom(k)
        for A in rw.GetAtoms(): A.SetNoImplicit(True)
        r2 = rw.GetMol(); r2.UpdatePropertyCache(False); Chem.FastFindRings(r2)
        for x in list(r2.GetAtoms()) + list(r2.GetBonds()):
            if not x.IsInRing(): x.SetIsAromatic(False)
        new = {i: k for k, i in enumerate(sorted(idx.values()))}   # (an atom that bore a hidden one still has a group)
        ext = {new[i] for i in idx.values() if any(n.GetIdx() in hid for n in rr.GetAtomWithIdx(i).GetNeighbors())}
        o2 = _like_map1(rm, ref, r2, {u: new[i] for u, i in idx.items()}, ext)
        if o2 and len(o2) > len(out or ()): out = o2
    return out
def _like_map1(rm, ref, rr, idx, ext=()):
    from rdkit import Chem
    from rdkit.Chem import rdFMCS
    inv = {v: k for k, v in idx.items()}
    res = rdFMCS.FindMCS([rr, rm], timeout=20, atomCompare=rdFMCS.AtomCompare.CompareElements,
                         bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True, completeRingsOnly=True)
    if not res.smartsString or res.numAtoms < 3: return None
    q = Chem.MolFromSmarts(res.smartsString)
    A_ = rr.GetSubstructMatches(q, uniquify=True, maxMatches=20); B_ = rm.GetSubstructMatches(q, uniquify=False, maxMatches=200)
    if not A_ or not B_: return None
    qb = [(bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()) for bd in q.GetBonds()]
    def agree(ab):                                          # of the ways the shared part sits in each, the pair whose bond
        a, b = ab; n = 0                                    # orders agree most: I-CH2... onto I-CH2..., not onto the
        for x, y in qb:                                     # vinyl iodide at the other end
            b1, b2 = rr.GetBondBetweenAtoms(a[x], a[y]), rm.GetBondBetweenAtoms(b[x], b[y])
            n += b1 is not None and b2 is not None and b1.GetBondType() == b2.GetBondType()
        return n
    byuid = {x.uid: x for x in ref.atoms}; shut = set()
    for i, u in inv.items():                                # drawn atoms with bonds all round (no gap of 180 deg)
        ts = sorted(ang(n.xy - byuid[u].xy) % 360 for n in ref.nbrs(byuid[u]))
        if len(ts) > 2 and max((ts[(k + 1) % len(ts)] - ts[k]) % 360 for k in range(len(ts))) < 180: shut.add(i)
    flt = set(ext)                                          # a floating substituent's ring (R on any position) has a group
    for p in ref.atoms:                                     # on every atom
        e = getattr(p, "_float", None); rg = ref.ring_of(ref.find(*e)) if e and ref.find(*e) is not None else None
        flt |= {idx[x.uid] for x in rg or () if x.uid in idx}
    def key(ab):                                            # and of those, the one that sets no atom gaining a group on
        a, b = ab; sa, sb = set(a), set(b)                  # one of them (a cubane's acid on an outer corner, not on the
        out_ = lambda M, k, S_: (M is rr and k in flt) or any(n.GetIdx() not in S_ for n in M.GetAtomWithIdx(k).GetNeighbors())
        gr = {k for r in rr.GetRingInfo().AtomRings() if any(out_(rr, i, sa) for i in r) for k in r}
        return agree(ab), -sum(i in shut and rm.GetAtomWithIdx(j).GetDegree() > rr.GetAtomWithIdx(i).GetDegree()
                               for i, j in zip(*ab)), \
            sum(out_(rr, i, sa) and out_(rm, j, sb) for i, j in zip(a, b)), \
            -sum(out_(rm, j, sb) and not out_(rr, i, sa) for i, j in zip(a, b)), \
            sum(i in gr and out_(rm, j, sb) for i, j in zip(a, b)), \
            sum(rr.GetAtomWithIdx(i).GetTotalNumHs() == rm.GetAtomWithIdx(j).GetTotalNumHs() for i, j in zip(a, b))
                                                            # hidden one in the middle of the cube; a group swapped for
                                                            # another, PhBr to PhB(OH)2, stays where it was), then the
                                                            # one whose groups sit where the drawing has groups (a
                                                            # 4-MeO-biphenyl's OMe where 4-Me-biphenyl has its Me), the
                                                            # fewest where it has none (a scope core's bare phenyl on
                                                            # the product's phenyl, not on its anisyl), then on a ring
                                                            # that has groups (a 3-Br on the 4-OMe drawing's ring too),
                                                            # then CH3 on CH3 (ArCOMe like= ArCHMeCO2H)
    a, b = max(((a, b) for a in A_ for b in B_), key=key)
    out = {j: tuple(byuid[inv[i]].xy) for i, j in zip(a, b) if i in inv}
    # an atom that gains substituents up to four bonds (a ring carbon becoming a gem pair, a chain carbon a cross), or
    # whose chain becomes a ring (a Robinson annulation's quaternary carbon), must not keep its old substituent pinned
    # where it stood: that branch is laid out afresh with the new one or round the new ring
    nr = lambda M, k: sum(bd.IsInRing() for bd in M.GetAtomWithIdx(k).GetBonds())
    for i, j in zip(a, b):
        if j not in out or i not in inv: continue
        A = rm.GetAtomWithIdx(j); deg = A.GetDegree()       # (bonds counted on the reference read out: a CF3 label is
        if (deg < 4 or deg <= rr.GetAtomWithIdx(i).GetDegree()) and nr(rm, j) <= nr(rr, i): continue   # a carbon with four)
        if rr.GetAtomWithIdx(i).GetDegree() <= 1: continue  # (an end atom, CH3 to CF3, has no old group: only its bond in)
        ring = A.IsInRing()
        brs = []
        for nb in A.GetNeighbors():
            k = nb.GetIdx(); bd = rm.GetBondBetweenAtoms(j, k)
            if k not in out or bd.IsInRing(): continue
            seen, todo = {k}, [k]
            while todo:
                x = todo.pop()
                for y in rm.GetAtomWithIdx(x).GetNeighbors():
                    if y.GetIdx() != j and y.GetIdx() not in seen: seen.add(y.GetIdx()); todo.append(y.GetIdx())
            brs.append(seen)
        if not ring and brs: brs = [min(brs, key=len)]
        for br in brs:
            for x in br: out.pop(x, None)
    # one that loses a group (a tertiary alcohol's carbon becoming an alkene's, a cross becoming three bonds) must not
    # keep the rest where the cross had them (a T): its groups off the ring, or all but the largest, are laid out afresh
    for i, j in zip(a, b):
        if j not in out or i not in inv: continue
        A = rm.GetAtomWithIdx(j)
        if A.GetDegree() != 3 or rr.GetAtomWithIdx(i).GetDegree() <= 3: continue
        ks = [nb.GetIdx() for nb in A.GetNeighbors()]
        if not all(k in out for k in ks): continue
        t = sorted(ang(np.subtract(out[k], out[j])) % 360 for k in ks)
        if all(100 <= (t[(q + 1) % 3] - t[q]) % 360 <= 140 for q in range(3)): continue
        brs = []
        for k in ks:
            if rm.GetBondBetweenAtoms(j, k).IsInRing(): continue
            seen, todo = {k}, [k]
            while todo:
                x = todo.pop()
                for y in rm.GetAtomWithIdx(x).GetNeighbors():
                    if y.GetIdx() != j and y.GetIdx() not in seen: seen.add(y.GetIdx()); todo.append(y.GetIdx())
            brs.append(seen)
        if not A.IsInRing() and brs: brs.remove(max(brs, key=len))
        for br in brs:
            for x in br: out.pop(x, None)
    return out if len(out) >= 3 else None


__all__ = [n for n in list(globals()) if not n.startswith("__")]   # every name, for the other parts
