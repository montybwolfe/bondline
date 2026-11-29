"""bondline engine: structures from SMILES. Groups contracted into labels (CONTRACT_*, _contract_plan), the
layout second opinion and placement helpers (_layout_bad ... _relieve_labels), curated skeleton layouts
(TEMPLATES, _template_map, where a template's groups go: _tmpl_groups, _tmpl_clear), from_smiles, and what a
like= product shares with its reference (_like_marks, _like_map)."""
# Part of the bondline engine (see __init__.py): the package's modules share one namespace, so names
# defined in any of them are visible here at call time, as in a single module.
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
KEEP_BONDS = {"NMe", "NBoc"}                                  # labels whose atom keeps its other bonds (ring bonds)
def _contract_plan(rm, abbrev, keep=()):
    """{label atom index: label} and the indices to drop, for the groups of `abbrev` ('auto', True, False/None, or a list
    of names; a name no table has is reported, its group left drawn out) found in rm. A group contracts only if it
    hangs from the rest by one single bond from its label atom and is not the whole molecule; groups are tried in the
    tables' order, each before any smaller group inside it (NHBoc before CO2tBu, OMOM before OMe, Bn before Ph, a listed
    MOM, PMB or PMP before OMe; CO2Me before OBz keeps a methyl benzoate's ring drawn), and never overlap. A group
    holding an atom of `keep` (one the user labels) or an isotope (13C, 18O, 15N) stays drawn out. A lone methyl left
    over goes into the label (MeMgBr, not a stub of bond) if the user did not label it and the label reads back as the molecule."""
    from rdkit import Chem
    if not abbrev: return {}, set()
    if isinstance(abbrev, str) and abbrev != "auto":
        raise ValueError(f"from_smiles abbrev={abbrev!r}: give 'auto', True, False or a list of names (abbrev=[{abbrev!r}])")
    names = {g[0] for g in CONTRACT_AUTO + CONTRACT_MORE + CONTRACT_OPT}
    bad = [] if isinstance(abbrev, (str, bool)) else sorted(set(abbrev) - names)
    if bad: print(f"bondline: from_smiles abbrev: no group named {', '.join(map(repr, bad))} (left drawn out); the names: " + ", ".join(sorted(names)))
    table = CONTRACT_AUTO + (CONTRACT_MORE if abbrev is True or not isinstance(abbrev, str) else [])
    if not isinstance(abbrev, (str, bool)): table = [g for g in table + CONTRACT_OPT if g[0] in set(abbrev)]
    cand = []                                              # (each group's matches that could contract, in table order)
    for name, sma, text in table:
        q = Chem.MolFromSmarts(sma)
        for mt in rm.GetSubstructMatches(q, useChirality=False):
            g = set(mt)
            if g & set(keep) or len(g) >= rm.GetNumAtoms(): continue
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
            rest[0].GetIsotope() and rest[0].GetIdx() not in keep and "Me" not in next(iter(lab.values())):   # not the user's
        (k, t), = lab.items(); lm = label_mol(_anchor("Me" + t)[0], 0, 0)          # and reads back as the molecule
        if lm is not None and Chem.MolToSmiles(Chem.RemoveHs(lm)) == Chem.MolToSmiles(rm): lab[k] = "Me" + t; drop.add(rest[0].GetIdx())
    return lab, drop
def _layout_bad(rm, skip=(), lim=55):
    """True if an RDKit 2D layout is out of shape: bonds more than 1.35 times as long as the shortest, two bonds at an atom
    under lim deg apart (30 at an atom with four ring bonds: check()'s limits), or two crossing. Atoms in skip (contracted
    into a label) do not count."""
    cf = rm.GetConformer(); P = cf.GetPositions()[:, :2]; skip = set(skip)
    E = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in rm.GetBonds() if not {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & skip]
    if not E: return False
    L = np.array([norm(P[i] - P[j]) for i, j in E])
    if L.min() <= 1e-6 or L.max() / L.min() > 1.35: return True
    for A in rm.GetAtoms():                                 # two bonds at an atom too close
        if A.GetIdx() in skip: continue
        ns = [n.GetIdx() for n in A.GetNeighbors() if n.GetIdx() not in skip]; ts = sorted(ang(P[k] - P[A.GetIdx()]) % 360 for k in ns)
        lo = min(lim, 30) if len(ns) >= 4 and all(rm.GetBondBetweenAtoms(A.GetIdx(), k).IsInRing() for k in ns) else lim
        if len(ts) > 1 and min((ts[(k + 1) % len(ts)] - ts[k]) % 360 for k in range(len(ts))) < lo: return True
    return any(_seg_x(P[i], P[j], P[k], P[l]) for (i, j), (k, l) in itertools.combinations(E, 2) if not {i, j} & {k, l})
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
        old = sb[0]; old.style = "plain"
        m.bonds.remove(m.find(c, y)); m.bond(c, y, 1, "wedge" if v1 == v0 else "hash")   # (not unbond(): no gem swing)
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
        ins = {x.uid for x in f}
        for r in (2.0, 2.5, 3.0, 3.5, 4.0):
            sh = c.xy + d * r - cen
            if all(norm(x.xy + sh - y.xy) >= 1.6 for x in f for y in m.atoms if y.uid not in ins): break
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
        mh = rw.GetMol(); Chem.SanitizeMol(mh)
        mh = Chem.AddHs(mh); ps = AllChem.ETKDGv3(); ps.randomSeed = seed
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
def _relieve_labels(m):
    """Swing a terminal labelled group (OH, OMe, OAc ...) about its atom, by as little as clears it, where its label
    would land on another label or on a bond (a layout that is fine as a skeleton can still put HO onto OMe)."""
    def boxes_hit(b1, b2, pad=0.1):
        return not (b1[2] + pad < b2[0] or b2[2] + pad < b1[0] or b1[3] + pad < b2[1] or b2[3] + pad < b1[1])
    def seg_hit(bx, p, q):
        return seg_box_gap(p, q, bx) < 0.06
    def clashes(a):
        bx = _label_room(m, a)
        if bx is None: return 0
        n = 0
        for x in m.atoms:
            if x is a: continue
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
            k0 = clashes(a); a.ldir = "right" if _label_room(m, a)[0] < a.xy[0] - 0.3 else "left"  # an upright bond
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
        if len(m.nbrs(c)) < 4: continue                       # only a four-bond centre (a cross) swings a group: at a
                                                              # trigonal centre any swing breaks its 120 deg (and a ring
                                                              # atom's lone substituent keeps its bisector)
        best = None
        for d in (15, -15, 30, -30, 45, -45, 60, -60):
            t = t0 + d
            if others and min(abs(adiff(t, o)) for o in others) < 55: continue
            old = a.xy.copy(); a.xy = c.xy + dirv(t) * r
            k = clashes(a); a.xy = old
            if k == 0: best = t; break
        if best is not None: a.xy = c.xy + dirv(best) * r
# Curated skeleton layouts, for ring systems RDKit draws badly or not the way chemists do: a core SMILES (matched by
# element, * by any, any bond orders) and its atoms' positions in BU (y up), laid out as textbooks draw that skeleton.
# from_smiles() lays a molecule that contains one out on it, the rest round it; xy= and like= take precedence.
TEMPLATES = {
    "penam": ("S1CCN2C1CC2=O",                                    # beta-lactam square upright, S on top, C=O down-left
              "0.95,1.31 1.54,0.5 0.95,-0.31 0,0 0,1 -1,1 -1,0 -1.71,-0.71"),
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
    "norbornane5": ("C12CCC(C1)C3C2***3",           # an endo or exo Diels-Alder adduct of cyclopentadiene: the bornane's
                    "0.00,0.00 0.72,0.25 1.38,0.25 2.10,0.00 1.05,1.15 1.55,-0.85 0.55,-0.85 0.24,-1.80 1.05,-2.39 1.86,-1.80"),
                                                    # perspective, the five- or six-ring fused at C5-C6 below it
    "norbornane6": ("C12CCC(C1)C3C2****3",
                    "0.00,0.00 0.72,0.25 1.38,0.25 2.10,0.00 1.05,1.15 1.55,-0.85 0.55,-0.85 0.05,-1.72 0.55,-2.58 1.55,-2.58 "
                    "2.05,-1.72"),
    "gonane": ("*1****2***3*(*12)***4*3***4",       # steroids (aza, oxa too), C1-C17 in order: ring A lower left, C5-C10
               "0,1 -0.866,0.5 -0.866,-0.5 0,-1 0.866,-0.5 1.732,-1 2.598,-0.5 2.598,0.5 1.732,1 0.866,0.5 "   # and C13-C14
               "1.732,2 2.598,2.5 3.464,2 3.464,1 4.415,0.691 5.003,1.5 4.415,2.309"),   # upright: C18/C19 stand straight up
    "oleanane": ("*1****2***3*(*12)***4*3***5*4****5",  # oleanolic, ursolic acid: the gonane's A-C and two more six-rings,
                 "0,1 -0.866,0.5 -0.866,-0.5 0,-1 0.866,-0.5 1.732,-1 2.598,-0.5 2.598,0.5 1.732,1 0.866,0.5 1.732,2 "   # a
                 "2.598,2.5 3.464,2 3.464,1 4.33,0.5 5.196,1 5.196,2 4.33,2.5 4.33,3.5 5.196,4 6.062,3.5 6.062,2.5"),   # stair
}
_TMPL_Q = {}
def _clear_wedges(rm, prefer=()):
    """Move a stereocentre's wedge where RDKit's choice leaves its other three bonds within 180 deg (a T, which reads as
    ambiguous) to a bond that leaves them spread round it: one to a non-stereocentre first, an exocyclic one before a ring
    bond. On the atoms in prefer (a template's) a wedge joining two stereocentres or on a ring bond moves to a bond out of
    the ring, to a non-stereocentre if there is one (as IUPAC prefers; cholesterol's C17 wedges its side chain, not
    C16-C17), and so does one into an isotope label led by a superscript (^{13}CH3), which can hide it.
    Returns the indices of bonds now wedged from their end atom (their narrow end goes there)."""
    from rdkit import Chem
    BD = Chem.BondDir; cf = rm.GetConformer(); rev = set()
    stereo = {A.GetIdx() for A in rm.GetAtoms() if A.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    sup = {A.GetIdx() for A in rm.GetAtoms() if A.GetIsotope() and A.GetSymbol() != "H"}   # (13C, 15N; D is a plain D)
    def gap(c, bs):
        p = cf.GetAtomPosition(c)
        ds = sorted(math.degrees(math.atan2(cf.GetAtomPosition(b.GetOtherAtomIdx(c)).y - p.y,
                                            cf.GetAtomPosition(b.GetOtherAtomIdx(c)).x - p.x)) % 360 for b in bs)
        return max((ds[(k + 1) % len(ds)] - ds[k]) % 360 for k in range(len(ds)))
    for c in sorted(stereo):
        bs = list(rm.GetAtomWithIdx(c).GetBonds())
        own = [b for b in bs if b.GetBeginAtomIdx() == c and b.GetBondDir() in (BD.BEGINWEDGE, BD.BEGINDASH)]
        if len(own) != 1: continue
        amb = len(bs) == 4 and gap(c, [b for b in bs if b.GetIdx() != own[0].GetIdx()]) >= 180
        two = (c in prefer and (own[0].GetOtherAtomIdx(c) in stereo or own[0].IsInRing())) or own[0].GetOtherAtomIdx(c) in sup
        if not (amb or two) or (amb and sum(b.IsInRing() for b in bs) == 2): continue   # (a ring atom's gem pair takes a
        cand = sorted((b for b in bs if (b.GetBondDir() == BD.NONE or not amb) and b.GetBondType() == Chem.BondType.SINGLE
                       and (len(bs) < 4 or gap(c, [x for x in bs if x.GetIdx() != b.GetIdx()]) < 179)   # (a wedge and
                       and (amb or b.GetOtherAtomIdx(c) not in sup and not (b.IsInRing() and b.GetOtherAtomIdx(c) in stereo))),
                      key=lambda b: (b.GetOtherAtomIdx(c) in sup, not amb and b.IsInRing(),   # a hash: below; off a ring
                                     b.GetOtherAtomIdx(c) in stereo, b.IsInRing(), b.GetIdx()))   # atom, an exocyclic
        if not cand or cand[0].GetIdx() == own[0].GetIdx() or not amb and cand[0].IsInRing() and own[0].IsInRing() \
                and own[0].GetOtherAtomIdx(c) not in stereo | sup: continue   # bond, to a stereocentre if no other:
                                                                              # steroid C17; else a ring bond stays)
        own[0].SetBondDir(BD.NONE); b = cand[0]
        Chem.WedgeBond(b, c, cf)
        if b.GetBeginAtomIdx() != c: rev.add(b.GetIdx())
    return rev
def _template_map(rm):
    """({atom index: (x, y)} (BU), {atom indices drawn in perspective}, name) for the atoms of rm that make up the first
    TEMPLATES skeleton it contains, or None. A template bond not 1 BU long is a perspective bond (a bridge drawn standing
    out of the page): its atoms are drawn as a cage's are (free bonds, the depth read from a 3D conformer)."""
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
        ends = [a.GetIdx() for a in q.GetAtoms() if a.GetDegree() == 1]   # (a template's methyl is no ring atom)
        hits = [h for h in rm.GetSubstructMatches(q, uniquify=False) if not any(rm.GetAtomWithIdx(h[k]).IsInRing()
                for k in ends[name == "bornane":])]         # (camphorsultam's C10 is in its sultam ring)
        on = lambda h, ks=per: sum(nb.GetIdx() not in h for k in ks for nb in rm.GetAtomWithIdx(h[k]).GetNeighbors())
        a = (2, 3, 7, 9) if name == "oleanane" else ()     # (its C3, C4, C8, C10: the end with the angular methyls is ring A)
        hit = min(hits, key=lambda h: (on(h), -on(h, a)), default=None)   # of the ways it sits on a symmetric skeleton,
                                                            # the one with fewest substituents on perspective atoms (camphor's
                                                            # C=O in front), then most on ring A's end of a triterpene's
        if hit and "bornane" in name and on(hit): continue  # (a bornane's back bridge has no room for a group: 5-exo-
        if hit: return {i: P[k] for k, i in enumerate(hit)}, {hit[k] for k in per}, name   # hydroxycamphor, RDKit's own layout)
    return None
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
    takes a curated layout (TEMPLATES: penam, morphinan, strychnos, bornane for camphor and borneol) or RDKit's
    ring-system template where one exists (norbornane, adamantane, cubane), a steroid the gonane one (ring A lower left,
    C18 and C19 straight up), an oleanane triterpene the oleanane one; where bonds of the result cross, the one behind is broken, read from a 3D conformer
    fitted to the drawing."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    pins = {int(k): v for k, v in xy.items()} if xy else None
    rdDepictor.SetPreferCoordGen(True)
    ps = Chem.SmilesParserParams(); ps.removeHs = not explicit_h
    rm = Chem.MolFromSmiles(smi, ps)
    if rm is None: raise ValueError(f"from_smiles: RDKit cannot parse {smi!r}")
    if labels:
        bad = [i for i in labels if not 0 <= int(i) < rm.GetNumAtoms()]
        if bad: raise ValueError(f"from_smiles labels: no atom {bad[0]} (atom indices follow the SMILES string from 0; "
                                 f"this one has {rm.GetNumAtoms()} atoms, 0-{rm.GetNumAtoms() - 1})")
    clab, drop = _contract_plan(rm, abbrev, keep=set(labels or ()))   # (aromatic patterns match before kekulisation)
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
    if tpl: cmap = {**tpl[0], **_tmpl_groups(rm, *tpl[:2])}; cage |= tpl[1]   # (its perspective bonds free, as a pinned
                                                            # cage's; a flat one's lone groups set as textbooks set them)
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
        if not pins and _layout_bad(rm, drop):               # like= alone: where fitting the shared part to the drawing
            alt = Chem.Mol(rm); rdDepictor.Compute2DCoords(alt)   # bends the rest out of shape (a cage, a ring the drawing
            if any(_layout_bad(rm, drop, a) and not _layout_bad(alt, drop, a) for a in (55, 40)):   # lacks), the
                _fit_layout(rm, alt, {i: (x * 1.5, y * 1.5) for i, (x, y) in cmap.items()}); cage = set()   # molecule's
                                                            # own layout turned onto the shared atoms (if in shape where the
                                                            # fit is not, at check()'s limits or failing that looser ones)
        if pins or (like is not None and cage): _place_free(rm, set(pins or ()) | cage)   # (a group laid into a pinned
                                                            # or like= cage is turned out of it)
        elif like is not None: _place_free(rm, set(cmap))   # (or onto another free group: THG like= testosterone, its
                                                            # 13-ethyl's CH3 on its 17-ethyl)
        elif tpl and not tpl[1]: _tmpl_clear(rm, set(cmap))   # (a steroid's C17 side chain off its C18 methyl)
        _keep_ez(rm, set(cmap), set(pins or ()))
    else:
        rdDepictor.Compute2DCoords(rm)                       # CoordGen first (it lays out most systems best) ...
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
                    if i not in (j, k) and j not in drop and k not in drop and seg_box_gap(P[j], P[k], bx[i]) < 0.02 * med:
                        nx += 1; ns += i in sk
            nbs = [{x.GetIdx() for x in A.GetNeighbors()} for A in m.GetAtoms()]   # a bond's end nearly touching an atom
            for i, j in itertools.combinations([k for k in range(len(P)) if k not in drop], 2):   # it is not bonded to,
                if (len(nbs[i]) == 1 or len(nbs[j]) == 1) and norm(P[i] - P[j]) < TOUCH * med and \
                        j not in nbs[i] and not nbs[i] & nbs[j]: nc += 1   # (check() names a bare end's; a label's counts here too), last
            return (_ez_wrong(m), nx, round(float(L.max() / L.min()), 2) if len(L) and L.min() > 0 else 1.0, ns, nc)
        q = quality(rm)                                      # ... but it can draw a medium ring's E alkene Z (trans-
        nr = rm.GetRingInfo().NumRings()                     # cyclooctene), a ring system uneven or crossed, and in a
        if q[0] or q[1] and (nr > 1 or q[3]) or nr > 1 and q[2] > 1.05 or q[4]:   # chain a stacked H on a label or bond, or an
            alt = Chem.Mol(rm); rdDepictor.SetPreferCoordGen(False)   # NH or OH on a label, and anything crossed or a label on a label (aspartame's NH
                                                                      # on its acid's C=O): RDKit's own depiction is the second
            rdDepictor.Compute2DCoords(alt)                           # opinion (an E/Z the SMILES has counts first)
            qa = quality(alt)                                # (a label hit is not worth uneven bonds)
            if qa < q and (qa[0] < q[0] or qa[2] <= max(q[2], 1.05)): rm, q = alt, qa
            for sd in (1, 2, 3, 4, 5, 6):                    # still crossed or a label on a label: RDKit's sampled
                if not (q[1] or q[4]): break                 # layouts (seeded, so still deterministic)
                alt = Chem.Mol(rm); rdDepictor.Compute2DCoords(alt, nFlipsPerSample=1, nSample=12, sampleSeed=sd)
                qa = quality(alt)
                if qa < q and (qa[0] < q[0] or qa[2] <= max(q[2], 1.05)): rm, q = alt, qa
            rdDepictor.SetPreferCoordGen(True)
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
                    if (S_ in hit or L_.max() / L_.min() > 1.15) and L_.min() >= 0.6 and far >= 0.45: cage |= set(S_)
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
    rev = _clear_wedges(rm, set(tpl[0]) if tpl else ())     # (a wedge that left its centre reading as a T, moved)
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
        if A.GetIsotope() and s != "*": lab = _iso_label(s, A.GetIsotope(), h, A.GetDegree())   # D, ^{13}C: drawn
        if A.GetIdx() in clab: lab = clab[A.GetIdx()]
        if labels and A.GetIdx() in labels:
            lab = labels[A.GetIdx()]; deg = sum(1 for x in A.GetNeighbors() if x.GetIdx() not in drop)
            if deg > 1 + (A.GetFormalCharge() > 0 and A.GetSymbol() in ("N", "O", "S", "P", "Se")) and lab in ONE_BOND:   # e.g.
                                                           # "Me" on a ring carbon: the index is off (indices follow
                raise ValueError(f"labels={{{A.GetIdx()}: {lab!r}}}: atom {A.GetIdx()} ({A.GetSymbol()}) has {deg} bonds, "
                                 f"but {lab} is a one-bond group; atom indices follow the SMILES string from 0")   # the SMILES)
        a = m.atom(lab, xy[A.GetIdx()], name=A.GetIdx()); amap[A.GetIdx()] = a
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
    for b in m.bonds:
        if getattr(b.a, "_tmpl", None) == "cage" and getattr(b.b, "_tmpl", None) == "cage":
            b.free = True
            if pins and wedges is not True and b.style in ("wedge", "hash"):          # a perspective drawing's own
                rb = rm.GetBondBetweenAtoms(int(b.a.name), int(b.b.name))                # depth; wedges="exo" keeps
                if wedges != "exo" or (rb is not None and rb.IsInRing()): b.style = "plain"   # the substituents' wedges
            elif like is not None and not pins and b.style in ("wedge", "hash"):   # (a like= product's cage bond as
                ra, rb_ = (next((x for x in like.atoms if norm(x.xy - y.xy) < 0.15), None) for y in (b.a, b.b))   # its
                if ra and rb_ and getattr(like.find(ra, rb_), "style", None) == "plain": b.style = "plain"   # drawing has it)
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
    if tpl and "bornane" in tpl[2]:                         # the bornane template's back bridge (camphor's C5-C6) a
        bk = {k for k in tpl[1] if sum(n.GetIdx() in tpl[0] for n in rm.GetAtomWithIdx(k).GetNeighbors()) == 2}   # wedge
        if any(b.style == "wedge" and b.b.name in bk and b.a.name not in bk for b in m.bonds): m.flip()   # brings to the
                                                            # front: the mirror-image drawing, its marks hashes (the
                                                            # enantiomer drawn as textbooks draw it, C1 on the right)
    if like is not None: _like_marks(m, like)               # a like= product's wedges on the bonds its drawing has them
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
        if Z is not None:
            for k, a in amap.items(): a.z = float(Z[k])
    if pins and not (align or rotate or flip): return m      # (like= goes on: its fusion H's as the drawing it copies)
    if not cmap: _iso_face(m)                               # (a ^{13}C label's bonds clear of its superscript)
    if align:
        for k in (*align[:2], *align[3:4]):                # (a list as well as a tuple)
            if k not in amap:
                raise ValueError(f"from_smiles align: atom {k} " + (f"is part of an abbreviation here ({clab[next(c for c in clab if k in _members(rm, c, drop))]})"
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
            return from_smiles(smi, rotate, flip, align, at, labels, explicit_h, abbrev, like, pins, wedges, _fh=set(ok))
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
    _place_ions(m); _relieve_labels(m)
    for b in m.bonds: b._smiles = True                      # (check() then knows a stretched bond is RDKit's layout)
    return m.move(*(np.array(at, float) - m.center()))
FUSION_H = 0.9    # BU from a ring-fusion centre to its H: about half a bond shows past the H's letter


def _tmpl_groups(rm, pos, per):
    """Where from_smiles starts the lone group on a flat template's atom with three template bonds (a steroid's C18 and
    C19, dexamethasone's 9a-F): opposite the atom's most nearly upright bond, as a fusion H stands, where RDKit's coordMap
    layout can put it inside a ring. A perspective template (per: morphinan, bornane) keeps RDKit's placement."""
    out = {}
    cen = [np.mean([pos[k] for k in r], 0) for r in rm.GetRingInfo().AtomRings() if all(k in pos for k in r)]
    for c, p in (() if per else pos.items()):
        nb = [n.GetIdx() for n in rm.GetAtomWithIdx(c).GetNeighbors()]; fr = [k for k in nb if k not in pos]
        if len(nb) == 4 and len(fr) == 1 and not rm.GetBondBetweenAtoms(c, fr[0]).IsInRing():
            us = sorted((unit(np.subtract(pos[k], p)) for k in nb if k != fr[0]), key=lambda u: abs(u[0]))
            q = np.subtract(p, us[0]); A = rm.GetAtomWithIdx(fr[0])   # (a carbon group that would stand in a ring's
            if A.GetDegree() > 1 and min([norm(q - z) for z in cen] or [9]) < 0.5:   # middle
                q = max((np.subtract(p, u) for u in us[1:]), key=lambda q: min(norm(q - np.asarray(v)) for v in pos.values()))
            out[fr[0]] = tuple(q)                           # goes opposite another bond: oleanolic acid's CO2H; a lone
                                                            # atom stands there as a fusion H would, a 9a-F in ring B)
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
        if not 2 <= len(fr) <= 3 or len(r) - len(fr) < 3:   # other atoms on a regular arc, away from the template, where
            continue                                        # RDKit's layout round the pins stretched it to 3 BU
        i = next(j for j in range(len(r)) if r[j] in pos and r[(j + 1) % len(r)] not in pos)
        if {r[(i + 1 + j) % len(r)] for j in range(len(fr))} != set(fr): continue   # (one run of free atoms)
        k = len(fr); a, b = (np.array(pos[r[(i + j) % len(r)]], float) for j in (0, k + 1)); d = norm(b - a); M = (a + b) / 2
        lo, hi = max(d, 1.0) / 2, 50.0
        for _ in range(60):                                 # the radius that fits k + 1 unit chords and the chord ab
            R = (lo + hi) / 2; t = 2 * (k + 1) * np.arcsin(min(1, 0.5 / R)) + 2 * np.arcsin(min(1, d / 2 / R))
            lo, hi = (R, hi) if t > 2 * np.pi else (lo, R)
        n = rotv(unit(b - a), 90)
        if n @ (np.mean([pos[x] for x in r if x in pos], 0) - M) > 0: n = -n   # (n: towards the free side)
        ph = 2 * np.arcsin(min(1, 0.5 / R)); z = M + n * np.sqrt(max(R * R - d * d / 4, 0)) * (1 if (k + 1) * ph > np.pi else -1)
        sg = 1 if cross(a - z, n) > 0 else -1
        for j, x in enumerate([r[(i + 1 + j) % len(r)] for j in range(k)]):
            out[x] = tuple(z + rotv(a - z, sg * np.degrees(ph) * (j + 1)))
    for r in rm.GetRingInfo().AtomRings():                  # an epoxide on a template ring bond whose place outside
        Q = {**pos, **out}                                  # the ring a group already takes is drawn inside it
        if len(r) != 3 or sum(k in Q for k in r) != 2 or per and all(k in pos for k in r if k in Q): continue   # (eplerenone's
        x = next(k for k in r if k not in Q); a, b = (np.array(Q[k], float) for k in r if k in Q)   # 9a,11a-epoxide under
        rg = next((g for g in rm.GetRingInfo().AtomRings() if len(g) > 3 and all(k in Q for k in g)   # C19); one on a ring
                   and sum(k in r for k in g) == 2), None)                                     # closed above (the Davis
        if rg is None: continue                                                                # oxaziridine's N=C2)
        mid = (a + b) / 2; n = rotv(unit(b - a), 90) * 0.866                                   # stands outside it
        if n @ (np.mean([Q[k] for k in rg], 0) - mid) > 0: n = -n
        if min(norm(mid + n - np.array(v, float)) for v in Q.values()) < 0.5: out[x] = tuple(mid - n)
        elif any(k in out for k in r): out[x] = tuple(mid + n)
    return out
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
    elements matched, any bond orders, rings to rings), at their coordinates in `ref`; None if under 3 atoms match."""
    from rdkit import Chem
    from rdkit.Chem import rdFMCS
    rr, idx = to_rdkit(ref); inv = {v: k for k, v in idx.items()}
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
    def key(ab):                                            # and of those, the one that sets no atom gaining a group on
        return agree(ab), -sum(i in shut and rm.GetAtomWithIdx(j).GetDegree() > rr.GetAtomWithIdx(i).GetDegree()
                               for i, j in zip(*ab))        # one of them (a cubane's acid on an outer corner, not on the
                                                            # hidden one in the middle of the cube; a group swapped for
                                                            # another, PhBr to PhB(OH)2, stays where it was)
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
    return out if len(out) >= 3 else None


__all__ = [n for n in list(globals()) if not n.startswith("__")]   # every name, for the other parts
