"""bondline engine: molecules. LP, Mid, Atom, Bond and Mol, the helpers Mol's methods use (_kek, _sp_line, _gem,
_hyb ... _newman_back) and the stock reagents (hydroxide, water, hydronium, alkoxide, halide, amine, base,
acid)."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
from ._text import *  # noqa: F401,F403
import difflib


# ------------------------------------------------------------------ molecules
_UID = itertools.count(1)

class LP:
    """A lone pair on an atom; angle in degrees (None = placed automatically). own: a carbene's or nitrene's pair, which is
    its chemistry rather than a step's annotation (from_smiles, from_molfile: copy() keeps it, Mol.bond() trims it)."""
    own = False
    def __init__(self, atom, angle=None):
        self.atom, self.angle, self.auto, self._pull = atom, angle, angle is None, None
    def __repr__(self): return f"LP({self.atom!r}, {self.angle})"

class Mid:
    """A point between two atoms (where a new bond forms): Mid(a, b, t=0.5)."""
    def __init__(self, a, b, t=0.5): self.a, self.b, self.t = a, b, t
    def __repr__(self): return f"Mid({self.a!r}, {self.b!r})"


class Atom:
    deliberate = False                         # an H that tidy() keeps (attach(..., deliberate=True))
    def __init__(self, mol, label="C", xy=(0, 0), name=None):
        self.mol, self.label, self.xy, self.name = mol, (label or "C"), np.array(xy, float), name
        self.uid = next(_UID)
        self.charge, self.radical, self.lps = 0, False, []
        self.ldir = None; self.show = False; self.color = None
        self.charge_at = None; self.radical_at = None; self.partial = None; self.number = None; self.mapno = None
        self.hidden = False; self.clear = None; self.generic = False; self.site = None; self._site = None
        self.ambi = False                      # the + - notation of a carbene (empty p, filled sp2): net charge 0
        self.z = None                          # depth (BU, + toward the viewer) where bonds cross: the back one is broken
        self._g = None; self._avoid = []; self._lin = False    # _lin: an sp carbon between collinear double bonds
    def __setattr__(self, k, v):       # a.charge, a.partial and a.color are checked (_mark)
        object.__setattr__(self, k, _mark(k, v) if k in ("charge", "partial", "color") else v)
    @property
    def label(self):
        if self._typed in SIDED and self._nc_iso(): return self._typed   # tBu-NC: an isocyanide, bonded through its N
        return self._label
    @label.setter
    def label(self, v):                       # HO, MeO, BrMg ... are stored anchor-first; a lone species keeps its typed order
        if v is not None and not isinstance(v, str): raise TypeError(f"an atom's label is text ('C', 'OMe', 'R1'), not {v!r}")
        if v and v[:1] != "\\": v = _plain_label(v)    # CO₂Me, R¹, NMe3+ as CO2Me, R^{1}, NMe3^{+} (in _chem)
        self._typed = v if v is not None else "C"
        self._label, self._tl, self._pivot = _anchor(self._typed)
    @property
    def _typed_left(self): return self._tl and not (self._typed in SIDED and self._nc_iso())
    def _nc_iso(self):
        """NC typed: a cyano group written leftwards when its bond comes from the right (NC-CH2-), otherwise (tBu-NC, or
        a bond above or below) an isocyanide, N bonded, as read. NC and CN are different groups, never interchanged. A
        generic acid (HA, HX, HY) reads the same way: HY-R bonds through Y, O-HA through its H."""
        if self.ldir: return self.ldir != "left"
        if self.mol is None: return False
        vs = [unit(n.xy - self.xy) for n in self.mol.nbrs(self)]
        return bool(vs) and sum(v[0] for v in vs) <= 0.3
    @property
    def drawn(self): return bool((self.show or self._lin or self.label not in ("C", "")) and not self.hidden)
    def lp(self, angle=None):
        l = LP(self, angle); self.lps.append(l); return l
    def add_lps(self, n): return [self.lp() for _ in range(n)]
    def __repr__(self): return f"Atom({self.label}{'' if self.name is None else ':' + str(self.name)})"

class Bond:
    STYLES = ("plain", "wedge", "hash", "bold", "dash", "dot", "dative", "partial", "wavy")
    def __init__(self, a, b, order=1, style="plain", side=None, free=False, color=None):
        self.a, self.b, self.order, self.style = a, b, order, style
        self.side, self.free, self.color = side, free, color
        self.behind = False                    # True: broken wherever it crosses another bond (drawn behind it)
    def __setattr__(self, k, v):               # a style it cannot draw would lose the bond unseen (_mark)
        object.__setattr__(self, k, _mark(k, v) if k in ("style", "order", "color") else v)
    _endon = False                             # a Newman projection's C-C bond, seen end on: not drawn, and no direction

def _turn_fixed(a, f):
    """Turn atom a's fixed directions with its fragment (lone pairs placed by hand, pinned marks, ring frames, where
    deprotonate(), protonate() and attack() last put a partner): f maps an old angle (deg) to the new one."""
    for l in a.lps:
        if l.angle is not None and not l.auto: l.angle = f(l.angle)
    for k in ("charge_at", "radical_at", "_out", "_open", "_dep_t", "_prot_t", "_atk_t", "_ax"):
        if getattr(a, k, None) is not None: setattr(a, k, f(getattr(a, k)))
    for r in getattr(a.mol, "_persp", None) or []:      # a perspective ring's frame, with its first atom
        if r["atoms"][0] is a: r["tilt"] = f(r["tilt"] + 90.0) - 90.0   # (its up axis turned as a direction)

class Mol:
    def __init__(self): self.atoms, self.bonds = [], []
    # --- building
    def atom(self, label="C", xy=(0, 0), name=None, **kw):
        a = Atom(self, label, xy, name); _kw_ok("atom", a, kw)
        for k, v in kw.items(): setattr(a, k, v)
        self.atoms.append(a); return a
    def bond(self, a, b, order=1, style="plain", **kw):
        _own(self, "bond", a, b)
        old = self.find(a, b)
        if old:
            _kw_ok("bond", old, kw)                                         # (before the re-point: a refused call changes nothing)
            if style in ("wedge", "hash", "wavy", "dative"): old.a, old.b = a, b    # narrow end / donor at a, as for a new bond
            elif old.a is not a and kw.get("side") is not None:     # side= is of a->b, the bond is stored b->a
                kw["side"] = {"left": "right", "right": "left"}.get(kw["side"], kw["side"] if isinstance(kw["side"], str) else -kw["side"])
            old.style, old.order = style, order    # (a bad style or keyword raises: no change)
            for k, v in kw.items(): setattr(old, k, v)
            _nb_trim(self, a); _nb_trim(self, b)
            return old
        bb = Bond(a, b, order, style, **kw); self.bonds.append(bb); _nb_trim(self, a); _nb_trim(self, b)
        for x, h in ((a, b), (b, a)):        # an H drawn onto a from_smiles atom is one of its SMILES H: the count check()
            h0 = getattr(x, "_h0", None)     # reads (H, bonds, charge) moves with it, so the atom left when it goes (a
            if h0 is not None and h0[0] > 0 and h.label in ("H", "D", "T") and order == 1:   # radical) is not held to
                x._h0 = (h0[0] - 1, h0[1] + 1, h0[2])                                       # the full count
        return bb
    def find(self, a, b):
        for x in self.bonds:
            if (x.a is a and x.b is b) or (x.a is b and x.b is a): return x
    def unbond(self, a, b):
        """Break the bond a-b. A ring vertex left with one substituent that stood 30 deg off the exterior bisector (one of
        a gem pair, e.g. after its H leaves) swings back onto the bisector, the reverse of attach() making the pair; one
        38-50 deg off (a pair from from_smiles()) does too if it has room; so does a chain vertex left with three plain
        bonds, one 30 deg off the bisector of the other two. A three-membered ring opened (an epoxide, a bromonium) leaves
        no 60 deg angle at its atoms: their bonds are spread to standard angles (two outside groups beside a ring a gem
        pair, three on a chain 120 deg apart), wedges kept reading the same."""
        x = self.find(a, b)
        if not x: return
        a._ktag = b._ktag = None                        # (a pinned from_smiles centre's kept configuration: no longer so)
        r3 = [y for y in (self.ring_of(x, 3) or []) if y is not a and y is not b]   # (its third atom)
        r0 = self.ring_of(x) or []
        r4 = [y for y in r0 if y is not a and y is not b] if len(r0) == 4 else []   # (a four-membered ring's other two)
        for v, o in ((a, b), (b, a)):   # a stereocentre losing a group (not an H): how it stood, for a nucleophile join()ed
            ok = self._elem(v) == "C" and _iso_split(o.label)[1] not in ("H", "D", "T") and \
                all(bb.order == 1 for bb in self.bonds if v in (bb.a, bb.b)) and 3 <= len(self.nbrs(v)) <= 5   # to it
            v._ubs = (o.uid, _stand(self, v)) if ok and any(z for *_, z in _stand(self, v).values()) else None   # this step
        self.bonds.remove(x)
        if x.style == "dative" and hasattr(x.a, "_nb_h"):   # a read carbene's or nitrene's pair, which _nb_trim() took for
            for l in x.a.add_lps(1): l.own = True            # the dative bond it donated, is its own again (NHC + Pd)
        if r0:                          # a fusion bond broken (a ring closure drawn product first): the two rings that
            R = next((r for r in (self.ring_of(self.find(a, n)) for n in self.nbrs(a) if n in r0) if r), None)   # are left
            if R and len(R) > len(r0) and any(y is b for y in R) and all(any(y is z for z in R) for y in r0):   # as one
                self._regular(R)                                                                    # ring: redrawn regular
        for v in r3 + r4:               # the other atoms of a three- or four-membered ring opened: no 60 or 90 deg
            rb = [n for n in self.nbrs(v) if self.ring_of(self.find(v, n))]; ex = [n for n in self.nbrs(v) if n not in rb]
            if (len(rb), len(ex)) in ((2, 2), (0, 3), (0, 2)): self._spread(v, rb, ex)
        for v in (a, b):
            rb = [n for n in self.nbrs(v) if self.find(v, n) is not None and self.ring_of(self.find(v, n))]
            ex = [n for n in self.nbrs(v) if n not in rb]
            if (r3 or r4) and ((len(rb), len(ex)) in ((2, 2), (0, 3)) or (len(rb), len(ex)) == (0, 2) and self._elem(v) != "C"):
                self._spread(v, rb, ex); continue       # (a nucleophile join()ed; the ring's S or N left with two bonds)
            if not rb and len(ex) == 3 and all(self.find(v, n).style == "plain" for n in ex):
                for k in range(3):                     # a chain vertex: the reverse of attach()'s chain gem pair
                    p, q = [x for j, x in enumerate(ex) if j != k]; d1, d2 = unit(p.xy - v.xy), unit(q.xy - v.xy)
                    off = adiff(ang(ex[k].xy - v.xy), ang(-(d1 + d2))); br = self.branch(ex[k], v)
                    if 100 <= abs(adiff(ang(d1), ang(d2))) <= 140 and 25 <= abs(off) <= 35 and \
                       not any(y is p or y is q for y in br):
                        self.swing(ex[k], v, -off); break
            if len(rb) != 2 or len(ex) != 1: continue
            bis = ang(-(unit(rb[0].xy - v.xy) + unit(rb[1].xy - v.xy))); off = adiff(ang(ex[0].xy - v.xy), bis)
            if 25 <= abs(off) <= 35 and not _ring_back(self, self.branch(ex[0], v), v): self.swing(ex[0], v, -off)
            elif 35 < abs(off) <= 52:
                fo = self.frag(b if v is a else a); pos = self._relay(v, {ex[0]: bis}, ignore=() if v in fo else fo)
                if pos is not None: self._apply_pos(v, pos)
        for v in (a, b):                # a nucleophile join()ed to it earlier in this step: an SN2 drawn join() first
            jn = next((n for n in self.nbrs(v) if n.uid == getattr(v, "_jn", None)), None)
            if jn is not None and getattr(v, "_ubs", None) is not None: self._inverted(v, jn)

    def remove(self, a):
        self.bonds = [b for b in self.bonds if b.a is not a and b.b is not a]; self.atoms.remove(a)
        _hyb(self, lambda at: all(x is not a for x in at))
    def nbrs(self, a):                         # (not the other carbon of a Newman projection: it is straight behind)
        return [b.b if b.a is a else b.a for b in self.bonds if a in (b.a, b.b) and not b._endon]
    def color(self, c, atoms=None):
        """Colour the whole molecule, or only the fragment `atoms`: their labels, the bonds between them, and their
        charges, lone pairs, radicals and δ marks take colour c ('#1F4FD1', 'tab:blue' ...; None = back to ink).
        Single bonds or atoms: set b.color / a.color directly. Colours travel with copy(), merge() and the helpers,
        so a coloured fragment stays coloured through every step of a mechanism. Returns the molecule."""
        c = _mark("color", c); sel = {id(a) for a in (self.atoms if atoms is None else atoms)}
        for a in self.atoms:
            if id(a) in sel: a.color = c
        for b in self.bonds:
            if id(b.a) in sel and id(b.b) in sel: b.color = c
        return self
    colour = color
    def highlight(self, smarts, c="#E8261A", every=True):
        """Colour the atoms and bonds matching a SMARTS pattern ("C=O", "[OX2H]", "c1ccccc1") in colour c, as color() does
        (labels, bonds between them and their marks, through every later step). A condensed label (CO2Me, OH) matches as
        the atoms it stands for and is coloured whole when any of them matches. every=False colours the first match only.
        Returns the atoms coloured; a pattern RDKit cannot read, or one with no match, is a ValueError."""
        from rdkit import Chem, rdBase
        from ._chem import to_rdkit
        quiet = rdBase.BlockLogs(); q = Chem.MolFromSmarts(smarts); del quiet   # (RDKit's banner: the error below says it)
        if q is None: raise ValueError(f"highlight: RDKit cannot read the SMARTS {smarts!r}")
        rd, idx = to_rdkit(self)
        own = sorted((i, a) for a in self.atoms for i in [idx.get(a.uid)] if i is not None)   # a label owns its run of
        whose = {}                                                                             # RDKit atoms
        for k, (i, a) in enumerate(own):
            for j in range(i, own[k + 1][0] if k + 1 < len(own) else rd.GetNumAtoms()): whose[j] = a
        hits = rd.GetSubstructMatches(q, useChirality=False, maxMatches=10000)
        if not hits: raise ValueError(f"highlight: nothing here matches {smarts!r}")
        sel = []
        for h in (hits if every else hits[:1]):
            for j in h:
                a = whose.get(j)
                if a is not None and all(a is not x for x in sel): sel.append(a)
        bset = set()
        for h in (hits if every else hits[:1]):
            for bq in q.GetBonds():
                bset.add(frozenset((id(whose.get(h[bq.GetBeginAtomIdx()])), id(whose.get(h[bq.GetEndAtomIdx()])))))
        for a in sel: a.color = c
        for b in self.bonds:
            if frozenset((id(b.a), id(b.b))) in bset: b.color = c
        return sel
    def sdf(self, path, hydrogens=True, name=None, conformers=None, dihedral=None, ring=None, axial=(), equatorial=()):
        """Write a 3D model of this structure as an SDF file (for a 3D viewer): RDKit ETKDGv3 conformers (fixed seed, one
        thread), each MMFF94-optimised, the lowest-energy one kept (ties: the first embedded), wedge stereo kept,
        hydrogens included (hydrogens=False: none, the 3D coordinates kept). name= the title line; the model's MMFF94
        energy (kcal/mol) is a data field. conformers= how many to embed (default 30; 10 above 30 heavy atoms).
        A chosen conformation (the lowest-energy conformer that has it; held during the MMFF step, so an energy maximum
        such as eclipsed butane stays put):
          dihedral=(atoms, angle), or a list of them: atoms a bond (b, c), whose ends are each side's heaviest other
            neighbour (lowest index on ties; an H if none), or four atoms; angle in degrees, or "anti"/"staggered" 180,
            "gauche" 60, "eclipsed" 120, "syn"/"fully eclipsed" 0 (or the -periplanar/-clinal names; a named angle
            that is not 0 or 180 tries both signs).
          ring="chair" or "boat" for the structure's one saturated six-membered ring, or (atom, shape) for atom's ring.
          axial=/equatorial= ring atoms whose substituent (heaviest off-ring neighbour, else an H) is to be axial or
            equatorial in a chair of that ring (the chair is implied).
        Returns path, or None (nothing written) for what RDKit cannot sensibly model: an unread label, a metal or an atom
        MMFF has no parameters for, a structure in separate pieces (a salt, ions), or no conformer found (a stereoisomer
        with no 3D shape, a wrong diastereomer of a cage: given up after the first try, with a printed note). A
        conformation that cannot be had is a ValueError."""
        from rdkit import Chem, rdBase
        from rdkit.Chem import AllChem
        from ._chem import to_rdkit, _stereo_2d
        d = os.path.dirname(os.path.abspath(str(path)))   # (Claude Science shows results/ files as they appear)
        if os.path.basename(d) == "results" and (d in _FIGURE_DIRS or not os.path.isdir(d) or not any(f.lower().endswith(".png") for f in os.listdir(d))):
            print("bondline: sdf: not written. In Claude Science the 2D figure comes first: render and share it in one "
                  "code run, then write the 3D model in a separate, later run")
            return None
        quiet = rdBase.BlockLogs()
        rd, idx = to_rdkit(self); rd = Chem.Mol(rd)
        if any(x.HasProp("unread") or x.GetAtomicNum() == 0 or x.GetSymbol() in METALS - {"B"} for x in rd.GetAtoms()): return None
        if len(Chem.GetMolFrags(rd)) > 1: return None      # (a salt or ions: ETKDG puts every piece on the same spot)
        try: Chem.SanitizeMol(rd); _stereo_2d(rd, set(idx.values()))   # (E/Z too, as drawn: the embedding keeps it)
        except Exception: return None
        ps = Chem.SmilesParserParams(); ps.removeHs = False; c = Chem.MolFromSmiles(Chem.MolToSmiles(rd), ps)
        if c is not None:                                  # (one compound, one model, however its structure was written)
            to = {i: k for k, i in enumerate(map(int, re.findall(r"\d+", rd.GetProp("_smilesAtomOutputOrder"))))}
            rd, idx = c, {u: to[i] for u, i in idx.items()}
        else: to = {i: i for i in range(rd.GetNumAtoms())}
        rd.RemoveAllConformers(); h = Chem.AddHs(rd)
        if not AllChem.MMFFHasAllMoleculeParams(h): return None
        def at(a):
            if not isinstance(a, Atom) or a.uid not in idx: raise ValueError(f"sdf: {a!r} is not an atom of this structure")
            return idx[a.uid]
        variants = _conf_variants(h, at, dihedral, ring, axial, equatorial)
        ps = AllChem.ETKDGv3(); ps.randomSeed = 20261213; ps.numThreads = 1
        n = conformers or (30 if rd.GetNumHeavyAtoms() <= 30 else 10)
        if not AllChem.EmbedMultipleConfs(Chem.Mol(h), 1, ps):   # one first, on a copy: a stereoisomer no 3D shape has
            print("bondline: sdf: RDKit finds no 3D shape with this stereochemistry (a diastereomer the ring system "   # (a
                  "cannot have?): check each stereocentre with stereo_report(); nothing written")   # wrong one) fails every
            return None                                    # conformer, seconds each, and the rest would fail the same
        cids = list(AllChem.EmbedMultipleConfs(h, n, ps))
        if not cids: return None
        best = _conf_best(h, cids, variants)
        if best is None: raise ValueError(f"sdf: none of {len(cids)} conformers takes that conformation with this structure's stereo")
        e, out = best; out = Chem.RenumberAtoms(out, [to[i] for i in range(len(to))] + list(range(len(to), out.GetNumAtoms())))
        if not hydrogens: out = Chem.RemoveHs(out)
        out.SetProp("_Name", name or ""); out.SetProp("MMFF94_energy_kcal_mol", f"{e:.2f}")
        w = Chem.SDWriter(path); w.write(out); w.close()
        del quiet; return path
    def std_dirs(self, a, toward=None, order=1):
        """ChemDraw-style directions for a new substituent on atom a: 120 deg zigzag from one bond (straight on at an
        sp centre, _sp_line() with the new bond's `order`), exterior bisector from two, largest-gap bisector from three
        or more (not into a ring). Several candidates may be returned; attach() picks the one pointing outward."""
        ds = sorted([ang(n.xy - a.xy) % 360 for n in self.nbrs(a)] + ([ang(toward.xy - a.xy) % 360] if toward is not None else []))
        if not ds: return [0.0]
        if len(ds) == 1:
            p = ds[0]
            if toward is None and _sp_line(self, a, order): return [p + 180]
            return [p + 120, p - 120]
        gaps = [((ds[(i + 1) % len(ds)] - ds[i]) % 360) or 360 for i in range(len(ds))]
        i = int(np.argmax(gaps)); e = ds[i] + gaps[i] / 2
        if len(ds) >= 3:                                       # never into a ring through a (a fusion atom's widest gap
            rc = [np.mean([y.xy for y in r], axis=0) for r in (self.ring_of(self.find(a, n), 12) for n in self.nbrs(a)) if r]
            ok = [j for j in sorted(range(len(ds)), key=lambda j: (-gaps[j], j))     # can be one)
                  if not any(abs(adiff(ds[j] + gaps[j] / 2, ang(c - a.xy))) < 60 for c in rc)]
            if ok: i = ok[0]; e = ds[i] + gaps[i] / 2
        if len(ds) == 2 and min(gaps) > 170:                   # linear: perpendicular
            return [ds[0] + 90, ds[0] - 90]
        return [e]
    def free_angle(self, a, length=1.0, toward=None, order=1):
        """Best direction for one new substituent (bond `order`): a standard direction with the most clearance."""
        cands = self.std_dirs(a, toward, order); others = [x.xy for x in self.atoms if x is not a]
        prev = [n for n in self.nbrs(a)]
        def clear(t):
            p = a.xy + dirv(t) * length
            return min([norm(p - q) for q in others] or [9.0])
        def zig(t):                                            # continue a zigzag: parallel to the bond two back
            if len(prev) != 1: return 0.0
            g = [x for x in self.nbrs(prev[0]) if x is not a]
            return -min([abs(adiff(t, ang(prev[0].xy - x.xy))) for x in g] or [0.0])
        return max(cands, key=lambda t: (round(min(clear(t), 1.6), 2), round(zig(t), 1), round(dirv(t)[1], 3), round(dirv(t)[0], 3)))
    def attach(self, a, angle=None, label="C", order=1, style="plain", length=1.0, name=None, toward=None, **kw):
        """New atom bonded to `a` along `angle` (deg). angle=None picks the standard direction (120 deg
        zigzag / exterior bisector) that points outward; toward=atom reserves the direction of a partner
        the atom is about to react with (e.g. the H a base will remove)."""
        _own(self, "attach", a)
        _kw_ok("attach", a, kw, ("side", "free", "color"))   # (before anything moves: a refused call changes nothing)
        if angle is not None and (isinstance(angle, bool) or not isinstance(angle, (int, float, np.integer, np.floating))):
            raise TypeError(f"attach: angle is in degrees (0 right, 90 up) or None for the standard direction, not {angle!r}")
        _mark("style", style)
        if angle is None and getattr(a, "_out", None) is not None and toward is None:
            angle = a._out                                 # on a perspective ring: straight out from the ring, in its plane
        if angle is None:
            rb = [n for n in self.nbrs(a) if self.ring_of(self.find(a, n))]
            ex = [n for n in self.nbrs(a) if n not in rb]
            if len(rb) == 2 and len(ex) == 1 and toward is None: angle = self._ring_gem(a, rb, ex[0], label, length)
            elif not rb and len(ex) == 3 and toward is None:
                # a chain vertex (two bonds about 120 deg apart, a branch on their exterior bisector) taking a fourth
                # substituent: the branch swings 30 deg and the new one takes the other side (a gem pair at +-30), as on
                # rings, instead of squeezing in 60 deg from both chain bonds; the side with more room wins
                cand = []
                for k in range(3):                     # the branch: the smallest substituent, the latest on a tie (in a
                    br, (p, q) = ex[k], [x for j, x in enumerate(ex) if j != k]       # perfect Y every bond qualifies)
                    d1, d2 = unit(p.xy - a.xy), unit(q.xy - a.xy); gap = abs(adiff(ang(d1), ang(d2)))
                    subl = self.branch(br, a)
                    if 100 <= gap <= 140 and abs(adiff(ang(br.xy - a.xy), ang(-(d1 + d2)))) < 3 and p not in subl and q not in subl:
                        cand.append((len(subl), -br.uid, k, subl, p, q, ang(-(d1 + d2))))
                if cand:
                    _, _, k, subl, p, q, bis = min(cand, key=lambda c: c[:3]); br = ex[k]
                    sub = {id(x) for x in subl}
                    others = [x.xy for x in self.atoms if id(x) not in sub and x is not a]
                    def room(sg):
                        pts = [a.xy + dirv(bis + sg * 30) * length] + \
                              [a.xy + rotv(x.xy - a.xy, -sg * 30) for x in self.atoms if id(x) in sub]
                        return round(min([norm(u - v) for u in pts for v in others] or [9.0]), 2)
                    big = max((p, q), key=lambda x: (len(self.branch(x, a)), -x.uid))
                    def hside(sg):                     # an explicit H sits next to the bigger neighbour (the carbonyl
                        t = bis + sg * 30 if label == "H" else (bis - sg * 30 if br.label == "H" else None)   # side of an
                        return 0 if t is None else -abs(adiff(t, ang(big.xy - a.xy)))                      # alpha-H)
                    sg = max((1, -1), key=lambda g: (room(g), hside(g)))
                    self.swing(br, a, -sg * 30); angle = bis + sg * 30
            if angle is None: angle = self.free_angle(a, length, toward, order)
        bkw = {k: kw.pop(k) for k in ("side", "free", "color") if k in kw}
        if abs(length - 1.0) > 1e-9: bkw.setdefault("free", True)    # a length asked for is deliberate
        n = self.atom(label, a.xy + dirv(angle) * length, name=name, **kw)
        self.bond(a, n, order, style, **bkw)
        ub = getattr(a, "_ubs", None)                  # a's ring bond broken in this step, the partner still in this molecule:
        if ub is not None and order == 1 and style == "plain" and _iso_split(label)[1] not in ("H", "D", "T") and \
           any(y.uid == ub[0] for y in self.frag(a)):  # a ring-closing SN2 drawn product first, n its leaving group: drawn
            self._inverted(a, n)                       # anti to the ring's nucleophile (inverted), as join() draws an SN2
        return n
    def _ring_gem(self, a, rb, br, label, length):
        """A ring vertex a (ring neighbours rb) whose one branch br lies on the exterior bisector, taking a new atom: br
        swings 30 deg to the side where it (and the new atom on the other side) has room; returns the new atom's angle,
        or None if br is off the bisector or is a bond of a ring through a (a macrocycle's)."""
        bis = ang(-(unit(rb[0].xy - a.xy) + unit(rb[1].xy - a.xy)))
        if abs(adiff(ang(br.xy - a.xy), bis)) >= 3: return None
        subl = self.branch(br, a)
        if _ring_back(self, subl, a): return None
        sub = {id(x) for x in subl}
        others = [x for x in self.atoms if id(x) not in sub and x is not a]
        def room(sg):
            pts = [(a.xy + rotv(x.xy - a.xy, sg * 30), self._lab_w(x)) for x in subl]
            pts.append((a.xy + dirv(bis - sg * 30) * length, 0.3 if label not in ("C", "") else 0.0))
            return round(min([norm(u - v.xy) - w - self._lab_w(v) for u, w in pts for v in others] or [9.0]), 2)
        big = max(rb, key=lambda x: (len([n for n in self.nbrs(x) if n is not a]), -x.uid))
        def hside(sg):                                 # an explicit H sits next to the more substituted ring neighbour
            return -abs(adiff(bis - sg * 30, ang(big.xy - a.xy))) if label == "H" else 0
        sg = max((1, -1), key=lambda g: (min(room(g), 0.6), hside(g), g))
        self.swing(br, a, sg * 30); return bis - sg * 30
    def chain(self, a, angles, labels=None, orders=None):
        """Atoms attached one after another along `angles` (None: attach()'s choice); labels and orders are lists or
        {index: value} dicts, "C" and 1 where they give none. Returns the new atoms."""
        g = lambda x, i, d: (x.get(i) if isinstance(x, dict) else x[i] if i < len(x or ()) else None) or d
        out = []
        for i, t in enumerate(angles):
            a = self.attach(a, t, g(labels, i, "C"), g(orders, i, 1)); out.append(a)
        return out
    def ring(self, n, center=(0, 0), rot=90.0, labels=None, kekule=False):
        """Regular n-ring, vertex i at angle rot + 360*i/n about center (CCW)."""
        if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n < 3: raise ValueError(f"ring(n={n!r}): n is the ring size, a whole number from 3")
        R = 1.0 / (2 * math.sin(math.pi / n)); c = np.array(center, float)
        at = [self.atom((labels or {}).get(i, "C"), c + dirv(rot + 360.0 * i / n) * R) for i in range(n)]
        o = _kek(self, at, kekule)
        for i in range(n): self.bond(at[i], at[(i + 1) % n], o[i])
        return at
    def ring_out(self, a, angle, n=6, kekule=False, labels=None, length=1.0):
        """Ring hanging off atom a: its vertex 0 is bonded to a along `angle` (bond `length` BU)."""
        R = 1.0 / (2 * math.sin(math.pi / n)); c = a.xy + dirv(angle) * (length + R)
        at = [self.atom((labels or {}).get(i, "C"), c + dirv(angle + 180 + 360.0 * i / n) * R) for i in range(n)]
        o = _kek(self, at, kekule, 1)
        for i in range(n): self.bond(at[i], at[(i + 1) % n], o[i])
        self.bond(a, at[0], free=abs(length - 1) > 1e-9); return at
    def ring_at(self, a, angle, n=6, labels=None, kekule=False):
        """Ring that contains atom a as vertex 0, its centre along `angle` from a (spiro centres etc.)."""
        R = 1.0 / (2 * math.sin(math.pi / n)); c = a.xy + dirv(angle) * R
        at = [a] + [self.atom((labels or {}).get(i, "C"), c + dirv(angle + 180 + 360.0 * i / n) * R) for i in range(1, n)]
        o = _kek(self, at, kekule)
        for i in range(n): self.bond(at[i], at[(i + 1) % n], o[i])
        return at
    def ring_fuse(self, a, b, n=6, side=None, labels=None, kekule=False):
        """New ring sharing bond a-b, on the left (side=1) or right (-1) of a->b; by default on the side with more room,
        away from a's and b's other neighbours (outside a ring it is fused to, not across it). Returns new atoms.
        kekule=True: a benzo ring takes a single shared bond as one of its double bonds."""
        u = b.xy - a.xy; ap = 1.0 / (2 * math.tan(math.pi / n)); old = self.find(a, b)
        rg = self.ring_of(old, 12) if side is None and old is not None else None
        if rg: side = -1 if cross(u, np.mean([y.xy for y in rg], axis=0) - a.xy) > 0 else 1   # away from the ring a-b is in
        if side is None:
            oth = [y.xy for x in (a, b) for y in self.nbrs(x) if y is not a and y is not b]
            side = -1 if oth and cross(u, np.mean(oth, axis=0) - a.xy) > 1e-9 else 1
        c = (a.xy + b.xy) / 2 + perp(unit(u)) * side * ap; R = 1.0 / (2 * math.sin(math.pi / n))
        a0 = ang(b.xy - c); step = 360.0 / n * (1 if cross(a.xy - c, b.xy - c) > 0 else -1)
        P = [c + dirv(a0 + step * (i + 1)) * R for i in range(n - 2)]   # (a vertex landing on an atom already there,
        hit = [next((x for x in self.atoms if norm(x.xy - p) < 0.05), None) for p in P]   # bonded to the ring's atom
        keep = [None] * (n - 2)                            # before it, is that atom: a ring fused into a bay shares two
        for order, prev in ((range(n - 2), b), (range(n - 3, -1, -1), a)):   # bonds, phenalene, pyrene; an atom of
            for i in order:                                # another part that happens to lie there, a chelate's
                x = hit[i]                                 # far ligand, is not)
                if x is None or self.find(prev, x) is None: break
                keep[i] = prev = x
        new = [keep[i] or self.atom((labels or {}).get(i, "C"), P[i]) for i in range(n - 2)]
        seq = [b] + new + [a]
        if all(self.find(x, y) for x, y in zip(seq, seq[1:])):   # (every vertex and bond already there: nothing made)
            raise ValueError(f"ring_fuse(): side={side} puts the new ring on the ring {a}-{b} is already in; give the "
                             f"other side or leave side= out")
        o = _kek(self, seq, kekule)
        for i in range(len(seq) - 1):
            if self.find(seq[i], seq[i + 1]) is None: self.bond(seq[i], seq[i + 1], o[i])
        return new
    def ligate(self, metal, geom="sqpl", length=None, **sites):
        """Ligands on standard sites. sqpl: E N W S | sqplx: NE NW SW SE | oct: up down fl fr bl br | tbp: up down left fr br |
        tet: up left fr br | lin: E W | bent: up mid down (the open side of a bent metallocene from sandwich(bend=...)).
        Values: label string, or (label, order). Returns {site: atom}.
        length=None spaces each one-label ligand so the bond shows the same length between the two labels whatever
        the letters (L, Br, PPh3, the ⁰ of Pd⁰): equal white either side, as a chemist evens them by eye. A number
        fixes the bond length (BU) instead."""
        G = {"sqpl": {"E": (0, "plain"), "N": (90, "plain"), "W": (180, "plain"), "S": (270, "plain")},
             "sqplx": {"NE": (45, "plain"), "NW": (135, "plain"), "SW": (225, "plain"), "SE": (315, "plain")},
             "oct": {"up": (90, "plain"), "down": (270, "plain"), "fl": (210, "wedge"), "fr": (330, "wedge"),
                     "bl": (150, "hash"), "br": (30, "hash")},
             "tbp": {"up": (90, "plain"), "down": (270, "plain"), "left": (180, "plain"),
                     "fr": (325, "wedge"), "br": (35, "hash")},
             "tet": {"up": (90, "plain"), "left": (210, "plain"), "fr": (330, "wedge"), "br": (10, "hash")},
             "lin": {"E": (0, "plain"), "W": (180, "plain")},
             "bent": {}}[geom]
        if geom == "bent":                                 # the open side of a bent metallocene; up is the upper of the pair
            o = getattr(metal, "_open", 0.0); sg = 1 if math.cos(math.radians(o)) > -1e-9 else -1
            G = {"up": (o + 45 * sg, "plain"), "mid": (o, "plain"), "down": (o - 45 * sg, "plain")}
        out = {}
        for s, v in sites.items():
            lab, order = (v, 1) if isinstance(v, str) else v
            L = 1.3 if length is None else length
            t, sty = G[s]; out[s] = self.attach(metal, t, lab, order, sty, length=L, free=abs(L - 1) > 1e-9)
            if length is None: self.find(metal, out[s])._lig = metal
        self._clear_sites(metal, list(out.values()))
        return out
    def _clear_sites(self, metal, ligs, room=0.25):
        """Swing a chain off ligate()'s labels (a benzyl's ring on the P of a PPh3): past a two-bond chain atom on its way
        from the metal, nearest the clash first, to the zigzag's other side, if that clears a label and keeps 0.8 BU."""
        R = [(L, _label_room(self, L)) for L in ligs if _label_room(self, L)]
        hits = lambda: [b for L, bx in R for b in self.bonds if not (metal in (b.a, b.b) or L in (b.a, b.b) or b.a.hidden
                        or b.b.hidden) and seg_box_gap(b.a.xy, b.b.xy, bx) < room]
        back = {metal.uid: None}; todo = [metal]; done = set()
        for x in todo:
            for y in self.nbrs(x):
                if y.uid not in back: back[y.uid] = x; todo.append(y)
        def way(y):                                            # y's way back to the metal
            P = [y]
            while back.get(P[-1].uid): P.append(back[P[-1].uid])
            return P if P[-1] is metal else []
        while hits():
            n0 = len(hits())
            for q, c, p in [t for b in hits() for P in [max(way(b.a), way(b.b), key=len)] for t in zip(P, P[1:], P[2:])]:
                bs = (self.find(c, p), self.find(c, q)); deg = adiff(2 * (ang(p.xy - c.xy) - ang(q.xy - c.xy)), 0)
                if c.uid in done or len(self.nbrs(c)) != 2 or abs(deg) < 1 or any(   # (a single bond each side: no E/Z
                        b.order != 1 or b.style != "plain" or self.ring_of(b, len(self.atoms)) for b in bs) or any(   # or wedge
                        x is metal for x in self.branch(q, c)): continue      # turns; no ring, a macrocycle's either)
                done.add(c.uid); mv = getattr(self, "_moved", set()); self.swing(q, c, deg); br = {y.uid for y in self.branch(q, c)}
                if len(hits()) < n0 and all(norm(u.xy - v.xy) >= 0.8 for u in self.atoms if u.uid in br
                                            for v in self.atoms if v.uid not in br and v is not c): break
                self.swing(q, c, -deg); self._moved = mv
            else: return
    def centroid(self, atoms):
        """Hidden atom at the centroid of `atoms` (for eta bonds to rings / alkenes)."""
        return self.atom("", np.mean([a.xy for a in atoms], axis=0), hidden=True)
    def floating(self, a, b, label="R", length=0.9, inside=0.3):
        """A floating substituent (any position on the ring): its bond starts `inside` BU within the ring, crosses the
        ring edge a-b at its middle, square to it, and ends at `label` `length` BU outside, as ChemDraw draws R1 on a
        generic arene. The inner line of a double bond it crosses is broken there. Returns the label's atom."""
        bd = self.find(a, b); ring = self.ring_of(bd) if bd is not None else None
        if not ring: raise ValueError(f"floating(): {a}-{b} is not a ring bond (a floating substituent crosses a ring edge)")
        mid = (a.xy + b.xy) / 2; n = unit(mid - np.mean([x.xy for x in ring], axis=0))
        p = self.atom("", mid - n * inside, hidden=True); p._float = (a, b)
        r = self.atom(label, mid + n * length); self.bond(p, r, free=True); return r
    def eta(self, metal, atoms):
        """eta-n bond from a metal to a pi system (eta-2 alkene, eta-5 Cp, eta-6 arene): it points at the centroid and
        stops where it meets the pi system's nearest line, as in ChemDraw."""
        c = self.centroid(atoms); c._eta = list(atoms); self.bond(metal, c, free=True)
        if all(getattr(x, "_tmpl", None) == "persp" for x in atoms): c._persp3d = True     # drawn with depth, see persp_ring
        return c
    def persp_ring(self, n=5, center=(0, 0), rot=None, squash=0.38, front="bold", tilt=None, size=1.45, toward=None, axis=None):
        """An n-ring seen in perspective, as in sandwich and half-sandwich complexes: a regular ring seen slightly from
        above, its depth squashed to `squash` of its width. front="bold" draws it as ChemDraw's perspective template
        does: the near edges a bold bar, the edges running back from it tapering to the plain width at the back, all
        joined as one mitred outline; "plain" draws every edge alike. toward=metal (an atom or point) sets the ring
        square to the line from the metal to its centre (a bent metallocene's rings, a ring off to one side); axis=deg
        does the same for a direction; tilt=deg turns the ring in the page directly. rot puts a vertex at that angle in
        the ring's own frame (90: at the back); by default the ring has an edge, not a vertex, where the metal's line
        crosses it: at the front when the metal is in front of the ring (the top ring of ferrocene), at the back when it
        is behind (the bottom ring). The atoms are unlabelled carbons (attach() points substituents straight out of the
        ring); the bonds are free (foreshortened). size: the widest edges in BU (1.45 keeps the flattened ring legible
        next to its labels). eta(metal, ring) to a perspective ring draws its line with depth: behind the near edges,
        in front of the far ones. Returns the atoms, counter-clockwise (seen from above) from the one at `rot`: for
        ferrocene's top ring [back, back left, front left, front right, back right]."""
        R = size / (2 * math.sin(math.pi / n)); c = np.array(center, float)
        P = None if toward is None else (np.array(toward.xy, float) if isinstance(toward, Atom) else np.array(toward, float))
        if P is not None and axis is None and norm(c - P) > 1e-9: axis = ang(c - P)
        if tilt is None:                                   # the ring's frame: +y is whichever half of its axis points up the
            tilt = 0.0 if axis is None else (axis - 90.0 if math.sin(math.radians(axis)) > -1e-9 else axis + 90.0)  # page
        tilt = (tilt + 180.0) % 360.0 - 180.0
        if rot is None:
            back = P is not None and rotv(P - c, -tilt)[1] > 1e-9          # the metal sits behind the ring
            rot = (90.0 if back else 270.0) - 180.0 / n
        ths = [rot + 360.0 * i / n for i in range(n)]
        at = [self.atom("C", c + rotv(np.array([math.cos(math.radians(t)), squash * math.sin(math.radians(t))]) * R, tilt)) for t in ths]
        lim = -0.25 if n == 3 else -0.5
        near = [math.sin(math.radians(t)) < lim - 1e-6 for t in ths]     # the lower part of the ring is nearer the eye
        for i in range(n):
            j = (i + 1) % n; a, b = at[i], at[j]
            if front == "bold" and near[i] and near[j]: bb = self.bond(a, b, style="bold", free=True)
            elif front == "bold" and (near[i] or near[j]):
                bb = self.bond(b, a, style="wedge", free=True) if near[i] else self.bond(a, b, style="wedge", free=True)
                bb.wide = "bold"                                           # its wide end meets the bold bar flush
            else: bb = self.bond(a, b, free=True)
        for x, t in zip(at, ths):
            x._tmpl = "persp"; x._out = ang(rotv(np.array([math.cos(math.radians(t)), squash * math.sin(math.radians(t))]), tilt))
        self._persp = getattr(self, "_persp", []) + [{"atoms": at, "c": c, "R": R, "k": squash, "tilt": tilt}]
        return at
    def sandwich(self, metal="Fe", n=5, at=(0, 0), gap=1.75, squash=0.38, stagger=None, rings=("top", "bottom"),
                 aromatic=True, eta=True, size=1.45, bend=None, open=0.0):
        """Sandwich complex in perspective (ferrocene, other metallocenes, bis(benzene)chromium with n=6): flattened
        rings above and below the metal, bold near edges, an aromatic ellipse in each ring, and lines from the metal
        to the ring centres that pass behind a ring's near edge and in front of its far edge, as in a textbook
        drawing. stagger turns one ring half a step against the other (default: staggered for odd n, the D5d drawing of
        ferrocene; eclipsed for even n, as bis(benzene)chromium is); the metal's line always crosses an edge, never a
        corner. rings=("top",) gives a half-sandwich (then ligate() the metal below). bend=deg draws a bent metallocene
        (Cp2TiCl2: bend=130, the ring-metal-ring angle): each ring square to its own line from the metal, the pair opening
        towards `open` (deg, default 0: to the right), where ligate(M, "bent", up=..., mid=..., down=...) puts the other
        ligands. Returns (metal, [ring atoms ...])."""
        M = self.atom(metal, at); out = []; at = np.array(at, float); half = 180.0 / n
        if stagger is None: stagger = n % 2 == 1
        if bend is not None: M._open = float(open)
        for side in rings:
            top = side == "top"
            if bend is None:
                axis = 90.0 if top else 270.0; back = 90.0 - half       # the lower ring: an edge at the back, where the
                rot = (back + half if stagger else back) if top else back   # metal's line passes in front of it
            else:
                axis = open + 180.0 - bend / 2.0 if top else open + 180.0 + bend / 2.0; rot = None
            ring = self.persp_ring(n, at + dirv(axis) * gap, rot, squash, size=size, toward=M)
            if aromatic: self.deloc(ring)
            if eta:
                c = self.eta(M, ring); c._persp3d = True
            out.append(ring)
        return M, out
    def deloc(self, atoms, charge=0):
        """A delocalised pi system drawn as one hybrid: a ring gets a circle inside it (an ellipse in a perspective
        ring), an open chain (allyl, pentadienyl) dashed partial bonds along its inner side, mitred and symmetric;
        a charge sits at the system's centre, shared by all its atoms rather than on any one (Cp⁻, C7H7⁺, the allyl
        cation and anion). Returns the molecule."""
        atoms = list(atoms); n = len(atoms)
        ring = n >= 3 and all(self.find(atoms[i], atoms[(i + 1) % n]) for i in range(n))
        if ring:                                           # the circle stands for the pi bonds: no Kekulé lines inside it
            for i in range(n): self.find(atoms[i], atoms[(i + 1) % n]).order = 1
        if not ring:
            c = np.mean([a.xy for a in atoms], axis=0)
            for x, y in zip(atoms, atoms[1:]):
                b = self.find(x, y)
                if b is None: raise ValueError(f"deloc: {x} and {y} are not bonded")
                b.order = 1; b.style = "partial"
                b.side = 1 if cross(y.xy - x.xy, c - x.xy) * (1 if b.a is x else -1) > 0 else -1
        self._deloc = getattr(self, "_deloc", []) + [{"atoms": atoms, "charge": charge, "ring": ring}]
        return self
    CHAIR = (66.0, -15.0, 16.0)        # ring-bond directions C1-C2, C2-C3, C3-C4; the other three are parallel to these
    def chair(self, origin=(0, 0), flip=False):
        """Chair cyclohexane as chemists draw it: steep left end, shallow top and bottom edges sloping slightly down to
        the right, the foot (atom 0) at lower left and the head (atom 3) at upper right; opposite ring bonds parallel,
        axial bonds vertical, each equatorial bond parallel to the ring bonds one removed. Every axial and equatorial
        bond is at least 50 deg from the ring bonds at its atom. flip=True draws the ring-flipped chair (the mirror image
        top to bottom: the same carbons, the head and foot swapped), where every axial position becomes equatorial on the
        same face. Returns (atoms, ax, eq): the axial and equatorial directions (deg) at each atom."""
        o = np.array(origin, float); a, b, c = self.CHAIR; dirs = [a, b, c, a + 180, b + 180, c + 180]
        if flip: dirs = [-d for d in dirs]
        p = o.copy(); at = []
        for d in dirs:
            at.append(self.atom("C", p)); p = p + dirv(d)
        for i in range(6): self.bond(at[i], at[(i + 1) % 6])
        for x in at: x._tmpl = "chair"                            # perspective template: 2D angle rules do not apply
        up = [False, True, False, True, False, True]
        if flip: up = [not u for u in up]
        ax = [90.0 if u else 270.0 for u in up]
        for x, d in zip(at, ax): x._ax = d                         # (check()'s trans-diaxial test; turned by rotate())
        for i, x in enumerate(at):                                 # depth: the upper long edge is the back one, so an
            x.z = 0.0 if i in (0, 3) else (-0.5 if (i in (1, 2)) != flip else 0.5)   # axial bond crossing it is in front
        cen = np.mean([x.xy for x in at], axis=0); eq = []
        for i in range(6):
            d = dirs[(i + 1) % 6]                                  # ring bond one removed is parallel to the equatorial bond
            e = d if np.dot(dirv(d), at[i].xy - cen) > 0 else d + 180
            eq.append(e % 360)
        return at, ax, eq
    def chair_flip(self, origin=(0, 0)):
        """The ring-flipped chair (chair(flip=True)): a substituent axial on atom i in chair() is equatorial on atom i
        here, on the same face of the ring, and vice versa."""
        return self.chair(origin, flip=True)
    def newman(self, front, back, front_rot=90.0, back_rot=30.0, at=(0, 0), r=0.42, dihedral=None):
        """Newman projection: front=[3 labels] on bonds from the centre, back=[3 labels] from the circle edge (None: a
        bare bond). An eclipsed conformation (back_rot = front_rot, mod 120) has its back bonds turned 25 deg (up to 40
        where a back bond would pass a front label), so both sets show, and is drawn at the staggered size, a back bond
        longer only where its label needs room (the front bonds too where no turn and length clear the labels).
        dihedral= sets back_rot from the angle between the first front and first back groups: degrees, or "anti",
        "gauche", "eclipsed", "fully eclipsed" (list the largest group first on each carbon). Returns (front C, back C, front atoms, back atoms); the C-C bond between the two carbons, seen end on, is there but not
        drawn, for curly arrows (an E2: (back C, H) into (front C, back C)) and validate()."""
        if dihedral is not None:
            if isinstance(dihedral, str) and dihedral.lower() not in _TORSION: raise ValueError(f"newman: unknown dihedral {dihedral!r}; one of {', '.join(_TORSION)} or degrees")
            back_rot = front_rot - (_TORSION[dihedral.lower()] if isinstance(dihedral, str) else dihedral)
        c = np.array(at, float); f = self.atom("C", c); bk = self.atom("C", c, hidden=True); bk.clear = None
        self._newman = getattr(self, "_newman", []) + [(f, r)]
        L = 1.15                                                   # a little longer than 1, for room between the labels
        L, sp = _newman_back(front, back, front_rot, back_rot, r, L) if abs((back_rot - front_rot + 60) % 120 - 60) < 30 else \
            (L, [(back_rot + 120 * i, L) for i in range(3)])             # (near eclipsed: back labels clear of their partners)
        fs = [self.attach(f, front_rot + 120 * i, front[i] or "C", length=L) for i in range(3)]
        bs = [self.attach(bk, t, back[i] or "C", length=x) for i, (t, x) in enumerate(sp)]
        self.bond(f, bk)._endon = True
        for b in self.bonds:
            if b.a in (f, bk) or b.b in (f, bk): b.free = True
        f._tmpl = bk._tmpl = "newman"; bk._newman_r = r; f._newman_pair = bk; bk._newman_pair = f; return f, bk, fs, bs
    def stereo(self, center, other, kind="wedge"):
        """Set the bond center-other to 'wedge' (towards viewer), 'hash' (away), 'wavy' (unknown), 'bold' or 'plain',
        always with the narrow end on the stereocentre."""
        b = self.find(center, other)
        if b is None: raise ValueError("stereo: no bond between these atoms")
        if kind not in ("wedge", "hash", "wavy", "bold", "plain"): raise ValueError(f"stereo: kind {kind!r}: wedge, hash, wavy, bold or plain")
        if b.a is not center: b.a, b.b = b.b, b.a
        b.style = kind; return b
    def bridge(self, a, b, k, away=None, labels=None):
        """k new atoms joining a and b with unit bonds on a symmetric arc (chelate or bridged rings),
        bulging away from atom `away` (e.g. the metal), by default to the side with more room. labels={i: 'O'} sets new
        atom labels."""
        c = norm(b.xy - a.xy); n = k + 1
        if not 0 < c < n: raise ValueError("bridge: atoms must be closer than k+1 bond lengths")
        theta = lambda R: n * 2 * math.asin(1 / (2 * R))
        lo, hi = 1 / (2 * math.sin(math.pi / n)) + 1e-12, 1e6
        for _ in range(200):
            R = (lo + hi) / 2
            if 2 * R * math.sin(theta(R) / 2) < c: lo = R
            else: hi = R
        R = (lo + hi) / 2; th = theta(R); beta = th / n; out = perp(unit(b.xy - a.xy)); mid = (a.xy + b.xy) / 2
        def arc(o):
            C = mid - o * R * math.cos(th / 2); fa = ang(a.xy - C)
            sg = min((1, -1), key=lambda s: norm(C + R * dirv(fa + s * math.degrees(th)) - b.xy))
            return [C + R * dirv(fa + sg * math.degrees(beta) * (i + 1)) for i in range(k)]
        if away is not None: out = -out if np.dot(away.xy - mid, out) > 0 else out
        else: out = max((out, -out), key=lambda o: round(min([norm(p - y.xy) for p in arc(o) for y in self.atoms
                        if y is not a and y is not b and not y.hidden] + [9.0]), 2))   # (ties: the old side)
        new = [self.atom((labels or {}).get(i, "C"), p) for i, p in enumerate(arc(out))]
        seq = [a] + new + [b]
        for i in range(n): self.bond(seq[i], seq[i + 1])
        return new
    # --- editing between mechanism steps
    def copy(self, keep_lps=False):
        """Deep copy for the next mechanism step (same names/uids, same coordinates). Lone pairs and site dots (S.dot) are
        dropped: they belong to the step they are drawn in (a Nu that has reacted is no longer one); a carbene's or
        nitrene's pairs from from_smiles() or from_molfile() are its chemistry and stay (keep_lps=True keeps every pair)."""
        m = _copy.deepcopy(self); m._moved = set(); m._fresh = set()
        for b in m.bonds: b._ez = None                  # (from_smiles()'s E/Z holds its own drawing, not an edited step)
        for a in m.atoms:
            a._g = None; a.site = None; a._site = None; a._arrowed = False; a._sn2_lg = None; a._jn = None; a._ubs = None   # (an SN1's next step: racemic)
            if not keep_lps: a.lps = [l for l in a.lps if l.own]
        return m
    def numbered(self, start=1):
        """A reference drawing for a step list: a copy with every atom numbered start, start + 1, ... (in self.atoms
        order, each number beside its atom; hidden atoms, an eta centroid or a floating bond's anchor, get none). The
        numbers stay with the atoms of this molecule and of every step copied from it, so the user can write
        "lp on N1 -> H5" and num(1), num(5) find those atoms in any step."""
        for a in self.atoms: a.ref = None
        for k, a in enumerate([x for x in self.atoms if not x.hidden]): a.ref = start + k
        m = self.copy()
        for a in m.atoms: a.number = a.ref
        return m
    def num(self, k):
        """The atom numbered k in the reference drawing (numbered()), in this molecule or any step copied from it."""
        for a in self.atoms:
            if getattr(a, "ref", None) == k: return a
        raise KeyError(f"no atom numbered {k} here (numbered() first; merged reagents keep their own numbers)")
    def map(self, k):
        """The atom carrying atom-map number k in the SMILES ([OH-:1] -> map(1)), in this molecule or any step copied or
        merged from it: a handle for curly arrows and the step helpers without drawing a numbered reference first."""
        hit = [a for a in self.atoms if getattr(a, "mapno", None) == k]
        if len(hit) == 1: return hit[0]
        if hit: raise KeyError(f"map number {k} is on {len(hit)} atoms here (give each SMILES its own numbers)")
        raise KeyError(f"no atom with map number {k} here (write it in the SMILES: [OH-:1], [CH3:2]Br)")
    def __getitem__(self, k):
        if isinstance(k, Atom):
            for a in self.atoms:
                if a.uid == k.uid: return a
            raise KeyError(k)
        for a in self.atoms:
            if a.name == k: return a
        raise KeyError(k)
    get = __getitem__
    def move(self, dx, dy):
        for a in self.atoms: a.xy = a.xy + (dx, dy)
        return self
    def center(self): return np.mean([a.xy for a in self.atoms], axis=0)
    def branch(self, atom, root):
        """Atoms reachable from `atom` without passing through `root` (the substituent hanging off root), with a
        floating substituent drawn across a ring edge in it."""
        seen, todo = {atom.uid: atom}, [atom]; fl = [p for p in self.atoms if getattr(p, "_float", None)]
        while todo:
            x = todo.pop()
            for y in self.nbrs(x) + [p for p in fl if all(z.uid in seen for z in p._float)]:
                if y is not root and y.uid not in seen: seen[y.uid] = y; todo.append(y)
        return list(seen.values())
    def swing(self, atom, pivot, deg):
        """Rotate the branch starting at `atom` about `pivot` by deg (bond lengths unchanged)."""
        br = self.branch(atom, pivot)
        if _ring_back(self, br, pivot):
            raise ValueError("swing: the branch is part of a ring through the pivot (unbond() a ring bond first)")
        for x in br: x.xy = pivot.xy + rotv(x.xy - pivot.xy, deg)
        for x in br: _turn_fixed(x, lambda v: v + deg)
        self._moved = getattr(self, "_moved", set()) | {x.uid for x in br}       # a deliberate move (continuity)
        return self
    def frag(self, atom):
        """Atoms of the connected fragment containing `atom`. A pi system bonded eta-n to a metal is connected to it
        through its centroid, so a sandwich or half-sandwich complex is one fragment (it moves, docks and centres as one)."""
        eta = {}
        for x in self.atoms:
            for y in getattr(x, "_eta", None) or []:
                if y.mol is self: eta.setdefault(x.uid, []).append(y); eta.setdefault(y.uid, []).append(x)
        seen, todo = {atom.uid: atom}, [atom]
        while todo:
            x = todo.pop()
            for y in self.nbrs(x) + eta.get(x.uid, []):
                if y.uid not in seen: seen[y.uid] = y; todo.append(y)
        return list(seen.values())
    @staticmethod
    def _dock_dist(a, b):
        """Standard distance (BU) between two reacting partners: 2.0 for a proton transfer or a lone-pair donor (a
        labelled atom: O, N, S, halide ...), 1.7 between two carbons (an enolate, alkene or organometallic carbon
        attacking a carbon). These are the smallest distances that leave every curly arrow a shaft of 0.8 BU."""
        if a.radical or b.radical: return 2.2                 # two half-arrows share the gap (radical abstraction)
        if a.label == "H" or b.label == "H": return 2.0
        return 2.0 if (a.drawn or b.drawn) else 1.7
    def _gap(self, mover, anchor, pos):
        """Smallest distance (BU) between the moved fragment (positions pos) and everything else, leaving out the
        reacting pair itself."""
        P = [(pos[id(y)], y) for y in _unit(self, mover)]; ids = {id(y) for _, y in P}
        out = [norm(p - q.xy) for p, y in P for q in self.atoms if id(q) not in ids and not q.hidden and not (y is mover and q is anchor)]
        return min(out + [9.0])
    def dock(self, atom, target, angle, dist=None):
        """Place `atom` dist BU from `target` along `angle`: moves atom's fragment if both are in this Mol,
        otherwise the whole molecule. dist=None takes the standard distance (_dock_dist: 2.0 BU for a proton transfer
        or a lone-pair donor, 1.7 BU carbon to carbon). deprotonate(), protonate() and attack() choose the angle too.
        An atom of another Mol docked against this one is merged in (as attack() does), so arrows and validate() see it."""
        if target in self.atoms and atom not in self.atoms: atom = self._adopt(atom)
        if target in self.atoms: _apart(self, atom, target)
        if dist is None:                                        # the standard distance, a little more if that would crowd
            d0 = self._dock_dist(atom, target)                  # the reagent's other atoms against the substrate
            if target in self.atoms and atom in self.atoms:
                for k in range(7):
                    dist = d0 + 0.1 * k; dv = target.xy + dirv(angle) * dist - atom.xy
                    if self._gap(atom, target, _seat(self, atom, {id(y): y.xy + dv for y in _unit(self, atom)})) >= 1.1: break
            else: dist = d0
        d = target.xy + dirv(angle) * dist - atom.xy
        if target in self.atoms:
            u = _unit(self, atom); pos = _seat(self, atom, {id(x): x.xy + d for x in u})
            for x in u: x.xy = pos[id(x)]
            _unpair(self, u)
            self._moved = getattr(self, "_moved", set()) | {x.uid for x in u}   # a deliberate move (continuity)
            for x, y in ((atom, target), (target, atom)):  # a lone CH3, HO-, Et3N reads with its anchor towards the partner
                if not self.nbrs(x) and x.ldir is None and len(label_units(x.label)) > 1 and not re.search(r"[_^<]", x.label) \
                        and not _formula_only(x.label):     # (PF6, BF4: a formula is never written backwards)
                    cx = float(np.cos(np.radians(ang(y.xy - x.xy))))
                    if cx > 0.3: x._face = "left"
                    elif cx < -0.3: x._face = "right"
            return self
        return self.move(*d)
    # --- intent-level placement of reagents (standard distance and angle chosen by rule)
    def _adopt(self, x, donor=False):
        """x as an atom of this Mol: a stock reagent Mol (hydroxide() ...) or an atom of another Mol is merged in (and so
        counts as the newly added species of this step); returns the atom. A Mol without .key gives its first atom, or
        with donor=True (a base, a nucleophile) its donor atom: an anion, else an atom with lone pairs drawn, else its
        first N, O, S or P (pyridine from SMILES gives its N)."""
        if isinstance(x, Mol):
            k = getattr(x, "key", None)
            if k is None and donor:
                for test in (lambda a: a.charge < 0, lambda a: bool(a.lps), lambda a: self._elem(a) == "N",
                             lambda a: self._elem(a) == "O", lambda a: self._elem(a) in ("S", "P")):
                    k = next((a for a in x.atoms if test(a)), None)
                    if k is not None: break
            k = k or (x.atoms[0] if x.atoms else None)
            if k is None: raise ValueError("empty reagent Mol")
            _take(self, x, k); self.merge(x); return k
        if x not in self.atoms: _take(self, x.mol, x); self.merge(x.mol)
        return x
    def _proton(self, x):
        """The H an acid gives up, adopted like _adopt(): an H atom; of a reagent Mol its .h (water()), its key if that is
        an H or a lone species written with its H (H3O+, HCl), else its one H on a heteroatom (a hand-built acid).
        Anything else is refused: docking another atom as the proton turns the arrows into nonsense."""
        if isinstance(x, Mol):
            k = getattr(x, "h", None) or getattr(x, "key", None)
            if k is None or (_iso_split(k.label)[1] != "H" and x.nbrs(k)):     # (an H, D or T)
                hs = [a for a in x.atoms if _iso_split(a.label)[1] == "H" and len(x.nbrs(a)) == 1 and x.nbrs(a)[0].drawn]
                if len(hs) != 1: raise ValueError("protonate: say which H the acid gives up (pass that H atom, or set the acid's .key to it)")
                k = hs[0]
            _take(self, x, k); self.merge(x); return k
        x = self._adopt(x)
        if _iso_split(x.label)[1] != "H" and self.nbrs(x): raise ValueError(f"protonate: {x!r} is not a proton (pass the acid's H atom)")
        return x
    def _settle(self, x, P, t_in, tx=None, commit=True):
        """Put x at P (BU) with its fragment turned so that t_in (deg, from x towards its partner) lands on one of the
        directions tx at x (deg, in the fragment's current frame; by default x's standard directions for a new bond, as
        if it were the bond x is about to make; an H keeps its own bond in line). Of the turns (and mirror images) that do
        this, the one with most room wins. Returns {id(atom): new xy}."""
        fx = _unit(self, x); ids = {id(y) for y in fx}; keep_at, keep_b = self.atoms, self.bonds
        nb = self.nbrs(x)
        if tx is None:
            if _iso_split(x.label)[1] == "H" and len(nb) == 1: tx = [ang(x.xy - nb[0].xy)]
            elif not nb: tx = [t_in]
            else:
                try:
                    self.atoms = list(fx); self.bonds = [bb for bb in keep_b if id(bb.a) in ids]
                    tx = self.std_dirs(x)
                finally: self.atoms, self.bonds = keep_at, keep_b
        stereo = any(bb.style in ("wedge", "hash") for bb in self.bonds if id(bb.a) in ids)
        rest = [y.xy for y in self.atoms if id(y) not in ids and not y.hidden]; P = np.asarray(P, float); P0 = x.xy.copy()
        def place(t, mir):
            u = dirv(t); out = {}
            for y in fx:
                v = y.xy - P0
                if mir: v = 2 * (v @ u) * u - v
                out[id(y)] = P + rotv(v, t_in - t)
            return _seat(self, x, out)
        opts = [(t, mir) for t in tx for mir in ((False, True) if not stereo and len(fx) > 2 else (False,))]
        def room(o):
            pos = place(*o); d = [norm(pos[id(y)] - q) for y in fx if y is not x for q in rest]
            return round(min(d + [9.0]), 2)
        t, mir = max(opts, key=lambda o: (min(room(o), 1.2), -opts.index(o)))
        pos = place(t, mir)
        if commit:
            rot = t_in - t; self._moved = getattr(self, "_moved", set()) | {y.uid for y in fx}   # deliberate (continuity)
            for y in fx:
                y.xy = pos[id(y)]; _turn_fixed(y, lambda v: (2 * t - v if mir else v) + rot)
            _unpair(self, fx)                                   # (placed: unpaired)
            if not nb and x.ldir is None and len(label_units(x.label)) > 1 and not re.search(r"[_^<]", x.label) \
                    and not _formula_only(x.label):
                cx = math.cos(math.radians(t_in))           # a lone HO-, EtO-, Et3N reads with its anchor towards the partner
                if cx > 0.3: x._face = "left"               # (while it stays lone: once bonded, its bonds decide)
                elif cx < -0.3: x._face = "right"
        return pos
    def _fresh_side(self, x, y):
        """True if y's species was added to this step (merged in) and x's was not: then y is the one that moves."""
        fr = getattr(self, "_fresh", set())
        return any(id(a) in fr for a in self.frag(y)) and not any(id(a) in fr for a in self.frag(x))
    def _box_hw(self, pos):
        """(height, area) of the drawing's atom box with some atoms moved (pos: {id: xy}); schemes run left to right, so
        a lower panel is the more compact one."""
        P = np.array([pos.get(id(a), a.xy) for a in self.atoms if not a.hidden])
        if not len(P): return 0.0, 0.0
        w, h = P.max(0) - P.min(0) + 1.0; return float(h), float(w * h)
    def _free_dirs(self, a, min_sep=55):
        """Directions (deg, 5-deg grid) at least min_sep from every bond at a and not pointing into a ring through a."""
        occ = [ang(n.xy - a.xy) for n in self.nbrs(a)]; out = []; rings = []
        for n in self.nbrs(a):
            r = self.ring_of(self.find(a, n))
            if r: rings.append(np.mean([y.xy for y in r], axis=0))
        for t in range(0, 360, 5):
            if occ and min(abs(adiff(t, o)) for o in occ) < min_sep: continue
            if any(abs(adiff(t, ang(c - a.xy))) < 60 for c in rings): continue
            out.append(float(t))
        return out
    def _new_bond_dirs(self, a, other):
        """Standard directions for a new bond at a, judged within a's own fragment (other's fragment left out)."""
        fo = {id(y) for y in self.frag(other)}; keep_at, keep_b = self.atoms, self.bonds
        try:
            self.atoms = [y for y in keep_at if id(y) not in fo]; self.bonds = [b for b in keep_b if id(b.a) not in fo]
            if not self.nbrs(a): return [float(t) for t in range(0, 360, 30)]
            return self.std_dirs(a)
        finally: self.atoms, self.bonds = keep_at, keep_b
    def _sight(self, mover, anchor, pos):
        """Clearance (BU) of the straight run from the mover (at pos) to the anchor: the nearest other atom's distance
        from it. The arrow between them runs there, so a substituent within about 30 deg of that line is in its way."""
        P = pos[id(mover)]; Q = anchor.xy; ids = {id(y) for y in self.frag(mover)}; v = Q - P; L2 = max(float(v @ v), 1e-9)
        d = [norm(P + v * max(0.0, min(1.0, float((q - P) @ v) / L2)) - q) for q in   # (a counter-ion: where it goes)
             [pos.get(id(y), y.xy) for y in self.atoms if id(y) not in ids and y is not anchor and not y.hidden]]
        return min(d + [9.0])
    def _place_pair(self, mover, anchor, dist, tiers, mover_dirs, memo, sight=False):
        """Move mover's fragment next to anchor: dist BU along a direction from `tiers` (lists of directions in the
        anchor's frame, the first tier preferred), turned so one of mover_dirs (None: its standard directions) points back
        at the anchor. Choice: the first tier with a spot clear of everything (1.1 BU, atom to atom; with sight=True also
        a clear straight run to the anchor, 0.5 BU from other atoms, for the arrow of an attack, and no label on one text
        line with another, close enough to read as one word), at the standard
        distance if possible (else up to 0.4 BU more), then the lowest and most compact drawing, then the direction
        remembered from an earlier step (attribute `memo` on the anchor, kept by copy())."""
        _apart(self, mover, anchor); prev = getattr(anchor, memo, None); best = None
        for gs in ((0.0, 0.2, 0.4), (0.7, 1.0)):        # farther out only when no direction is clear nearer (a big partner)
            for tier in [tr for tr in tiers if tr]:
                scored = []
                for k, t in enumerate(tier):
                    for g in gs:
                        pos = self._settle(mover, anchor.xy + dirv(t) * (dist + g), t + 180.0, tx=mover_dirs, commit=False)
                        cl = self._gap(mover, anchor, pos)
                        if sight and (self._sight(mover, anchor, pos) < 0.5 or _line_clash(self, mover, anchor, pos)): cl = min(cl, 1.0)
                        if cl >= 1.1 or g == gs[-1]: break
                    same = prev is not None and abs(adiff(t, prev)) < 1; hh, ar = self._box_hw(pos)
                    scored.append(((cl >= 1.1), -g, round(min(cl, 1.1), 2), -round(hh, 1), -round(ar, 0), same, -k, t, g))
                top = max(scored)
                if top[0] or best is None or top[:3] > best[:3]: best = top
                if top[0]: break
            if best[0]: break
        t, g = best[-2], best[-1]
        self._settle(mover, anchor.xy + dirv(t) * (dist + g), t + 180.0, tx=mover_dirs)
        setattr(anchor, memo, float(t) % 360); return t
    def deprotonate(self, base, H, dist=None):
        """Place a base to remove proton H: in line with the X-H bond, beyond the H, dist BU from it (2.0 by default),
        turned so the base's own substituents point away on standard angles (a lone HO-, EtO- or Et3N reads with its
        anchor towards the H). If that spot is crowded, the nearest clear direction within 60 deg is used. `base` is an
        atom or a stock reagent such as hydroxide() (merged in). The species added in this step is the one that moves:
        normally the base; if the molecule carrying H was the one just added, it is placed against the base instead.
        Returns the base atom."""
        base = self._adopt(base, donor=True); X = self.nbrs(H)
        if len(X) != 1: raise ValueError("deprotonate: the H must have exactly one bond (to the atom it leaves)")
        t0 = ang(H.xy - X[0].xy); dist = self._dock_dist(base, H) if dist is None else dist
        if self._fresh_side(base, H): self._place_pair(H, base, dist, [self._new_bond_dirs(base, H)], [t0], "_dep_t")
        else: self._place_pair(base, H, dist, [[t0], [t0 + 15, t0 - 15], [t0 + 30, t0 - 30], [t0 + 45, t0 - 45], [t0 + 60, t0 - 60]], None, "_dep_t")
        return base
    def protonate(self, H, acceptor, dist=None, angle=None):
        """Place an acid so its proton H points at `acceptor`, dist BU away (2.0 by default) along the acceptor's free
        standard direction (where the new bond will point), with the acid's own H-A bond in line. `H` is the acid's H
        atom or a stock acid such as hydronium() or acid("Cl") (merged in). If that spot is crowded, the nearest clear
        direction within 60 deg is used. The species added in this step moves: normally the acid. Returns the H atom."""
        H = self._proton(H); dist = self._dock_dist(H, acceptor) if dist is None else dist
        A = self.nbrs(H); tH = [ang(H.xy - A[0].xy)] if len(A) == 1 else None
        if self._fresh_side(H, acceptor):
            self._place_pair(acceptor, H, dist, [tH or [0.0]], None, "_prot_t")
        else:
            ds = [angle] if angle is not None else self._new_bond_dirs(acceptor, H)
            tiers = [ds] + ([[d + s * k for d in ds for s in (1, -1)] for k in (15, 30, 45, 60)] if angle is None else [])
            self._place_pair(H, acceptor, dist, tiers, tH, "_prot_t")   # (crowded: the nearest clear turn, as deprotonate())
        return H
    def attack(self, nu, E, dist=None, angle=None):
        """Place nucleophile `nu` and electrophile E for attack, dist BU apart (2.0 from a lone-pair donor, 1.7 from a
        carbon): the nucleophile comes in anti to the leaving group of a saturated centre (SN2); to a C=O or C=N carbon in
        the free sector closest to 107 deg from the multiple bond (Burgi-Dunitz, as far as a flat drawing allows);
        otherwise along E's freest standard direction. The partner added in this step moves (normally the nucleophile, or
        the electrophile when it is the one just merged in), turned so its own substituents point away on standard
        angles; a moving partner with bonds of its own keeps them on the 30-degree grid, so the approach is the nearest
        grid direction (120 deg from a C=O). Of several equally good spots the most compact drawing wins, then the one
        used in an earlier step.
        `nu` is an atom or a stock reagent (hydroxide(), halide("I") ...). Returns the nucleophile atom."""
        nu = self._adopt(nu, donor=True); _apart(self, nu, E); dist = self._dock_dist(nu, E) if dist is None else dist
        fo = {id(y) for y in _unit(self, nu)}; keep = self.atoms; sn2 = False
        try:
            self.atoms = [y for y in keep if id(y) not in fo]; free = self._free_dirs(E) or self._free_dirs(E, 40) or [self.free_angle(E)]
            nbs = [(n, self.find(E, n)) for n in self.nbrs(E)]
            lg = [n for n, b in nbs if b.order == 1 and n.drawn and (label_units(n.label)[0] in ("Cl", "Br", "I")
                  or n.label in ("OTs", "OMs", "OTf", "ONs", "OBs", "OH2", "N2", "SMe2", "NMe3") or n.charge > 0
                  or n.label in ("O", "S") and any(x.charge > 0 for x in self.nbrs(n) if x is not E))]   # O-P+Ph3 (Mitsunobu,
                                                                                                 # Appel), O-S+Me2
            rank = ("N2", "OTf", "I", "Br", "ONs", "OBs", "OTs", "OMs", "Cl", "OH2", "SMe2", "NMe3")   # of two, the better
            lg.sort(key=lambda n: rank.index(n.label) if n.label in rank else len(rank))           # leaving group (CHFClBr: Br)
            mult = [n for n, b in nbs if b.order >= 2 and n.drawn]
            plan = self._cross_plan(E) if (mult and angle is None) else None
            rc = [np.mean([y.xy for y in r], axis=0) for r in (self.ring_of(self.find(E, n)) for n in self.nbrs(E)) if r]
            inring = lambda t: any(abs(adiff(t, ang(q - E.xy))) < 60 for q in rc)
            if angle is not None: cands = [float(angle)]
            elif plan is not None and self._relay(E, plan[0]) is not None: cands = [plan[1]]
            elif lg:                                       # SN2: from the back, straight anti to the leaving group (a group
                anti = ang(E.xy - lg[0].xy) % 360          # beside that line nudges it below); only a ring in the way, which
                cands = [anti if not inring(anti) else min(free, key=lambda t: abs(adiff(t, anti)))]; sn2 = True   # a flat
                # drawing cannot get behind, falls back to the free direction nearest the back
            elif mult:
                tm = ang(mult[0].xy - E.xy); sc = {t: abs(abs(adiff(t, tm)) - 107.0) for t in free}; lo = min(sc.values())
                cands = sorted([t for t in free if sc[t] <= lo + 0.5], key=lambda t: sc[t])
            else: cands = [self.free_angle(E)]
            pick = (lambda t: sc[t]) if (mult and not sn2 and angle is None and plan is None) else (lambda t: abs(adiff(t, cands[0])))
            alt = sorted([t for t in free if all(abs(adiff(t, u)) > 1e-6 for u in cands)], key=pick)   # if those are blocked
        finally: self.atoms = keep
        E._lg_uid = lg[0].uid if sn2 else None             # (join() before release(): the centre stays, the bond comes anti)
        fresh = self._fresh_side(nu, E)
        if angle is None and nbs and len(self.frag(E if fresh else nu)) > 1:
            # the partner that moves has bonds of its own: keep them on the 30-degree grid of E's bonds (a structure is
            # never drawn tilted), so the approach is the nearest grid direction to the rule's (120 deg from a C=O for 107)
            ref = ang(nbs[0][0].xy - E.xy); snap = []
            for t in cands:
                u = float((ref + 30.0 * round(adiff(t, ref) / 30.0)) % 360)
                if all(abs(adiff(u, w)) > 1e-6 for w in snap): snap.append(u)
            cands = snap; snap = []
            for t in alt:
                u = float((ref + 30.0 * round(adiff(t, ref) / 30.0)) % 360)
                if all(abs(adiff(u, w)) > 1e-6 for w in snap + cands): snap.append(u)
            alt = snap
        if fresh:                                          # the electrophile just added comes to the nucleophile; a
            ds = self._new_bond_dirs(nu, E)                # crowded spot turns up to 60 deg, as for protonate()
            self._place_pair(E, nu, dist, [ds] + [[d + s * k for d in ds for s in (1, -1)] for k in (15, 30, 45, 60)],
                             cands, "_atk_t", sight=True)
        elif sn2:                                          # backside attack: as near anti to the leaving group as is clear
            c0 = cands[0]; tiers, seen = [], []            # (a group beside the carbon may block the exact line)
            for dv in (0, 15, 30, 45, 60, 75):
                tr = [u for u in ((c0 + dv) % 360, (c0 - dv) % 360) if all(abs(adiff(u, w)) > 1e-6 for w in seen)
                      and (not inring(u) or inring(c0))]
                if nbs and len(self.frag(nu)) > 1:         # a partner with bonds of its own stays on E's 30-degree grid
                    ref = ang(nbs[0][0].xy - E.xy)
                    tr = [u for u in dict.fromkeys(float((ref + 30.0 * round(adiff(t, ref) / 30.0)) % 360) for t in tr)
                          if all(abs(adiff(u, w)) > 1e-6 for w in seen)]
                if tr: tiers.append(tr); seen += tr
            self._place_pair(nu, E, dist, tiers, None, "_atk_t", sight=True)
        else: self._place_pair(nu, E, dist, [cands] + ([alt] if angle is None else []), None, "_atk_t", sight=True)
        return nu
    def tidy(self, keep=(), scene=None, carbon=False):
        """Standard depiction: fold every explicit H on a heteroatom (O-H, N-H, S-H ...) into that atom's label (OH, NH2,
        H2O for a lone water), and on a condensed carbon label (CH2-H becomes CH3), except H atoms in `keep`, marked
        `deliberate`, or touched by a curly arrow of `scene`.
        carbon=True also makes the same H atoms on skeletal carbons implicit (H2C=O drawn with its H atoms becomes a
        plain CH2 vertex once it is part of a chain). Use it on the last structure of a mechanism, and on
        intermediates for any H the next step does not use."""
        used = {a.uid for a in self.atoms if getattr(a, "_arrowed", False)}     # an arrow drawn on this step uses it
        if scene is not None:
            for c in scene.curlies:
                for x in (c.src, c.dst): used.update(y.uid for y in Scene._xatoms(x))
        kid = {id(k) for k in keep}
        def spare(X, h): return (h.label == "H" and len(self.nbrs(h)) == 1 and self.find(X, h).order == 1
                                 and self.find(X, h).style == "plain" and not (h.charge or h.radical or h.lps)
                                 and h.uid not in used and id(h) not in kid and not getattr(h, "deliberate", False))
        if carbon:
            for X in list(self.atoms):
                if X.label == "C" and not X.drawn and len(self.nbrs(X)) > 1:
                    lost = False
                    for h in [h for h in self.nbrs(X) if spare(X, h)]:
                        if len([y for y in self.nbrs(X) if y.label != "H"]) >= 1:
                            self.unbond(X, h); self.remove(h); lost = True     # unbond: a gem partner back on the bisector
                    if lost:                               # a centre left as a T (join() drew it as a cross) gets 120 deg
                        self._trigonal(X, getattr(X, "_cross", False) and len(self.nbrs(X)) == 3); X._cross = False
        for X in list(self.atoms):
            if not X.drawn or X.hidden or re.search(r"[_^<(]", X.label): continue
            u = label_units(X.label); el = u[0]                # (a counted anchor, N3, is no single atom)
            if el not in ("O", "N", "S", "P", "Se", "Te", "B", "Si") and not (el == "C" and len(u) == 2 and re.fullmatch(r"H\d*", u[1])):
                continue                                   # (a condensed CH or CH2 label takes its H in too: CH2-H is CH3)
            hs = [h for h in self.nbrs(X) if spare(X, h)]
            if not hs: continue
            rest = u[1:]; n0 = 0
            if rest and re.fullmatch(r"H\d*", rest[0]): n0 = int(rest[0][1:] or 1); rest = rest[1:]
            iso = rest and all(_ucore(x) in ("D", "T") for x in rest)      # (OD: its D stays by the anchor, HOD)
            if rest and (len(self.nbrs(X)) > len(hs) or not iso and not all(_sub_unit(x) for x in rest)): continue
            n = n0 + len(hs)
            for h in hs: self.unbond(X, h); self.remove(h)
            hn = "H" + (str(n) if n > 1 else "")
            if iso: X.label = (hn + el if not self.nbrs(X) else el + hn) + "".join(rest)
            elif rest:                                     # a conjugate acid as written: EtO-H is EtOH, Et3N-H+ Et3NH+
                t = label_units(X._typed); k = t.index(el) if el in t else 0
                tail = t[k + 1:][1:] if t[k + 1:] and re.fullmatch(r"H\d*", t[k + 1]) else t[k + 1:]
                X.label = "".join(t[:k + 1] + [hn] + tail) if k else "".join(tail) + el + hn
            else: X.label = (hn + el) if not self.nbrs(X) else (el + hn)
            self._trigonal(X, getattr(X, "_cross", False) and len(self.nbrs(X)) == 3); X._cross = False   # as on carbon
        return self
    def unfold(self, atom, n=None):
        """The reverse of tidy() for one atom: a label holding H atoms (OH, NH2, H2O, OH2) becomes the bare element with
        that many explicit H atoms (n of them, if given) on free standard directions, so a protonation, a proton loss
        or an oxonium can draw its O-H bonds. Returns the new H atoms."""
        u = label_units(atom.label); el = u[0]; rest = u[1:]; k = 0
        if u and re.fullmatch(r"H\d*", u[0]) and len(u) == 2:           # H2O written H-first
            k = int(u[0][1:] or 1); el = u[1]
        elif rest and re.fullmatch(r"H\d*", rest[0]) and len(rest) == 1: k = int(rest[0][1:] or 1)
        if not k: raise ValueError(f"unfold: {atom.label!r} holds no H atoms")
        atom.label = el; out = []
        for _ in range(k if n is None else min(n, k)): out.append(self.attach(atom, None, "H"))
        if n is not None and n < k: atom.label = el + "H" + (str(k - n) if k - n > 1 else "")
        return out
    def transfer(self, atom, new_parent, angle=None, length=1.0):
        """Move `atom` (e.g. a proton) from its current partner to `new_parent`, placed on a standard direction."""
        for n in self.nbrs(atom): self.unbond(atom, n)
        if angle is None: angle = _gem(self, new_parent, atom.label, length)     # a gem pair or a cross, as join()
        if angle is None: angle = self.free_angle(new_parent, length)
        atom.xy = new_parent.xy + dirv(angle) * length; self.bond(new_parent, atom)
        self._moved = getattr(self, "_moved", set()) | {atom.uid}           # a deliberate move (continuity)
        return atom
    def remove_frag(self, atom):
        for x in self.frag(atom): self.remove(x)
    def merge(self, other):
        """Take every atom and bond of `other` (a reagent drawn as its own Mol) into this Mol, positions unchanged, so
        both can be docked, joined and validated as one step. Returns self."""
        if other is self: return self
        self._fresh = getattr(self, "_fresh", set()) | {id(a) for a in other.atoms}
        uids = {a.uid for a in self.atoms}
        names = {a.name for a in self.atoms if a.name is not None}   # names stay unique: a merged atom whose name is taken
        for a in other.atoms:                                          # here gets a prime (a second from_smiles Mol's 8 is
            if a.name is not None and a.name in names:                 # 8'), so m[8] is still this molecule's own atom 8
                n = f"{a.name}'"
                while n in names: n += "'"
                a.name = n
            if a.name is not None: names.add(a.name)
            if a.uid in uids: a.uid = next(_UID)                       # so do uids (a copy of a molecule already here)
            uids.add(a.uid)
        _pair(self, other)                                             # a salt's ions and counter-ions
        for a in other.atoms: a.mol = self; self.atoms.append(a)
        self.bonds += other.bonds; other.atoms, other.bonds = [], []; _hyb(other, lambda at: False, self)
        return self
    def _cross_plan(self, x):
        """For a centre about to take a fourth substituent: if x has three bonds at about 120 deg to each other (none in a
        ring, none a wedge or hash), the turns that redraw it as a cross (bonds along 0/90/180/270 deg, each existing bond
        turned as little as possible, at most 60 deg) and the free arm of the cross: ({atom: new angle}, free angle),
        else None. A tetrahedral intermediate is drawn this way, not with the new bond squeezed between two others."""
        nb = self.nbrs(x)
        if len(nb) != 3: return None
        for n in nb:
            b = self.find(x, n)
            if b.style in ("wedge", "hash", "bold", "wavy") or self.ring_of(b): return None
        th = sorted(ang(n.xy - x.xy) % 360 for n in nb)
        if not all(100 <= (th[(i + 1) % 3] - th[i]) % 360 <= 140 for i in range(3)): return None
        best = None
        for perm in itertools.permutations((0.0, 90.0, 180.0, 270.0), 3):
            rot = [adiff(t, ang(n.xy - x.xy)) for n, t in zip(nb, perm)]
            key = (round(max(abs(r) for r in rot), 1), round(sum(abs(r) for r in rot), 1), perm)
            if best is None or key < best[0]: best = (key, perm)
        if best[0][0] > 60.0: return None
        free = [t for t in (0.0, 90.0, 180.0, 270.0) if t not in best[1]][0]
        return {n: t for n, t in zip(nb, best[1])}, free
    def _relay(self, x, targets, ignore=()):
        """Turn each substituent branch of x about x so its bond to x points along targets[atom] (deg). Returns the new
        positions {id(atom): xy}, or None if a branch runs back into x (a ring) or would come within 0.9 BU of another
        atom (atoms in `ignore` left out)."""
        ign = {id(y) for y in ignore}; pos = {}; owner = {}
        for n, t in targets.items():
            br = self.branch(n, x)
            if _ring_back(self, br, x): return None
            r = adiff(t, ang(n.xy - x.xy))
            for y in br: pos[id(y)] = x.xy + rotv(y.xy - x.xy, r); owner[id(y)] = id(n)
        others = [y for y in self.atoms if id(y) not in ign and y is not x]
        for y in others:
            if id(y) not in pos: continue
            for z in others:
                if z is y or owner.get(id(z)) == owner[id(y)]: continue
                if norm(pos[id(y)] - pos.get(id(z), z.xy)) < 0.9: return None
        return pos
    def _apply_pos(self, x, pos):
        """Move atoms to pos (from _relay), turning their fixed lone pairs with them; recorded as a deliberate move."""
        for y in self.atoms:
            if id(y) in pos:
                r = ang(pos[id(y)] - x.xy) - ang(y.xy - x.xy) if norm(y.xy - x.xy) > 1e-9 else 0.0
                y.xy = pos[id(y)]; _turn_fixed(y, lambda v: v + r)
        self._moved = getattr(self, "_moved", set()) | {y.uid for y in self.atoms if id(y) in pos}
    @staticmethod
    def _lab_w(x):
        """Rough extra half-width (BU) of a label beyond one letter, for layout choices (Me 0.15, OMe 0.3; none for C, H, O)."""
        if not x.drawn: return 0.0
        return 0.15 * max(0, len(re.sub(r"[^A-Za-z]", "", re.sub(r"<[^>]*>", "", x.label))) - 1)
    def join(self, a, b, angle=None, order=1, length=1.0, style="plain"):
        """Make the bond a-b between two fragments of this Mol and lay the smaller fragment out on it: the new bond is
        `length` BU long along the standard free direction at the larger fragment's atom (or `angle`), and the moved
        fragment is turned so the new bond takes a standard direction at its own atom too. The moved atoms are
        recorded, so continuity() treats them as the deliberate move of this step, not drift. Returns the bond."""
        for x in (a, b):
            if x not in self.atoms: raise ValueError(f"join: {x!r} is not in this Mol (merge its molecule in first)")
        fa, fb = self.frag(a), self.frag(b); ends = (a, b)     # the bond runs a->b as asked (a wedge's narrow end, a donor)
        if self.find(a, b): raise ValueError("join: the atoms are already bonded; use bond(a, b, order=, style=) to change that bond")
        if any(x is b for x in fa):
            raise ValueError(f"join: {a!r} and {b!r} are in one molecule, so this bond closes a ring, which join() cannot lay "
                             "out: build the ring product (from_smiles(), ring()), then copy() it and break the new bond for "
                             "the earlier step (unbond(), swing() to open it out); bond() adds it only where the atoms "
                             "already stand about 1 BU apart")
        sn = lambda x: getattr(x, "_sn2", None) is not None or getattr(x, "_sn2_lg", None) is not None or _lgn(self, x) is not None
        if sn(b) and not sn(a) or len(fb) > len(fa) and not (sn(a) and not sn(b)):   # the smaller fragment (fb, holding b)
            a, b, fa, fb = b, a, fb, fa                    # moves; an SN2 centre's stays, a larger nucleophile coming to it
        sn2 = getattr(a, "_sn2", None); a._sn2 = None
        lgc = a if getattr(a, "_sn2_lg", None) else b if getattr(b, "_sn2_lg", None) else None   # a stereocentre that lost
        lg = lgc._sn2_lg if lgc is not None and style == "plain" else None; a._sn2_lg = b._sn2_lg = None   # a wedged group
        auto = lg is not None
        if angle is None and sn2 is not None and abs(adiff(ang(b.xy - a.xy), sn2[0] + 180.0)) <= 45.0:
            # an SN2: the nucleophile came in anti to the group that left, so the new bond takes that line and the other
            # three groups turn over like an umbrella (their places mirrored across the line square to it, wedges kept)
            u = dirv(sn2[0]); byid = {x.uid: x for x in fa}
            if all(k in byid for k in sn2[1]) and {n.uid for n in self.nbrs(a)} == sn2[2]:
                for k, q in sn2[1].items():
                    v = q - a.xy; byid[k].xy = a.xy + v - 2 * (v @ u) * u
                    _turn_fixed(byid[k], lambda t: 2 * (sn2[0] + 90.0) - t)
                self._moved = getattr(self, "_moved", set()) | set(sn2[1])   # (a deliberate move: continuity)
                angle = sn2[0] + 180.0; a._ubs = None
                if lg is not None and lgc is a: style = lg[0]; lg = None   # (the mirrored rest inverts it: the wedge kept)
        um = None                                          # (the leaving group release() will take, the rest turned over)
        if angle is None and sn2 is None and _lgn(self, a) is not None and \
           not any(self.ring_of(self.find(a, n)) for n in self.nbrs(a)):  # attack()ed, its leaving group still on: the
            um = _lgn(self, a); angle = ang(a.xy - um.xy)  # new bond anti to it (release() then turns the rest over)
        if lg is not None:                                 # an SN2 in this step whose leaving group was wedged: the
            style = {"wedge": "hash", "hash": "wedge"}[lg[0]]; lgc._ubs = None   # nucleophile takes its place on the other
            if lgc is a and angle is None: angle = lg[1]   # face (inverted)
        if angle is None and len(fa) == 1:                 # a lone atom: the partner comes in from where it is (H-Br, not Br-H)
            angle = 30.0 * round(ang(b.xy - a.xy) / 30.0)
        if angle is None:                                  # a linear centre (N=C=N, O=C=O) taking a third bond: the new
            nb = [n for n in self.nbrs(a) if not any(n is y for y in fb)]   # bond square to the line, the old two turned
            if len(nb) == 2 and abs(abs(adiff(ang(nb[0].xy - a.xy), ang(nb[1].xy - a.xy))) - 180.0) < 10 and \
               all(self.find(a, n).style == "plain" and not self.ring_of(self.find(a, n)) for n in nb):   # 30 deg away to 120
                ib0 = {id(x) for x in fb}; keep_at = self.atoms
                try: self.atoms = [x for x in keep_at if id(x) not in ib0]; tn = self.free_angle(a, length)
                finally: self.atoms = keep_at
                t1, t2 = tn + 120.0, tn - 120.0; d0 = ang(nb[0].xy - a.xy)
                tg = {nb[0]: t1, nb[1]: t2} if abs(adiff(t1, d0)) <= abs(adiff(t2, d0)) else {nb[0]: t2, nb[1]: t1}
                for flip in (None, nb[0], nb[1]):            # if the turned branches would meet (both hanging on one side),
                    br = self.branch(flip, a) if flip is not None else []    # one is first mirrored across its own bond
                    if any(bb.style in ("wedge", "hash") for bb in self.bonds if any(bb.a is y for y in br)): continue
                    keep_xy = [y.xy.copy() for y in br]; u = unit(flip.xy - a.xy) if flip is not None else None
                    for y in br: v = y.xy - a.xy; y.xy = a.xy + 2 * (v @ u) * u - v
                    pos = self._relay(a, tg, ignore=fb)
                    if pos is not None: self._apply_pos(a, pos); angle = tn; break
                    for y, q in zip(br, keep_xy): y.xy = q
        ib = {id(x) for x in fb}; keep_at, keep_b = self.atoms, self.bonds
        try:                                    # directions judged within each fragment, either one laid out by _gem()
            self.atoms = [x for x in keep_at if id(x) not in ib]
            t_a = _gem(self, a, b.label, length) if angle is None else float(angle)
            if t_a is None: t_a = self.free_angle(a, length, None, order)
            self.atoms = list(fb); self.bonds = [bb for bb in keep_b if id(bb.a) in ib]
            nbb = self.nbrs(b)                  # a linear centre on the moving side (O=C=O, an acylium, R-N=C=O) taking a
            if len(nbb) == 2 and abs(abs(adiff(ang(nbb[0].xy - b.xy), ang(nbb[1].xy - b.xy))) - 180.0) < 10 \
               and all(self.find(b, n).style == "plain" and not self.ring_of(self.find(b, n)) for n in nbb):   # third bond:
                tn = ang(nbb[0].xy - b.xy) + 90.0                                    # its two open to 120 deg, as at a
                pos = self._relay(b, {nbb[0]: tn - 120.0, nbb[1]: tn + 120.0})      # (above), not a T
                if pos is not None: self._apply_pos(b, pos)
            t_b = _gem(self, b, a.label, length)
            tbs = [t_b] if t_b is not None else self.std_dirs(b, None, order) if self.nbrs(b) else [t_a + 180.0]
            if lg is not None and lgc is b: tbs = [lg[1]]
        finally: self.atoms, self.bonds = keep_at, keep_b
        stereo = any(bb.style in ("wedge", "hash") for bb in self.bonds if id(bb.a) in ib)
        P0 = b.xy.copy(); target = a.xy + dirv(t_a) * length; rest = [(x.xy, self._lab_w(x)) for x in fa if x is not a]
        if um is not None:                                 # room judged against a's groups as they will stand once
            u = unit(a.xy - um.xy); gone = {id(y) for y in self.branch(um, a)}   # release() has taken the leaving group
            rest = [(a.xy + (x.xy - a.xy) - 2 * ((x.xy - a.xy) @ u) * u, self._lab_w(x)) for x in fa   # and turned the
                    if x is not a and id(x) not in gone]                                                # rest over
        def place(t_b, mir):
            u = dirv(t_b); out = {}
            for x in fb:
                v = x.xy - P0
                if mir: v = 2 * (v @ u) * u - v                                 # mirror across b's new-bond axis
                out[id(x)] = target + rotv(v, (t_a + 180.0) - t_b)
            return out
        opts = [(t, mir) for t in tbs for mir in ((False, True) if not stereo and len(fb) > 2 else (False,))]
        def room(o):                                       # clearance between atoms, less what wider labels take up
            pos = place(*o); d = [norm(pos[id(x)] - q) - w - self._lab_w(x) for x in fb if x is not b for q, w in rest]
            return round(min(d + [9.0]), 2)
        t_b, mir = max(opts, key=lambda o: (min(room(o), 2.0), -opts.index(o)))
        pos = place(t_b, mir); rot = (t_a + 180.0) - t_b
        for x in fb:
            x.xy = pos[id(x)]; _turn_fixed(x, lambda v: (2 * t_b - v if mir else v) + rot)
        if auto and ends[0] is not lgc: ends = ends[::-1]  # (its narrow end on the centre)
        bd = self.bond(*ends, order, style, free=abs(length - 1) > 1e-9)
        self._moved = getattr(self, "_moved", set()) | {x.uid for x in fb}
        for x in fa + fb:                                  # the H3C- of a lone CH3-OH is a plain vertex once in a chain
            if getattr(x, "_pairc", False) and sum(y.label != "H" for y in fa + fb) > 2:
                x._pairc = False
                if len(self.nbrs(x)) > 0 and not any(y.label == "H" for y in self.nbrs(x)): x.label = "C"; x.show = False
        if order == 1: a._jn, b._jn = b.uid, a.uid      # (an SN2 drawn join() first: release() turns the rest over)
        if order == 1 and style == "plain" and getattr(a, "_ubs", None) is not None: self._inverted(a, b)   # (unbond() first;
        a._ubs = None                                                                     # a style asked for is kept)
        return bd
    def _regular(self, R):
        """Redraw ring R (atoms in ring order) as a regular polygon if an angle in it is more than 20 deg off (the
        cyclopropane's 60 deg left in the six-ring of a fused bicycle opened): placed where it moves its atoms least, an
        edge on the 30-degree grid; each ring atom's own groups move with it, one onto its exterior bisector, two a gem pair
        in the order they stood (wedges read the same). Nothing moves if a group runs back into the ring (another ring fused on)."""
        n = len(R); P = np.array([y.xy for y in R], float); ids = {id(y) for y in R}
        if n > 8 or any(id(z) in ids for v in R for e in self.nbrs(v) if id(e) not in ids for z in self.branch(e, v)): return
        bis = lambda Q, k: ang(2 * Q[k] - Q[k - 1] - Q[(k + 1) % n])
        inner = lambda Q, k: abs(adiff(ang(Q[k - 1] - Q[k]), ang(Q[(k + 1) % n] - Q[k])))
        reg = 180.0 * (n - 2) / n
        if max(abs(inner(P, k) - reg) for k in range(n)) <= 20.0: return
        sg = 1.0 if sum(P[k - 1][0] * P[k][1] - P[k][0] * P[k - 1][1] for k in range(n)) > 0 else -1.0   # ring order's turn
        r = 0.5 / np.sin(np.pi / n); c = P.mean(0); best = None
        for k in range(n):                                 # edge k (R[k] to R[k+1]) along each grid direction
            for g in range(0, 360, 30):
                th = np.radians(g) - sg * (np.pi / 2 + np.pi / n) - sg * 2 * np.pi * k / n   # (vertex 0's polar angle)
                Q = np.array([c + r * dirv(np.degrees(th + sg * 2 * np.pi * j / n)) for j in range(n)])
                cost = round(float(((Q - P) ** 2).sum()), 6)
                if best is None or cost < best[0]: best = (cost, Q)
        Q = best[1]; mv = set()
        for k, v in enumerate(R):                          # its own groups: one on the new exterior bisector, two a gem
            ex = sorted((e for e in self.nbrs(v) if id(e) not in ids), key=lambda e: adiff(ang(e.xy - v.xy), bis(P, k)))
            tg = {e: bis(Q, k) + 30.0 * (2 * i - len(ex) + 1) for i, e in enumerate(ex)} if len(ex) <= 2 else \
                 {e: ang(e.xy - v.xy) + adiff(bis(Q, k), bis(P, k)) for e in ex}   # pair either side, in the order they had
            for e, t in tg.items():
                dt = adiff(t, ang(e.xy - v.xy))
                for y in self.branch(e, v):
                    y.xy = Q[k] + rotv(y.xy - v.xy, dt); _turn_fixed(y, lambda u: u + dt); mv.add(y.uid)
            dv = adiff(bis(Q, k), bis(P, k)); v.xy = Q[k].copy(); _turn_fixed(v, lambda t: t + dv); mv.add(v.uid)
        self._moved = getattr(self, "_moved", set()) | mv  # (a deliberate move: continuity)
    def _spread(self, v, rb, ex):
        """After a three-membered ring at v is opened: v's outside groups to standard angles (two beside a ring: the gem
        pair at the exterior bisector +-30 deg; three on a chain: 120 deg apart, the smaller branches turned; two on a
        chain, left 90 or 150 deg apart by a small ring: set 120 deg about their bisector), the nearer assignment;
        nothing changes if a branch would clash or a wedge at v would read the other way."""
        st = _stand(self, v); od = list(st); h0 = _hand([st[u] for u in od])
        keep = {id(y): y.xy.copy() for y in self.atoms}
        if not rb and len(ex) == 2:
            bis = ang(unit(ex[0].xy - v.xy) + unit(ex[1].xy - v.xy)); sg = 1 if adiff(ang(ex[0].xy - v.xy), bis) > 0 else -1
            if 105 <= abs(adiff(ang(ex[0].xy - v.xy), ang(ex[1].xy - v.xy))) <= 135: return
            fv = {id(y) for y in self.frag(v)}           # (a partner docked for the next bond is not in the way)
            pos = self._relay(v, {ex[0]: bis + sg * 60.0, ex[1]: bis - sg * 60.0}, ignore=[y for y in self.atoms if id(y) not in fv])
            if pos is not None: self._apply_pos(v, pos)
            return
        if rb:
            bis = ang(-(unit(rb[0].xy - v.xy) + unit(rb[1].xy - v.xy)))
            tg = min(({ex[0]: bis + sg * 30.0, ex[1]: bis - sg * 30.0} for sg in (1, -1)),
                     key=lambda t: sum(abs(adiff(d, ang(n.xy - v.xy))) for n, d in t.items()))
            pos = self._relay(v, tg)
            if pos is None: return
            self._apply_pos(v, pos)
        else:                                              # (a partner docked for the next bond is not in the way)
            keep_at = self.atoms; fv = self.frag(v)
            try: self.atoms = [y for y in keep_at if any(y is z for z in fv)]; self._trigonal(v, True)
            finally: self.atoms = keep_at
        cur = _stand(self, v)
        if h0 and _hand([cur[u] for u in od]) != h0:
            for y in self.atoms: y.xy = keep[id(y)]
    def _inverted(self, c, nu):
        """An SN2 drawn with unbond() and join() in one step (either order; a ring opened, an epoxide, a bromonium): stereocentre
        c lost a group (c._ubs, from unbond()) and gained nu. If the drawing shows c retained (or lost its wedge), its wedges
        and hashes are swapped, or nu's bond takes the one that shows it inverted. Not a 1,2-shift (nu bonded to the group
        that left: the migrating group keeps its configuration)."""
        xu, st = c._ubs; c._ubs = None; bn = self.find(c, nu)
        if bn is None or bn.order != 1 or xu == nu.uid: return
        X = next((y for y in self.atoms if y.uid == xu), None)
        if X is not None and (self.find(X, nu) is not None or X is c): return
        nb = {n.uid for n in self.nbrs(c)}; o0 = [u for u in st if u != nu.uid]; o1 = [nu.uid if u == xu else u for u in o0]
        if xu not in o0 or sorted(o1) != sorted(nb): return
        h0 = _hand([st[u] for u in o0])
        def h1(): cur = _stand(self, c); return _hand([cur[u] for u in o1])
        if not h0 or h1() == -h0: return
        bs = [b for b in self.bonds if b.a is c and b.style in ("wedge", "hash") and b is not bn]
        was = [(b, b.style, b.a, b.b) for b in bs + [bn]]
        for b in bs: b.style = {"wedge": "hash", "hash": "wedge"}[b.style]
        if bs and h1() == -h0: return
        for b in bs: b.style = {"wedge": "hash", "hash": "wedge"}[b.style]
        for k in ("wedge", "hash"):
            self.stereo(c, nu, k)
            if h1() == -h0: return
        for b, st_, a_, b_ in was: b.style, b.a, b.b = st_, a_, b_
    def split(self, atom):
        """The fragment holding `atom` (already unbonded from the rest) taken out of this Mol as a Mol of its own,
        returned, so a leaving group or by-product stands in the scheme as its own item behind a '+'."""
        fr = self.frag(atom)
        if len(fr) == len(self.atoms): raise ValueError("split: that fragment is the whole molecule (unbond it first)")
        new = Mol(); ids = {id(x) for x in fr}
        for x in fr: self.atoms.remove(x); new.atoms.append(x); x.mol = new
        mv = [b for b in self.bonds if id(b.a) in ids]
        for b in mv: self.bonds.remove(b)
        new.bonds = mv; _hyb(self, lambda at: not any(id(x) in ids for x in at), new)
        if len(fr) == 1 and fr[0].ldir is None:            # a group now standing alone reads as the free species, its
            u = label_units(fr[0].label); el = self._elem(fr[0])   # anchor last (MeO-, H2O, Et3N: the charge by O, N)
            if len(u) > 1 and (el in ("O", "S") or (el == "N" and any(not re.fullmatch(r"H\d*", x) for x in u[1:]))):
                fr[0]._face = "left"
        for m2 in (new, self):                               # a lone diatomic shows its carbon (C≡N-, C≡O), never a bare
            if len(m2.atoms) == 2 and m2.bonds:              # line end; with its H (H3C-O-, H3C-Cl), not a bare C
                for x in m2.atoms:
                    if x.label == "C": x.label = _lone_c(x, _bsum(m2, x)); x.show = x._pairc = True
        hv = [x for x in fr if self._elem(x) != "H"]           # and lies flat, H first, as a by-product is written (H-B,
        if len(fr) == 2 or (len(hv) == 2 and new.find(*hv) is not None):   # H-Cl); two heavy atoms with Hs (MeOH, which
            p, q = sorted(fr if len(fr) == 2 else hv, key=lambda x: (self._elem(x) != "H", x.xy[0]))   # tidy() folds to HO-Me)
            if abs(adiff(ang(q.xy - p.xy), 0)) > 1e-6: new.rotate(-ang(q.xy - p.xy), about=(p.xy + q.xy) / 2)   # by those two
        return new
    TRIG = ("C", "N", "O", "B", "Si", "P", "S", "Se", "Ge", "As")
    @staticmethod
    def _elem(a):
        return re.sub(r"[^A-Za-z].*", "", label_units(a.label)[0]) if a.drawn else "C"
    def _lopsided(self, x):
        """True if x (a main-group centre, its bonds plain and in no ring) has three bonds in a T (two about opposite, the
        third about square to them) or spread even worse. Never right: a three-bond centre has its bonds 120 deg apart."""
        nb = self.nbrs(x)
        if len(nb) != 3 or getattr(x, "_tmpl", None) or self._elem(x) not in self.TRIG: return False
        for n in nb:
            b = self.find(x, n)
            if b.style != "plain" or self.ring_of(b): return False
        th = sorted(ang(n.xy - x.xy) % 360 for n in nb)
        gaps = sorted((th[(i + 1) % 3] - th[i]) % 360 for i in range(3))
        return gaps[0] <= 100 and gaps[2] >= 165
    def _trigonal(self, x, force=False):
        """Redraw a three-bond centre left as a T or spread unevenly (or a cross that lost a bond, force=True) with its
        bonds 120 deg apart: one bond kept, the other two at +-120 from it, the moving branches turned as little as
        possible, weighed by their size (a small =O or Cl turns, not the rest of the molecule). Nothing in a ring moves."""
        nb = self.nbrs(x)
        if len(nb) != 3 or not (force or self._lopsided(x)): return
        fl = getattr(x, "_flat", None); x._flat = None; kept = [n for n in nb if n.uid in fl] if fl and force else []
        if len(kept) == 2:                                 # a tetrahedral intermediate collapsing: its two old groups go
            tg = {n: ang(n.xy - x.xy) + fl[n.uid] for n in kept}; t1, t2 = tg.values()   # back to where they stood before
            if abs(abs(adiff(t1, t2)) - 120.0) < 2.0:      # the attack (a C=O upright again), the new one between them
                tg[next(n for n in nb if n not in kept)] = ang(-(dirv(t1) + dirv(t2)))
                pos = self._relay(x, tg)
                if pos is not None: self._apply_pos(x, pos); return
        size = {id(n): len(self.branch(n, x)) for n in nb}; best = None
        for k in range(3):                                 # keep one bond, put the other two at +-120 deg from it
            t0 = ang(nb[k].xy - x.xy); rest = [n for i, n in enumerate(nb) if i != k]
            for sg in (1, -1):
                tg = {nb[k]: t0, rest[0]: t0 + sg * 120.0, rest[1]: t0 - sg * 120.0}
                rot = [abs(adiff(t, ang(n.xy - x.xy))) for n, t in tg.items()]
                key = (round(sum(r * size[id(n)] for r, n in zip(rot, tg)), 1), round(max(rot), 1), -self.find(x, nb[k]).order, k, sg)
                if best is None or key < best[0]: best = (key, tg)
        pos = self._relay(x, best[1])
        if pos is not None: self._apply_pos(x, pos)
    def release(self, atom, partner):
        """Break the bond atom-partner and return atom's fragment as its own Mol (see split). A centre left with three bonds
        that join() drew as a cross (a tetrahedral intermediate), or that is left as a T or spread unevenly (an SN1
        carbocation, the one left behind or the one departing), is redrawn with them 120 deg apart, the smaller groups
        turned."""
        if _ring_back(self, self.branch(atom, partner), partner):    # nothing would leave
            raise ValueError("release: the bond is in a ring; use unbond() (and swing()) to open it")
        lone = atom.label == "C" and len(self.nbrs(atom)) == 1 and _lone_c(atom, _bsum(self, atom))   # a methyl leaving
        rest = [n for n in self.nbrs(partner) if n is not atom]   # an sp3 centre losing a group: how its other three stood,
        partner._sn2 = None                                       # for join() to turn them over if a nucleophile comes in
        b0 = self.find(atom, partner)                             # (and a wedge or hash it had to the leaving group, for
        partner._sn2_lg = (b0.style, ang(atom.xy - partner.xy)) if b0 is not None and b0.style in ("wedge", "hash") \
            and b0.a is partner else None                         # the nucleophile joining in this step: inverted)
        nu = next((n for n in rest if n.uid == getattr(partner, "_jn", None) and self.find(partner, n).style == "plain"), None)
        if nu is not None and abs(adiff(ang(nu.xy - partner.xy), ang(atom.xy - partner.xy) + 180.0)) <= 45.0:
            oth = [n for n in rest if n is not nu]          # an SN2 whose nucleophile was join()ed first, anti to the group
            br = [y for n in oth for y in self.branch(n, partner)]   # leaving: the other groups turn over like an umbrella,
            if len(oth) in (1, 2) and all(self.find(partner, n).order == 1 for n in oth) and \
               not any(y is partner or y is nu or y is atom for y in br) and \
               not any(_ring_back(self, self.branch(n, partner), partner) for n in oth) and \
               not _mirror_clash(self, br, partner, ang(atom.xy - partner.xy), (atom,)):   # (not a ring; nothing struck)
                t = ang(atom.xy - partner.xy); u = dirv(t)                  # as join() does after release() (wedges kept:
                for y in br:                                                # the mirrored rest inverts the centre)
                    v = y.xy - partner.xy; y.xy = partner.xy + v - 2 * (v @ u) * u
                    _turn_fixed(y, lambda q: 2 * (t + 90.0) - q)
                if partner._sn2_lg is not None: self.stereo(partner, nu, partner._sn2_lg[0])   # (a wedged leaving group's
                partner._sn2_lg = None; self._moved = getattr(self, "_moved", set()) | {y.uid for y in br}   # face)
                partner._jn = None
        # (no umbrella: a ring centre, the nucleophile not anti, or the turned groups would strike it: unbond() below
        # shows the inversion with the wedges, Mol._inverted)
        if len(rest) in (2, 3) and all(self.find(partner, n).order == 1 for n in rest + [atom]) and \
           not any(_ring_back(self, self.branch(n, partner), partner) for n in rest):   # (an implicit H: two; a ring stays)
            partner._sn2 = (ang(atom.xy - partner.xy), {y.uid: y.xy.copy() for n in rest for y in self.branch(n, partner)},
                            {n.uid for n in rest})
        self.unbond(atom, partner); out = self.split(atom); atom._ubs = None   # (partner's stays: join() inverts an SN2
        if lone: atom.label = lone                         # alone is drawn as its formula, CH3 (never nothing)
        crossed = getattr(partner, "_cross", False); partner._cross = False
        self._trigonal(partner, crossed)
        out._trigonal(atom, getattr(atom, "_cross", False)); atom._cross = False
        return out
    def rotate(self, deg, about=None):
        c = self.center() if about is None else np.array(about, float)
        for a in self.atoms: a.xy = c + rotv(a.xy - c, deg); _turn_fixed(a, lambda v: v + deg)   # its marks and frames too
        return self
    def flip(self, vertical=False, about=None):
        """Mirror left-right (or top-bottom if vertical). Swaps wedges/hashes (not a perspective ring's edges); marks,
        double-bond sides and label sides go with the atoms."""
        c = self.center() if about is None else np.array(about, float)
        for a in self.atoms:
            d = a.xy - c; a.xy = c + (d * (1, -1) if vertical else d * (-1, 1))
            _turn_fixed(a, (lambda v: -v) if vertical else (lambda v: 180 - v))
        for b in self.bonds:
            if b.style in ("wedge", "hash") and not getattr(b.a, "_tmpl", None) == getattr(b.b, "_tmpl", None) == "persp":
                b.style = "hash" if b.style == "wedge" else "wedge"
        _sides(self, vertical)
        for a in self.atoms:                              # a mirror with wedges swapped is the molecule turned over:
            if getattr(a, "z", None) is not None: a.z = -a.z   # what was in front is now behind
        return self
    def ring_of(self, b, maxn=8):
        prev = {b.a.uid: None}; frontier = [b.a]
        for _ in range(maxn - 1):
            nxt = []
            for x in frontier:
                for y in self.nbrs(x):
                    if (x is b.a and y is b.b) or y.uid in prev: continue
                    prev[y.uid] = x; nxt.append(y)
                    if y is b.b:
                        path, z = [], y
                        while z is not None: path.append(z); z = prev[z.uid]
                        return path
            frontier = nxt
        return None

# ------------------------------------------------------------------ stock reagents (always drawn the same way)
def _lone(label, charge=0):
    m = Mol(); a = m.atom(label, (0, 0)); a.charge = charge; m.key = a; return m
def hydroxide(explicit=False):
    """Hydroxide: the single label HO⁻ (it reads ⁻OH when its partner is on the left). explicit=True draws an O-H bond,
    only for when that H itself takes part. The key atom (O) is .key; pass the Mol straight to deprotonate()/attack()."""
    if not explicit: return _lone("HO", -1)
    m = Mol(); o = m.atom("O", (0, 0)); o.charge = -1; m.attach(o, 210, "H"); m.key = o; return m
def water(explicit=True):
    """Water: H-O-H drawn with its two O-H bonds at 120 deg (key atom: O; .h = the first H, the one protonate() uses),
    or the label H2O with explicit=False (a by-product or solvent)."""
    if not explicit: return _lone("H2O")
    m = Mol(); o = m.atom("O", (0, 0)); h1 = m.attach(o, 330, "H"); m.attach(o, 210, "H"); m.key = o; m.h = h1; return m
def hydronium(explicit=True):
    """Hydronium: O⁺ with three O-H bonds (key atom: the H that is transferred, so protonate(hydronium(), acceptor)
    works directly), or the label H3O⁺ with explicit=False."""
    if not explicit: return _lone("H3O", 1)
    m = Mol(); o = m.atom("O", (0, 0)); o.charge = 1; h = m.attach(o, 90, "H"); m.attach(o, 210, "H"); m.attach(o, 330, "H")
    m.key = h; m.o = o; return m
def alkoxide(R="Et", explicit=False):
    """Alkoxide RO⁻: the single label (EtO⁻, MeO⁻, ᵗBuO⁻), or O⁻ bonded to an R label with explicit=True."""
    if not isinstance(R, str): raise TypeError(f"alkoxide: R is a group label ('Et', 'Me', 'tBu', 'R'), not {R!r}")
    if not explicit: return _lone(R + "O", -1)
    m = Mol(); o = m.atom("O", (0, 0)); o.charge = -1; m.attach(o, 210, R); m.key = o; return m
def halide(X="Br"):
    """Halide ion X⁻ (Cl⁻, Br⁻, I⁻, F⁻; a generic X⁻, A⁻)."""
    if X not in ("F", "Cl", "Br", "I") and X not in GENERIC:
        raise ValueError(f"halide({X!r}): F, Cl, Br, I or a generic symbol (X, Hal, A)")
    return _lone(X, -1)
def amine(label="Et3N"):
    """An amine base or nucleophile as one label: Et3N, iPr2NEt, Me2NH, NH3 (bonds and lone pairs attach to N)."""
    return _lone(label)
def base(label="B", charge=-1, lone_pairs=1):
    """A generic base, B:⁻ (or B: with charge=0, or "Base"): one atom drawn with its lone pair and charge, read as a
    generic symbol (no valence check; formulas count it as itself), so its conjugate acid B-H reads B-H, not boron.
    Key atom: .key. Pass it straight to deprotonate(), or draw it over an arrow (S.arrow(above=base()))."""
    m = _lone(label, charge); m.key.generic = True
    for _ in range(lone_pairs): m.key.lp()
    return m
def acid(A="Cl", charge=0):
    """A protic acid H-A drawn with its H-A bond (key atom: the H), e.g. acid("Cl"), acid("OTs")."""
    m = Mol(); a = m.atom(A, (0, 0)); a.charge = charge; h = m.attach(a, 0, "H", length=1.3); m.find(a, h).free = True
    m.key = h; m.a = a; return m                           # (1.3 BU: a bond between two labels stays readable at any angle)


def _kek(m, seq, on, out=0):
    """Bond orders for a ring built with kekule=True: seq its atoms in order, bond i joining seq[i] and seq[i + 1] and
    the last closing the ring (if it exists already, it is the bond ring_fuse() shares: a single one becomes one of the
    double bonds of an even ring, as in a benzo ring, and of an odd ring only if that fits more). Double bonds
    alternate, as many as fit, never on an atom with no room for one: a spiro centre, an atom with a double bond
    outside the ring and, in an odd ring, one whose label leaves none (O, S, NH, NMe, CH2). An odd ring leaves one
    atom out: preferably a heteroatom, else seq[0]; an even ring keeps 1.1.0's alternation, from bond 0, or in
    ring_fuse() from bond 1 (the shared bond last), unless a CH2 or an outside bond stops it going all round: then its
    heteroatoms' labels count too (1,4-dihydropyridine). out: bonds seq[0] will have outside the ring (ring_out())."""
    n = len(seq); o = [1] * n
    if not on: return o
    sh = m.find(seq[0], seq[-1]); ids = {id(x) for x in seq}; odd = n % 2
    def room(i, lab=odd):                                  # bonds left at seq[i] beyond two single ring bonds (an even
        x = seq[i]; el = m._elem(x); u = label_units(x.label) if lab or el == "C" else ("C",)   # ring reads a carbon's
        own = sum(int(re.sub(r"\D", "", y) or 1) for y in u[1:])                  # label, CH2, not a heteroatom's)
        ext = sum(b.order for b in m.bonds if x in (b.a, b.b) and not (id(b.a) in ids and id(b.b) in ids))
        return VALENCE.get(el if lab else "C", 4) - own - 2 - (out if i == 0 else 0) - ext
    rm = [room(i) for i in range(n)]; fix = [n - 1] if sh is not None and sh.order > 1 else []; best = None
    for t in range(n if odd else 2):                       # bonds t, t + 2, ...: odd rings leave atom t - 1 out
        have = [0] * n; kept = []
        for i in fix + sorted((t + 2 * j) % n for j in range(n // 2)):
            k = (i + 1) % n
            if i not in kept and (i in fix or (not have[i] and not have[k] and rm[i] > 0 and rm[k] > 0)):
                kept.append(i); have[i] += 1; have[k] += 1
        key = (len(kept), not odd or not (sh is not None and sh.order == 1 and n - 1 in kept),
               bool(odd) and m._elem(seq[(t - 1) % n]) != "C", -((t - (odd or sh is not None)) % n))
        if best is None or key > best[0]: best = (key, kept)
    if not odd and len(best[1]) < n // 2 and n <= 24:      # an even ring that cannot alternate all round (a CH2, a C=O
        tr = [room(i, True) for i in range(n)]             # outside it) is no -ium ion: its heteroatoms' labels count
        def score(kept):                                   # (1,4-dihydropyridine, 4H-pyran, 2-pyridone), and the double
            return (len(kept), -sum(tr[i] <= 0 or tr[(i + 1) % n] <= 0 for i in kept))   # bonds may fall anywhere
        def walk(i, kept, have):
            if i == n: yield kept; return
            yield from walk(i + 1, kept, have)
            k = (i + 1) % n
            if i not in fix and not have[i] and not have[k] and rm[i] > 0 and rm[k] > 0:
                have[i] = have[k] = 1; yield from walk(i + 1, kept + [i], have); have[i] = have[k] = 0
        h0 = [0] * n
        for i in fix: h0[i] = h0[(i + 1) % n] = 1
        top = max(walk(0, list(fix), h0), key=score)       # (the first of equals)
        if score(top) > score(best[1]): best = (None, top)
    for i in best[1]: o[i] = 2
    if sh is not None and n - 1 in best[1]: sh.order = 2
    return o
def _sp_line(m, a, order):
    """True if a new bond of `order` at a (one bond so far) goes straight on, a being an sp centre: a triple bond, or two
    double bonds on C or N. An existing triple bond to a cation bends, as the new bond makes it double (N#O+, ArN#N+,
    H-C#O+, a nitrilium C), unless the new bond is the triple one (M+-N#C, I+-C#C) or a is an anion (isocyanide C-)."""
    y = m.nbrs(a)[0]; ob = sorted((m.find(a, y).order, order))
    return ob[1] == 3 and (order == 3 or y.charge <= 0 or a.charge < 0) or ob == [2, 2] and m._elem(a) in ("C", "N")
def _gem(m, x, lab, length=1.0):
    """join() and transfer(): the direction of a new bond to a `lab` atom at x, x laid out for it. A ring vertex with
    one exocyclic group makes a gem pair, as in attach(); a trigonal centre taking a fourth bond is redrawn as a cross
    (x._cross). None if neither applies."""
    rb = [n for n in m.nbrs(x) if m.ring_of(m.find(x, n))]; ex = [n for n in m.nbrs(x) if n not in rb]
    if len(rb) == 2 and len(ex) == 1: return m._ring_gem(x, rb, ex[0], lab, length)
    plan = m._cross_plan(x); pos = m._relay(x, plan[0]) if plan else None
    if pos is not None:                                    # (how each group is turned: undone when the centre is flat again)
        x._flat = {n.uid: adiff(ang(n.xy - x.xy), t) for n, t in plan[0].items()}
        m._apply_pos(x, pos); x._cross = True; return plan[1]


# Mol bookkeeping
def _hyb(m, keep, to=None):
    """The hybrids, perspective rings and Newman circles kept on Mol m (deloc(), persp_ring(), newman()) follow their
    atoms: an entry whose atoms fail keep(atoms) leaves, moved to Mol `to` (merge, split) or else dropped."""
    for k in ("_deloc", "_persp", "_newman"):
        es = getattr(m, k, None)
        if not es: continue
        ok = [keep(e["atoms"] if isinstance(e, dict) else e[:1]) for e in es]
        setattr(m, k, [e for e, o in zip(es, ok) if o])
        if to is not None: setattr(to, k, getattr(to, k, []) + [e for e, o in zip(es, ok) if not o])
def _take(m, other, k):
    """Before reagent Mol `other` merges into m to react at its atom k: a reagent already merged into another molecule is
    refused (merge() empties it, so it would give an atom of that molecule)."""
    if all(k is not y for y in other.atoms) and all(k is not y for y in m.atoms):
        raise ValueError("this reagent was already merged into another molecule: make a new one (e.g. hydroxide()) for "
                         "each molecule, and in a later step pass that step's own atom (s2[oh.key])")
def _pair(m, other):
    """As merge() takes Mol `other` into m: if other holds ions of both signs (a salt: NaOEt, LDA, NaCN from SMILES), each
    ion's counter-ions are recorded (m._co: uid -> (ion, counter-ions)), so a placing helper moves them with it (once:
    _settle and dock() drop the record of what they place; copies of the step keep it until then)."""
    q = {}
    for a in other.atoms:
        if a.uid in q: continue
        f = other.frag(a); c = sum(y.charge for y in f) + sum(d.get("charge", 0) for d in getattr(other, "_deloc", []) if d["atoms"][0] in f)
        q.update({y.uid: c for y in f})
    for a in other.atoms:
        co = [y for y in other.atoms if q[y.uid] * q[a.uid] < 0]
        if co: m._co = {**getattr(m, "_co", {}), a.uid: (a, co)}
def _unit(m, x):
    """x's fragment and any counter-ion merged in with it (_pair): what the placing helpers move, turn and keep clear."""
    f = m.frag(x); e = getattr(m, "_co", {}).get(x.uid); co = e[1] if e and e[0] is x else None   # (not a stale record)
    if not co or any(all(z is not c for c in co) for y in co for z in m.frag(y)): return f   # (bonded since: a salt no more)
    ids = {id(y) for y in f}; here = {id(y) for y in m.atoms}
    return f + [y for y in co if id(y) not in ids and id(y) in here]
def _seat(m, x, pos):
    """pos ({id: xy}, x's unit moved) with its counter-ion seated 1.6 BU clear of everything else, as _place_ions seats
    one: turned about x by the least that does it, further out only if no turn does."""
    if x.uid not in getattr(m, "_co", {}): return pos
    fr = {id(y) for y in m.frag(x)}; co = [y for y in m.atoms if id(y) in pos and id(y) not in fr]
    if not co: return pos
    ci = {id(y) for y in co}; P = pos[id(x)]
    Q = np.array([pos.get(id(y), y.xy) for y in m.atoms if id(y) not in ci and not y.hidden]); best = None
    for ri, sc in enumerate((1.0, 1.25, 1.5, 1.75, 2.0)):
        for k in sorted(range(12), key=lambda k: min(k, 12 - k)):
            C = np.array([P + rotv((pos[id(y)] - P) * sc, 30 * k) for y in co])
            key = (min(round(float(np.min(np.linalg.norm(C[:, None] - Q[None], axis=2))), 2), 1.6), -ri, -min(k, 12 - k))
            if best is None or key > best[0]: best = (key, C)
    return {**pos, **{id(y): c for y, c in zip(co, best[1])}}
def _apart(m, x, y):
    """Refuse to place x against y when they move together (one molecule): the placing helpers move x's fragment. An
    ion placed against its own counter-ion moves alone (the two meet, so they no longer move as one)."""
    if any(z is y for z in m.frag(x)):
        raise ValueError(f"{x!r} and {y!r} are in one molecule, so placing one moves both: draw an intramolecular step as "
                         "the atoms stand (transfer() moves a proton within it); for a ring closure build the product, "
                         "copy() it, unbond() the new bond and swing() the chain open")
    if any(z is y for z in _unit(m, x)):
        _unpair(m, m.frag(x) + m.frag(y))
def _unpair(m, u):
    """Drop the salt records of placed atoms u: their own, and any that names one of them as a counter-ion (CaCl2: once
    a Cl- has brought the Ca2+ along, the other Cl- no longer pulls it away)."""
    k = {y.uid for y in u}; ids = {id(y) for y in u}
    m._co = {a: e for a, e in getattr(m, "_co", {}).items() if a not in k and all(id(c) not in ids for c in e[1])}
def _mark(k, v):
    """Atom.charge, Atom.partial and Bond.style as set: a charge is a whole number; a partial charge (drawn δ+ or δ−) is
    '+' or '-', also given as δ+, δ−, − or a signed number; a style is one of Bond.STYLES. Anything else is refused here,
    not drawn as the wrong sign, failed on in save() or left out of the drawing."""
    if k == "style":
        if v in Bond.STYLES: return v
        raise ValueError(f"bond style {v!r}: one of {', '.join(Bond.STYLES)}")
    if k == "color":
        if v is None or matplotlib.colors.is_color_like(v): return v
        raise ValueError(f"colour {v!r}: a hex code ('#E8261A') or a colour name ('red', 'tab:blue'); None for black")
    num = isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool)
    if k == "order":
        if num and v in (1, 2, 3): return int(v)
        raise ValueError(f"bond order {v!r}: 1, 2 or 3 (a partial or forming bond is style='dash' or 'dot'; an aromatic "
                         "ring is drawn Kekulé, ring(..., kekule=True), or with deloc())")
    if k == "charge":
        if num and float(v).is_integer(): return int(v)
        raise ValueError(f"Atom.charge is a whole number (1, -1, 2), not {v!r} (a partial charge: a.partial = '+' or '-')")
    if not v: return None                                 # (None, 0, False, "": no mark, as 1.1.0 drew them)
    if isinstance(v, str): s = {"+": "+", "δ+": "+", "-": "-", "−": "-", "δ-": "-", "δ−": "-"}.get(v)
    else: s = ("+" if v > 0 else "-") if num and v else None
    if s is None: raise ValueError(f"Atom.partial is '+' (δ+) or '-' (δ−), not {v!r}")
    return s
def _sides(m, vertical):
    """flip(): label sides (a.ldir; _face, a lone reagent facing its partner) and bond sides (a double bond's, deloc()'s
    partial bonds: taken from a->b, which a mirror reverses) go with the atoms."""
    sw = {"up": "down", "down": "up"} if vertical else {"left": "right", "right": "left"}
    for a in m.atoms:
        if a.ldir in sw: a.ldir = sw[a.ldir]
        if getattr(a, "_face", None) in sw: a._face = sw[a._face]
    for b in m.bonds:
        if b.side in ("left", "right"): b.side = "right" if b.side == "left" else "left"
        elif isinstance(b.side, (int, float)): b.side = -b.side
def _own(m, fn, *atoms):
    """Refuse an atom that is not in molecule m (one of another Mol, or not an atom at all), and a bond from an atom to
    itself: it would be drawn as a stray bond or fail deep inside save()."""
    for a in atoms:
        if not isinstance(a, Atom): raise TypeError(f"{fn}(): give atoms of this molecule (m[i], m['name']), not {type(a).__name__} {a!r}")
        if a.mol is not m: raise ValueError(f"{fn}(): {a} belongs to another molecule: merge() that molecule into this one "
                                           "first (or join() the two fragments, attack() or dock() a reagent)")
    if len(atoms) == 2 and atoms[0] is atoms[1]: raise ValueError(f"{fn}(): {atoms[0]} cannot bond to itself")
def _kw_ok(fn, proto, kw, extra=()):
    """Refuse a keyword of atom(), attach() or a bond() restyle that is not a public attribute of proto (an Atom or Bond)
    or in extra: a misspelt chrage=-1 would be stored unseen and never drawn."""
    ok = sorted({k for k in dir(proto) if not k.startswith("_") and not callable(getattr(proto, k))} | set(extra))
    for k in kw:
        if k not in ok:
            hint = difflib.get_close_matches(k, ok, 1)
            raise TypeError(f"{fn}() got an unexpected keyword argument {k!r}" + (f". Did you mean {hint[0]!r}?" if hint else ""))
def _ring_back(m, br, pivot):
    """True if br, a branch off pivot (Mol.branch(atom, pivot), atom bonded to pivot or further out), holds two of
    pivot's neighbours: a ring runs through pivot."""
    ids = {id(y) for y in br}
    return sum(id(n) in ids for n in m.nbrs(pivot)) > 1
def _stand(m, c):
    """How c's neighbours stand: {uid: (x, y, z)}, the unit direction from c and z +1 for a wedge from c, -1 for a hash."""
    out = {}
    for n in m.nbrs(c):
        b = m.find(c, n); d = unit(n.xy - c.xy)
        out[n.uid] = (d[0], d[1], (1 if b.style == "wedge" else -1 if b.style == "hash" else 0) if b.a is c else 0)
    return out
def _lgn(m, x):
    """The leaving group attack() found at SN2 centre x (x._lg_uid), if still bonded to it, else None."""
    u = getattr(x, "_lg_uid", None)
    return next((n for n in m.nbrs(x) if n.uid == u), None) if u is not None else None
def _mirror_clash(m, br, c, t, skip=()):
    """True if branch atoms br, mirrored across the line through c square to direction t (deg), would come within 0.9 BU
    of an atom outside them (skip: the group leaving), and closer than they stand now."""
    u = dirv(t); ids = {id(y) for y in br} | {id(c)} | {id(y) for y in skip}
    Q = [q.xy for q in m.atoms if id(q) not in ids and not q.hidden]
    d = lambda P: min([norm(p - q) for p in P for q in Q] + [9.0])
    dm = d([c.xy + (y.xy - c.xy) - 2 * ((y.xy - c.xy) @ u) * u for y in br])
    return dm < 0.9 and dm < d([y.xy for y in br])
def _hand(P):
    """Handedness (+1, -1, 0 flat or not drawn) of a centre from its neighbours' (x, y, z) in a given order, an implicit
    fourth H behind three (as Scene._handed reads a drawing)."""
    if len(P) not in (3, 4) or not any(p[2] for p in P): return 0
    P = np.array(P, float)
    d = np.linalg.det(P[:3]) if len(P) == 3 else np.linalg.det(np.array([P[1] - P[0], P[2] - P[0], P[3] - P[0]]))
    return 0 if abs(d) < 0.05 else (1 if d > 0 else -1)
def _glyph_w(ch):
    """Rough advance (BU) of a label character in the default style, for layout choices made before anything is drawn."""
    return 0.13 if ch in "Iil|" else 0.17 if ch in "rtfj" else 0.55 if ch in "MW" else 0.45 if ch.isupper() else 0.31
def _line_clash(m, mover, anchor, pos):
    """True if a label of mover's fragment (at pos) would sit on one text line with another label, too close to read
    apart (check()'s 'run together on one line' is under 0.4 of the font size, about 0.3 BU; 0.5 BU allows for the rough
    letter widths). Which way a label runs is chosen when it is drawn, so each is taken to reach its full width either
    way, less half its first letter."""
    reach = lambda x: sum(map(_glyph_w, re.sub(r"<[^>]*>", "", x.label))) - 0.22; ids = {id(y) for y in _unit(m, mover)}
    return any(abs(pos[id(y)][1] - q.xy[1]) < 0.5 and abs(pos[id(y)][0] - q.xy[0]) < reach(y) + reach(q) + 0.5
               for y in _unit(m, mover) if y.drawn for q in m.atoms
               if id(q) not in ids and q.drawn and not q.hidden and not (y is mover and q is anchor))


def _nb_trim(m, a):
    """After a bond to atom a is made or raised (Mol.bond()): a carbene's or nitrene's own pairs (LP.own) that its bonds now
    use are gone, so a cyclopropanation, a C-H insertion or an NHC adding to C=O drops the pair in the step that makes
    the bond. Kept: half the electrons left by its bonds, charge and H (in its label; a skeletal carbon's as read), less one
    for each dative bond it donates (join(donor, acceptor, style="dative"): NHC->Pd draws no pair beside the arrow)."""
    own = [l for l in a.lps if l.own]
    if not own: return
    el = Mol._elem(a) or _iso_split(a.label)[1]; h = getattr(a, "_nb_h", 0) if a.label == "C" else sum(label_formula(a.label).get(k, 0) for k in "HDT")
    keep = max(0, ({"C": 4, "Si": 4, "N": 5, "P": 5}.get(el, 4) - a.charge - _bsum(m, a) - h) // 2 - _dv(m, a))   # (a
                                                                        # dative bond it donates is made of one of them)
    for l in own[keep:]: a.lps.remove(l)
def _lone_c(a, bo=0):
    """The formula a skeletal carbon (with bonds of order bo about to break) stands for alone: CH4, CH3 with its charge
    or radical, CH2 with a carbene's pair."""
    n = 4 - bo - abs(a.charge) - bool(a.radical) - 2 * max(0, len(a.lps) + bool(a.ambi) - (a.charge < 0))
    return "C" + ("H" + (str(n) if n > 1 else "") if n > 0 else "")


def _newman_back(front, back, front_rot, back_rot, r=0.42, L=1.15):
    """The back bonds' (angle, length) of a near-eclipsed Newman projection (back_rot within 30 deg of front_rot, mod
    120; exactly eclipsed is drawn 25 deg off, as textbooks do, so both sets show, or up to 40 deg where a back bond would
    otherwise pass close by a front label). It is drawn at the staggered size L:
    the front bonds keep it, and a back bond is lengthened only as far as its label needs to clear the front labels and
    bonds, and its own line the front labels if a length allows that (label boxes estimated from the text, BU), at most
    1.2 BU more. Where no turn and length leave every back bond clear (a turn the caller gives cannot widen), the front
    bonds lengthen in steps up to 1.9 BU until they do, or else to the length where the fewest crowd, a back label that
    clears at no length standing 0.8 BU beyond the front ones (check() reports them). An exactly eclipsed set turns to
    the side that needs less lengthening. Returns (front length, back bonds)."""
    U = lambda t: np.array([math.cos(math.radians(t)), math.sin(math.radians(t))])
    def box(lab, t, R):                                    # (x0, y0, x1, y1) of a label at R along t: its element letter
        if not lab or lab == "C": return None              # on the atom, the rest reading away from the centre
        s = re.sub(r"[_^{}]", "", lab); k = next((i for i, ch in enumerate(s) if ch.isupper()), 0)
        cw = [_glyph_w(ch) for ch in s]
        n = 2 if s[k:k + 2] in ("Br", "Cl", "Si", "Sn", "Se", "Li", "Na", "Mg") else 1; p = R * U(t)
        if s[k:k + n] == s: x0 = p[0] - sum(cw) / 2                  # (an element alone: centred on the atom; read leftwards,
        elif math.cos(math.radians(t)) < -0.3: x0 = p[0] + (cw[k] if "H" in s else cw[-1]) / 2 - sum(cw)   # OH is HO, Me
        else: x0 = p[0] - cw[k] / 2 - sum(cw[:k])                    # ends on its e)
        x1 = x0 + sum(cw)
        return x0, p[1] - (0.43 if "_" in lab else 0.24), x1, p[1] + (0.44 if k else 0.24)
    def gap(P, b):                                         # points to a box
        return 9.0 if b is None else float(np.min(np.hypot(np.maximum(np.maximum(b[0] - P[:, 0], P[:, 0] - b[2]), 0),
                                                           np.maximum(np.maximum(b[1] - P[:, 1], P[:, 1] - b[3]), 0))))
    line = lambda t, R0, R1: np.outer(np.linspace(R0, max(R0, R1), 12), U(t))
    def clear(F, B):
        if F is None or B is None: return True
        gx, gy = max(F[0] - B[2], B[0] - F[2]), max(F[1] - B[3], B[1] - F[3])
        return math.hypot(max(gx, 0), max(gy, 0)) >= 0.14 and not (-gy >= 0.2 and gx < 0.34)   # (not on one line)
    off = (back_rot - front_rot + 60) % 120 - 60
    pick = None
    for Lf in (L, 1.3, 1.45, 1.6, 1.75, 1.9):             # (the staggered size, else the shortest front bonds that clear)
        Fs = [(front_rot + 120 * j, box(front[j], front_rot + 120 * j, Lf)) for j in range(3)]; best = None
        def fits(lab, tb, x, near):                        # near=False: the back bond may pass close by a front label
            B = box(lab, tb, x)
            return all(clear(F, B) and gap(line(tf, 0.0, Lf - 0.3), B) >= 0.2 and (not near or gap(line(tb, r, x - (0.3 if B else 0)), F) >= 0.2)
                       for tf, F in Fs)
        for d in ([s * w for w in (25.0, 30.0, 35.0, 40.0) for s in (1, -1)] if abs(off) < 1 else [off]):
            sp = []; bad = 0
            for i in range(3):                             # (back[i] stands by the front bond it eclipses)
                tb = front_rot + 120 * ((i + round((back_rot - front_rot - off) / 120)) % 3) + d
                x = next((x for x in np.arange(Lf, Lf + 1.2, 0.05) if fits(back[i], tb, x, True)), None)
                if x is None: bad += 1; x = next((x for x in np.arange(Lf, Lf + 1.2, 0.05) if fits(back[i], tb, x, False)), 9.0)
                sp.append((tb, float(round(x, 2))))
            k = (bad, abs(d), round(sum(x for t, x in sp), 6))  # (fewest back bonds crowding a front label, then the
            if best is None or k < best[0]: best = (k, sp)        # smallest turn, then the least lengthening; first wins ties)
        if pick is None or best[0][0] < pick[1][0][0]: pick = (Lf, best)
        if best[0][0] == 0: break
    Lf, best = pick
    return Lf, [(t, Lf + 0.8 if x == 9 else x) for t, x in best[1]]


__all__ = [n for n in list(globals()) if not n.startswith("__")]   # every name, for the other parts


# ------------------------------------------------------------------ 3D conformations (Mol.sdf)
_TORSION = {"anti": 180, "staggered": 180, "antiperiplanar": 180, "gauche": 60, "synclinal": 60, "eclipsed": 120,
            "anticlinal": 120, "syn": 0, "fully eclipsed": 0, "synperiplanar": 0}

def _conf_variants(h, at, dihedral, ring, axial, equatorial):
    """The conformations Mol.sdf() is to try, each (holds, seeds, test): holds are torsions (i, j, k, l, deg) kept through
    the MMFF step, seeds torsion windows (i, j, k, l, lo, hi) applied first and then released, test(conf) a final
    check (a chair, and its axial/equatorial requests). One unconstrained variant when nothing is asked for."""
    from rdkit import Chem
    def end(b, c):
        ns = [x for x in h.GetAtomWithIdx(b).GetNeighbors() if x.GetIdx() != c]
        if not ns: raise ValueError("sdf: a dihedral's bond needs a neighbour on each side")
        return min(ns, key=lambda x: (-x.GetAtomicNum(), x.GetIdx())).GetIdx()
    opts = []                                              # per dihedral: its choices of (i, j, k, l, deg)
    for d in ([] if dihedral is None else [dihedral] if not isinstance(dihedral, list) else dihedral):
        atoms, ang = d
        q = [at(a) for a in atoms]
        if len(q) == 2: q = [end(q[0], q[1])] + q + [end(q[1], q[0])]
        if len(q) != 4 or len(set(q)) != 4 or any(h.GetBondBetweenAtoms(x, y) is None for x, y in zip(q, q[1:])):
            raise ValueError("sdf: a dihedral is a bond (b, c) or four bonded atoms in a row (a, b, c, d)")
        if any(h.GetBondBetweenAtoms(q[1], q[2]).IsInRingSize(k) for k in range(3, 9)):
            raise ValueError("sdf: a dihedral about a bond in a small ring is fixed by the ring; use ring= for its shape")
        if h.GetBondBetweenAtoms(q[1], q[2]).GetBondType() != Chem.BondType.SINGLE:   # (held, it turned E into Z)
            raise ValueError("sdf: a dihedral about a double bond is fixed by its E/Z: draw the other isomer instead")
        if isinstance(ang, str):
            if ang.lower() not in _TORSION: raise ValueError(f"sdf: unknown dihedral {ang!r}; one of {', '.join(_TORSION)} or degrees")
            v = _TORSION[ang.lower()]; vs = [v] if v in (0, 180) else [v, -v]
        else: vs = [float(ang)]
        opts.append([(*q, v) for v in vs])
    six = [r for r in h.GetRingInfo().AtomRings() if len(r) == 6 and all(
        h.GetBondBetweenAtoms(r[i], r[i - 1]).GetBondType() == Chem.BondType.SINGLE and not h.GetAtomWithIdx(r[i]).GetIsAromatic()
        for i in range(6))]
    def ring_of(i, what):
        r = [r for r in six if i in r]
        if not r: raise ValueError(f"sdf: {what} needs an atom of a saturated six-membered ring")
        return r[0]
    shapes = {}                                            # ring -> "chair" / "boat"
    if ring is not None:
        r, shape = (None, ring) if isinstance(ring, str) else (ring_of(at(ring[0]), "ring="), ring[1])
        if shape not in ("chair", "boat"): raise ValueError(f"sdf: ring= is 'chair' or 'boat', not {shape!r}")
        if r is None:
            if len(six) != 1: raise ValueError(f"sdf: ring={shape!r} with {len(six)} saturated six-membered rings; name one with (atom, {shape!r})")
            r = six[0]
        shapes[r] = shape
    want = []                                              # (ring, ring atom, substituent, axial?)
    for flag, atoms in ((True, axial), (False, equatorial)):
        for a in atoms:
            i = at(a); r = ring_of(i, "axial=/equatorial=")
            if shapes.setdefault(r, "chair") != "chair": raise ValueError("sdf: axial/equatorial asks for a chair")
            ns = [x for x in h.GetAtomWithIdx(i).GetNeighbors() if x.GetIdx() not in r]
            want.append((r, i, min(ns, key=lambda x: (-x.GetAtomicNum(), x.GetIdx())).GetIdx(), flag))
    rt = lambda r: [(r[i - 1], r[i], r[(i + 1) % 6], r[(i + 2) % 6]) for i in range(6)]   # torsion about bond i, i+1
    for r, shape in shapes.items():
        if shape == "chair": opts.append([("seed", [(*t, s * (-1) ** i * 55 - 15, s * (-1) ** i * 55 + 15)
                                                     for i, t in enumerate(rt(r))]) for s in (1, -1)])
        else: opts.append([("boat", [(*rt(r)[k], 0), (*rt(r)[k + 3], 0)]) for k in range(3)])
    chairs = [r for r, shape in shapes.items() if shape == "chair"]
    def test(c):
        from rdkit.Chem import rdMolTransforms as T
        for r in chairs:
            t = [T.GetDihedralDeg(c, *x) for x in rt(r)]
            if any(abs(x) < 30 or x * y > 0 for x, y in zip(t, t[1:] + t[:1])): return False
        for r, i, j, ax in want:
            p = np.array([list(c.GetAtomPosition(k)) for k in r]); n = np.linalg.svd(p - p.mean(0))[2][2]
            v = np.array(list(c.GetAtomPosition(j))) - np.array(list(c.GetAtomPosition(i)))
            if (abs(v @ n) / np.linalg.norm(v) > 0.7) != ax: return False
        return True
    out = []
    for combo in itertools.product(*opts):
        holds, seeds = [], []
        for o in combo:
            if o[0] == "seed": seeds += o[1]
            elif o[0] == "boat": holds += o[1]
            else: holds.append(o)
        out.append((holds, seeds, test if chairs else None))
    return out

def _conf_best(h, cids, variants):
    """(MMFF94 energy, single-conformer copy of h) for the lowest-energy conformer over every variant of
    _conf_variants() and embedded conformer that keeps its holds (within 5 deg) and its stereocentres and passes its
    test; ties go to the earlier variant, then the earlier conformer. None if none does."""
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms as T
    props = AllChem.MMFFGetMoleculeProperties(h); best = None
    cip = {x.GetIdx(): x.GetProp("_CIPCode") for x in h.GetAtoms() if x.HasProp("_CIPCode")}   # a strong hold can push
    def same_stereo(m):                                                                          # a centre through
        x = Chem.Mol(m); Chem.AssignStereochemistryFrom3D(x)                                     # planar: refuse it
        return all(x.GetAtomWithIdx(i).HasProp("_CIPCode") and x.GetAtomWithIdx(i).GetProp("_CIPCode") == v for i, v in cip.items())
    def mini(m, tors):
        ff = AllChem.MMFFGetMoleculeForceField(m, props)
        for i, j, k, l, lo, hi in tors: ff.MMFFAddTorsionConstraint(i, j, k, l, False, lo, hi, 1000.0)
        ff.Initialize(); ff.Minimize(maxIts=10000)
    for holds, seeds, test in variants:
        for cid in cids:
            m = Chem.Mol(h, confId=cid); c = m.GetConformer()
            for i, j, k, l, v in holds:
                if not h.GetBondBetweenAtoms(j, k).IsInRing(): T.SetDihedralDeg(c, i, j, k, l, v)
            hold = [(i, j, k, l, v, v) for i, j, k, l, v in holds]
            if seeds: mini(m, seeds + hold)
            mini(m, hold)
            if any(abs((T.GetDihedralDeg(c, i, j, k, l) - v + 180) % 360 - 180) > 5 for i, j, k, l, v in holds): continue
            if test is not None and not test(c) or not same_stereo(m): continue
            e = AllChem.MMFFGetMoleculeForceField(m, props).CalcEnergy()
            if best is None or round(e, 4) < round(best[0], 4): best = (e, m)
    return best
