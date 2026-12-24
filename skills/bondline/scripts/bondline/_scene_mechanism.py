"""Scene.scheme(): a reaction scheme from SMILES and conditions, its structures all turned alike.
Scene.mechanism(): a whole polar or radical mechanism from its species and curly arrows. Each step is worked out from
the arrows of the one before, so where the reagents stand, which H atoms and lone pairs are drawn, the charges and the
by-products follow one set of rules, however the request was worded."""
from ._core import *  # noqa: F401,F403
from collections import Counter
from types import SimpleNamespace

_ATOM = re.compile(r"(H?)(\d+)")
_ARROW = re.compile(r"\s*(H?\d+)(?:\s*[-=#]\s*(H?\d+))?\s*(~?>)\s*(H?\d+)(?:\s*[-=#]\s*(H?\d+))?\s*")
_OUTER = {"H": 1, "B": 3, "Al": 3, "C": 4, "Si": 4, "N": 5, "P": 5, "As": 5, "O": 6, "S": 6, "Se": 6, "F": 7, "Cl": 7, "Br": 7, "I": 7}
_GIVES = {"Li", "Na", "K", "Mg", "Zn", "Cu", "B", "Al", "Sn", "Ce", "Ti", "Cr"}      # of X-M, X takes the electrons with it


class _Track:
    """The electrons and H atoms of the numbered atoms, followed through the arrows on paper before anything is drawn."""
    def __init__(self, smiles, mols):
        from rdkit import Chem
        ps = Chem.SmilesParserParams(); ps.removeHs = False; rm = Chem.MolFromSmiles(smiles, ps)
        if rm is None: raise ValueError(f"mechanism: RDKit cannot read the SMILES {smiles!r}")
        Chem.Kekulize(rm, clearAromaticFlags=True)
        self.el, self.lone, self.E, self.hs, self.q, self.mols, self.touched, self.oct = {}, {}, {}, {}, {}, mols, set(), {}
        for a in rm.GetAtoms():
            n = a.GetAtomMapNum()
            if not n: continue
            if n in self.el: raise ValueError(f"mechanism: the number {n} is on two atoms")
            self.el[n] = a.GetSymbol(); self.q[n] = a.GetFormalCharge()
            val = sum(b.GetBondTypeAsDouble() for b in a.GetBonds()) + a.GetTotalNumHs()
            self.lone[n] = _OUTER[a.GetSymbol()] - a.GetFormalCharge() - int(round(val)) if a.GetSymbol() in _OUTER else 0
            if a.GetSymbol() in ("C", "N", "O", "F", "H"): self.oct[n] = self.lone[n] + 2 * int(round(val))
            free = a.GetTotalNumHs() + sum(1 for b in a.GetNeighbors() if b.GetSymbol() == "H" and not b.GetAtomMapNum())
            self.hs[n] = [f"H{n}.{k}" for k in range(free)]
        for n, hs in self.hs.items():
            for h in hs: self.E[frozenset((n, h))] = 2
        self._orders()
    def _orders(self):
        for m in self.mols:                                # as drawn: a benzene ring's double bonds are where the drawing has them
            for b in m.bonds:
                if b.a.mapno and b.b.mapno: self.E[frozenset((b.a.mapno, b.b.mapno))] = 2 * b.order
    def _alternate(self, x, y):
        """Move an aromatic ring's double bonds round so that x=y is one of them (nothing has reacted there yet)."""
        m = next(m for m in self.mols if any(a.mapno == x for a in m.atoms)); a, b = m.map(x), m.map(y)
        def walk(path):                                    # from y back to x, double and single bonds in turn
            for n in m.nbrs(path[-1]):
                bd = m.find(path[-1], n)
                if bd.order != (2 if len(path) % 2 == 0 else 1) or bd.style != "plain" or len(path) > 14: continue
                if n is a: return path if len(path) > 2 and len(path) % 2 == 0 else None
                if any(n is z for z in path): continue
                r = walk(path + [n])
                if r: return r
        p = walk([a, b])
        if not p or any(z.mapno in self.touched for z in p): return False
        for i in range(len(p)): bd = m.find(p[i], p[(i + 1) % len(p)]); bd.order = 3 - bd.order
        self._orders(); return True
    def atom(self, tok, seen, arrow):
        """The atom a token names: a number, or for H4 one of the H atoms on atom 4 (the same one all through a step)."""
        h, n = _ATOM.fullmatch(tok).groups(); n = int(n)
        if n not in self.el: raise ValueError(f"mechanism: arrow {arrow!r}: no atom is numbered {n} in the SMILES")
        if not h: return n
        if tok not in seen:
            if not self.hs[n]: raise ValueError(f"mechanism: arrow {arrow!r}: atom {n} ({self.el[n]}) has no H at this step")
            seen[tok] = self.hs[n][0]
        return seen[tok]
    def step(self, text):
        """Read one step's arrows and apply them. Returns (arrows, dN, dE): arrows as (electrons, tail, head), an end an
        atom, (a, b) for a bond, or ("new", a, b) for the bond being made."""
        seen, out, dN, dE = {}, [], {}, {}
        for t in [t for t in re.split(r"[;,\n]", text) if t.strip()]:
            m = _ARROW.fullmatch(t)
            if not m: raise ValueError(f"mechanism: cannot read the arrow {t.strip()!r}: write tail>head with atom numbers, "
                                       "'4>2' (lone pair of 4 onto 2), '2=3>3' (the bond's electrons onto 3), 'H4-4>4'")
            a, b, kind, c, d = m.groups(); t = t.strip(); n = 1 if kind == "~>" else 2
            A = self.atom(a, seen, t); B = self.atom(b, seen, t) if b else None
            C = self.atom(c, seen, t); D = self.atom(d, seen, t) if d else None
            if B is None:
                if self.lone.get(A, 0) + dN.get(A, 0) < n:
                    raise ValueError(f"mechanism: arrow {t!r}: atom {A} ({self.el.get(A, 'H')}) has no "
                                     f"{'lone pair' if n == 2 else 'unpaired electron'} at this step")
                tail = A; dN[A] = dN.get(A, 0) - n; near = A
            else:
                k = frozenset((A, B))
                if "=" in t.split(">")[0] and self.E.get(k) == 2: self._alternate(A, B)
                if self.E.get(k, 0) + min(0, dE.get(k, 0)) < n: raise ValueError(f"mechanism: arrow {t!r}: there is no bond between {A} and {B} at this step")
                tail = (A, B); dE[k] = dE.get(k, 0) - n
                near = A if self.el.get(B) in _GIVES and self.el.get(A, "H") not in _GIVES else B
            if D is not None: ends = (C, D)
            elif C in (A, B) and B is not None: ends = None
            elif C == A: raise ValueError(f"mechanism: arrow {t!r} ends where it starts")
            else: ends = (near, C)
            if ends is None: head = C; dN[C] = dN.get(C, 0) + n
            else:
                k = frozenset(ends); dE[k] = dE.get(k, 0) + n
                head = ends if self.E.get(k, 0) else ("new",) + ends
            out.append((n, tail, head))
        if not out: raise ValueError("mechanism: a step with no arrows")
        for h in sorted({x for k in dE for x in k if isinstance(x, str)}):   # an H atom drawn from its atom's count: one pair at most
            v = sum(w for k, w in self.E.items() if h in k) + sum(w for k, w in dE.items() if h in k)
            if v > 2: raise ValueError(f"mechanism: step {text!r} puts {v} electrons round an H of atom {h[1:].split('.')[0]}. Its old bond has to break in the "
                                       "same step ('5>H4; H4-4>4': 5 takes the H from 4, the H-4 bond's electrons stay on 4)")
        for a in self.oct:
            v = dN.get(a, 0) + sum(w for k, w in dE.items() if a in k); self.oct[a] += v; top = 2 if self.el[a] == "H" else 8
            if v > 0 and self.oct[a] > top:
                raise ValueError(f"mechanism: step {text!r} puts {self.oct[a]} electrons round atom {a} ({self.el[a]}). An arrow into it needs "
                                 "another taking a pair away in the same step, or an earlier arrow was meant the other way round: in "
                                 "'1=2>4' it is atom 2, next to the >, that bonds to 4 (write '2=1>4' for atom 1)")
        self.touched |= {x for k in dE for x in k} | set(dN)
        for a, v in dN.items(): self.lone[a] = self.lone.get(a, 0) + v
        for k, v in dE.items():
            self.E[k] = self.E.get(k, 0) + v
            if self.E[k] % 2: raise ValueError(f"mechanism: step {text!r} leaves an odd electron in the bond {'-'.join(map(str, sorted(k, key=str)))}: "
                                               "a bond made or broken homolytically takes two fishhooks (1-2~>1; 1-2~>2)")
        for k in dE:                                       # an H that changed hands
            h = next((x for x in k if isinstance(x, str)), None)
            if h is None: continue
            p = next(x for x in k if x != h)
            if isinstance(p, str): continue
            if self.E[k] and h not in self.hs[p]: self.hs[p].append(h)
            elif not self.E[k] and h in self.hs[p]: self.hs[p].remove(h)
        return out, dN, dE


class _SceneMechanism:
    def scheme(self, *parts, width_cm=16.0, row_gap=1.3):
        """A reaction scheme: species, conditions, species, conditions, species ... Species: SMILES, (SMILES, "caption"), a
        Mol you drew, an S.text(), or a list of them with "+" put between. Conditions: "over the arrow", ("over", "under")
        with None for neither, or a dict of arrow() options (kind="<=>"). The structure with the most rings (then the most
        atoms) stands as from_smiles() draws it and the others are drawn like= the neighbour they share most with, so what
        doesn't react doesn't move; a Mol you give keeps its drawing and leads. Returns the row's items (Mols, arrows,
        "+"), laid out by flow();
        width_cm=None leaves them for you to lay out."""
        from rdkit import Chem
        from ._smiles import _like_map
        if len(parts) < 3 or len(parts) % 2 == 0: raise ValueError('scheme: give species, conditions, species in turn: S.scheme("CC=O", "NaBH4", "CCO")')
        sp = []                                            # [column, SMILES or drawn item, caption, RDKit molecule]
        for k, grp in enumerate(parts[::2]):
            for e in grp if isinstance(grp, list) else [grp]:
                x, cap = e if isinstance(e, tuple) and len(e) == 2 else (e, None)
                rm = Chem.MolFromSmiles(x) if isinstance(x, str) else None
                if isinstance(x, str) and rm is None: raise ValueError(f"scheme: RDKit cannot read the SMILES {x!r} (words: S.text({x!r}))")
                if not isinstance(x, (str, Mol, Text)): raise ValueError(f"scheme: {x!r}: a species is SMILES, (SMILES, caption), a Mol or S.text()")
                sp.append([k, Chem.MolToSmiles(rm) if rm else x, cap, rm and Chem.MolFromSmiles(Chem.MolToSmiles(rm))])   # (one spelling)
        n = lambda e: e[3].GetNumHeavyAtoms() if e[3] else _heavy(e[1].atoms); done = {i: e[1] for i, e in enumerate(sp) if not e[3]}
        if not any(isinstance(m, Mol) for m in done.values()):
            i = max(range(len(sp)), key=lambda i: (sp[i][3].GetRingInfo().NumRings() - 3 * _ph3(sp[i][3]), n(sp[i]) - 18 * _ph3(sp[i][3]), -i) if sp[i][3] else (-1, 0, -i)); done[i] = _species(sp[i][1])
        lead = next(i for i, m in done.items() if isinstance(m, Mol))
        for i in sorted(set(range(len(sp))) - set(done), key=lambda i: (abs(sp[i][0] - sp[lead][0]), i)):
            best = None                                    # outwards from the lead: like the drawing it shares most with
            for j, m in done.items():
                if not isinstance(m, Mol): continue
                c = len(_like_map(sp[i][3], m) or ())
                key = (c, -abs(sp[i][0] - sp[j][0]), -j)
                if c > 3 and 2 * c >= min(n(sp[i]), n(sp[j])) and (best is None or key > best[0]): best = key, m
            done[i] = from_smiles(sp[i][1], like=best[1]) if best and not _ph3(sp[i][3]) else _species(sp[i][1])
        items = []
        for k in range(len(parts) // 2 + 1):
            if k:
                c = parts[2 * k - 1]
                items.append(self.arrow(**c) if isinstance(c, dict) else self.arrow(*(c if isinstance(c, tuple) else (c,))))
            for q, i in enumerate(i for i, e in enumerate(sp) if e[0] == k):
                items += ["+", done[i]] if q else [done[i]]
                if sp[i][2]: self.caption(done[i], sp[i][2])
        if width_cm: self.flow(items, width_cm=width_cm, row_gap=row_gap)
        return items
    def mechanism(self, species, *steps, labels=None, width_cm=16.0, row_gap=1.3):
        """Draw a mechanism from its species and its arrows, every step worked out from the one before.
        species: SMILES with a number on each atom the arrows use, the substrate first ("O=[C:1]=[O:2].[OH2:3].[OH2:4]").
        steps: one per step (or a list of them), the arrows as text separated by ';': "3>1; 1=2>2" (lone pair of 3 onto 1; the 1=2 bond's
        electrons onto 2). H4 is an H on atom 4: "5>H4; H4-4>4". Of a bond's two atoms, the one next to > makes the new
        bond: "3=4>7". ~> is a fishhook ("1~>1-4"). A step may be (arrows, "text below its reaction arrow") or (arrows,
        dict(above=, below=, kind=)).
        labels={5: "R"} renames a numbered atom. Returns the row's items (Mols, arrows and "+") laid out by flow();
        width_cm=None leaves them for you to lay out."""
        if not steps: raise ValueError("mechanism: give the arrows of each step after the species")
        steps = [y for s in steps for y in (s if isinstance(s, list) else [s])]   # (the steps given as one list)
        for s in steps:
            if not isinstance(s, str) and not (isinstance(s, tuple) and len(s) == 2 and isinstance(s[0], str)):
                raise ValueError(f"mechanism: a step is its arrows as text, or (arrows, text or dict for its reaction arrow), not {s!r}")
        parts = [(s, None) if isinstance(s, str) else (s[0], s[1]) for s in steps]; one = _one_way(species, [t for t, _ in parts])
        if one is None: return self._mech(species, parts, labels, width_cm, row_gap)
        sp, texts, num = one; had = [(v, len(v)) for v in (self._mols, self.curlies, self.items, self.captions, self.extras)]
        try: items = self._mech(sp, [(t, kw) for t, (_, kw) in zip(texts, parts)], {num[n]: v for n, v in (labels or {}).items() if n in num}, width_cm, row_gap)
        except ValueError:                                 # said again about the numbers and arrows as they were given
            for v, n in had: del v[n:]
            return self._mech(species, parts, labels, width_cm, row_gap)
        back = {v: n for n, v in num.items()}
        for a in [a for m in items if isinstance(m, Mol) for a in m.atoms if a.mapno]: a.mapno = back[a.mapno]
        return items
    def _mech(self, species, parts, labels, width_cm, row_gap):
        pool = []                                          # species not in the drawing: not yet used, or gone
        uses = Counter(x for t, _ in parts for x in re.findall(r"\d+", t)); texts = [_in_flow(t, uses) for t, _ in parts]; role = {}  # atoms in the order the arrows use them, whatever their numbers
        for x in re.findall(r"\d+", " ".join(texts)): role.setdefault(int(x), len(role))
        for smi in species.split("."):
            m = _species(smi, abbrev=False if ":" not in smi else "auto")
            for a in m.atoms:
                if labels and getattr(a, "mapno", None) in labels: a.label = labels[a.mapno]
            for a in m.atoms: a.xy = np.round(a.xy, 6)
            m.atoms.sort(key=lambda a: (*np.round(a.xy, 3).tolist(), a.label)); at = {id(a): i for i, a in enumerate(m.atoms)}
            for b in m.bonds:
                if b.style == "plain" and b.side is None and at[id(b.a)] > at[id(b.b)]: b.a, b.b = b.b, b.a
            m.bonds.sort(key=lambda b: (at[id(b.a)], at[id(b.b)])); _same_seats(m, smi, role)
            for a in m.atoms: a._mech_sub = not pool       # (the substrate's own atoms, wherever they go)
            pool.append(m)
        first = lambda m: min([role.get(a.mapno, 999) for a in m.atoms if a.mapno] or [999]); pool[1:] = sorted(pool[1:], key=first)
        every = [a for m in pool for a in m.atoms]         # nothing left of the order the SMILES was written in
        for a, u in zip(every, sorted(a.uid for a in every)): a.uid = u
        for i, a in enumerate(every): a.name = i
        idle = next((m for m in pool if first(m) == 999), None)
        if idle is not None: raise ValueError(f"mechanism: no arrow uses the species {'.'.join(str(a.label) for a in idle.atoms)}: leave it out, or write it over a reaction arrow")
        tr = _Track(species, pool); plan = []
        for text in texts:
            hs0 = {n: list(v) for n, v in tr.hs.items()}; q0 = dict(tr.q)
            ar, dN, dE = tr.step(text)
            for h in [h for h in (*dN, *(y for q in dE for y in q)) if isinstance(h, str)]: q0.setdefault(h, tr.q.setdefault(h, 0))   # (H+, H-)
            for n in tr.q: tr.q[n] = q0[n] - dN.get(n, 0) - sum(v for k, v in dE.items() if n in k) // 2
            plan.append(dict(ar=ar, dN=dN, dE=dE, hs=hs0, q=dict(tr.q)))
        atoms_of = lambda e: () if e is None else (e,) if not isinstance(e, tuple) else tuple(x for x in e if x != "new")
        for p in plan: p["use"] = {x for _, s, d in p["ar"] for x in atoms_of(s) + atoms_of(d)}
        show = _shown_h(plan, tr.el)
        main = None; items = []; frames = []; by = []
        for k, p in enumerate(plan):
            has = lambda m: _takes_part(m, p)
            main = main or pool.pop(0); live = [m for m in pool if has(m)]; pool = [m for m in pool if not has(m)]
            if not has(main): raise ValueError(f"mechanism: step {k + 1} ({parts[k][0]!r}) leaves the substrate out: give the species it "
                                               "is about first, or draw that step as a mechanism of its own")
            fr = max([main] + live, key=lambda m: (_heavy(m.atoms) * (2.01 if m is main else 1)))
            live = [m for m in [main] + live if m is not fr]
            stay = {a.uid for a in fr.atoms}
            for m in [fr] + live: _draw_h(m, p["hs"], show[k], tr.el)
            live = _ring_ready(fr, live, p, k)             # (a step that closes a ring: drawn round that ring)
            at = lambda x: next((a for m in [fr] + live for a in m.atoms if _mk(a) == x), None)
            for _, h, d in p["ar"]:                        # the H of a ring's gem pair on the side its bond's electrons go
                if not isinstance(h, tuple) or not isinstance(d, tuple) or d[0] == "new" or not isinstance(h[0], str): continue
                H, C = at(h[0]), at(h[1]); X = at(next(x for x in d if x != h[1])) if h[1] in d else None; ex = [n for n in C.mol.nbrs(C) if n is not H and
                                                               not C.mol.ring_of(C.mol.find(C, n))]
                if X is None or len(ex) != 1 or not C.mol.ring_of(C.mol.find(C, X)): continue
                a, b, t = (ang(z.xy - C.xy) for z in (H, ex[0], X))
                if abs(adiff(a, t)) > abs(adiff(b, t)) + 5:
                    pos = C.mol._relay(C, {H: b, ex[0]: a})
                    if pos is not None: C.mol._apply_pos(C, pos)
            A, B = ([a for a in fr.atoms if (a.uid in p.get("few", ())) == q] for q in (True, False))
            for _ in range(6):                             # (an H on the reacting carbon clear of the partner's groups)
                if any(norm(a.xy - b.xy) < 0.95 for a in A for b in B if "H" in (a.label, b.label)):
                    for a in A: a.xy = a.xy + (0.1, 0.0)
            self._gather(fr, live, p, at)
            pairs = [d[1:] for _, _, d in p["ar"] if isinstance(d, tuple) and d[0] == "new"]
            for a in [a for m in [fr] + live for a in m.atoms]: a.ldir = None if getattr(a, "_mech_l", False) else a.ldir; a._mech_l = False
            for n, s, d in p["ar"]:                        # R2NH's H out of the way of the pair that attacks
                if isinstance(s, tuple) or not isinstance(d, tuple) or d[0] != "new": continue
                a, o = at(s), at(d[2] if d[1] == s else d[1]); nb = a.mol.nbrs(a); side = {"right": 0, "left": 180, "down": 270, "up": 90}
                if len(nb) < 2 or a.ldir or not re.fullmatch(r"[A-Z][a-z]?H\d?", a.label): continue
                room = lambda k: min(abs(adiff(ang(n.xy - a.xy), side[k])) for n in nb + [o])
                if room(self._ldir(a)) < 35: a.ldir = max(("down", "up", "right", "left"), key=lambda k: min(round(room(k)), 50)); a._mech_l = True
            for n, s, d in p["ar"]:
                fish = n == 1
                src = at(s) if fish and not isinstance(s, tuple) else None if not isinstance(s, tuple) else tuple(at(x) for x in s)
                if src is None:
                    o = p.get("conc") and next(x for x in d[1:] if x != s)     # (round a ring: the pair faces its partner)
                    if o:
                        t = ang(at(o).xy - at(s).xy); t -= math.copysign(30.0, adiff(t, ang(np.mean([q for q in p["pose"].values()], 0) - at(s).xy)))
                    if not o and getattr(at(s), "_opened", False):     # (an open ring: across the gap, inside)
                        o = d[2] if d[1] == s else d[1]; t = ang(at(o).xy - at(s).xy)
                        t -= math.copysign(30.0, adiff(t, ang(np.mean([z.xy for z in fr.atoms if getattr(z, "_opened", False)], 0) - at(s).xy)))
                    src = next((l for l in at(s).lps if l.own), None) or at(s).lp(t if o else None)
                if not isinstance(d, tuple): dst = at(d)
                elif d[0] != "new": dst = (at(d[0]), at(d[1]))
                else: dst = Mid(at(d[1]), at(d[2])) if fish or p.get("conc") else at(d[2])
                # both bonds of a three-membered ring made at once (alkene + Br2): the two arrows turn the same way round
                y, z = d[1:] if isinstance(d, tuple) and d[0] == "new" else (None, None); side = None
                o = next((r for q in pairs for r in q if set(q) != {y, z} and set(q) & {y, z} and r not in (y, z)), None)
                if o is not None and not fish:
                    e = y if any({y, o} == set(q) for q in pairs) else z; w = z if e == y else y    # e: Br; w, o: the C=C
                    if at(w) and at(o) and fr.find(at(w), at(o)):
                        up = at(e).xy - (at(w).xy + at(o).xy) / 2; to = at(w).xy - at(o).xy
                        side = "left" if (up[0] * to[1] - up[1] * to[0]) * (1 if e == z else -1) > 0 else "right"
                c = self.curly(src, dst, kind="fish" if fish else "full", side=side)
                if isinstance(d, tuple) and d[0] == "new": c.near = at(d[1])      # (which end of a bond makes the new one)
            frames.append((fr, by))
            nxt = fr.copy(); was = {a.uid: a.xy.copy() for a in nxt.frag(next(a for a in nxt.atoms if a.uid in stay)) if a.label != "H"}
            at = lambda x: next((a for a in nxt.atoms if _mk(a) == x), None)
            if not _react(nxt, p, at, k): _face_as_before(nxt, was)
            keep = [a for a in nxt.atoms if k + 1 < len(plan) and _mk(a) in show[k + 1]]
            nxt.tidy(keep=keep, carbon=True)
            frs = []; left = list(nxt.atoms)
            while left:
                f = nxt.frag(left[0]); frs.append(f); ids = {id(a) for a in f}; left = [a for a in left if id(a) not in ids]
            big = max(frs, key=lambda f: (k + 1 == len(plan) or _takes_part(SimpleNamespace(atoms=f), plan[k + 1]), sum(getattr(a, "_mech_sub", False) and a.label != "H" for a in f), _heavy(f), -frs.index(f)))
            gone = [nxt.split(f[0]) for f in frs if f is not big]
            for m in gone: m.tidy(keep=[a for a in m.atoms if any(a is x for x in keep)])
            for m in [nxt] + gone:
                if p.get("hin"): _reopen(m, p["ring"])
                _ease(m, self._ldir)
            by = [m.copy() for m in gone if k + 1 == len(plan) or not _takes_part(m, plan[k + 1])]; pool += gone; main = nxt
            for m in by: m.tidy(carbon=True)             # (a spectator beside the '+' is written condensed)
        frames.append((main, by))
        steps_ = []
        for k, (m, g) in enumerate(frames):
            steps_.append([m] + g); by = [_as_drawn(x) for x in g]
            if k:
                kw = parts[k - 1][1]; items.append(self.arrow(**(kw if isinstance(kw, dict) else dict(below=kw))))
            items.append(m)
            for x in by: items += ["+", x]
        for a, b in zip(steps_, steps_[1:]): self.validate(a, b)
        res = [isinstance(kw, dict) and kw.get("kind") == "<->" for _, kw in parts]; k = 0
        while k < len(res):                                # contributors to one hybrid: one pair of brackets round them
            j = next((j for j in range(k, len(res)) if not res[j]), len(res))
            if j > k: self.brackets([m for m, _ in frames[k:j + 1]])
            k = j + 1
        if width_cm: self.flow(items, width_cm=width_cm, row_gap=row_gap)
        return items
    def _gather(self, fr, live, p, at):
        """Bring each species of this step into the drawing fr where its arrow needs it: a base in line with the H it
        takes, an acid's H towards the pair that takes it, a nucleophile on its line of attack."""
        want = [d[1:] for _, _, d in p["ar"] if isinstance(d, tuple) and d[0] == "new"]; todo = list(live)
        while todo:
            if self._onto_pi(fr, todo, want, at): todo = todo[:0] if len(todo) == 1 else [m for m in todo if m.atoms]; continue
            for d, a in want:
                D, A = at(d), at(a); m = next((m for m in todo if (D.mol is m) != (A.mol is m) and fr in (D.mol, A.mol)), None)
                if m is None: continue
                fr._fresh = set()                          # (one partner at a time: those already placed stay)
                if A.label == "H":
                    y = A if A.mol is m else D
                    fr.protonate(A, D) if y is A else fr.deprotonate(D, A)
                    _tail(fr, y)
                else:
                    was = {a.uid: a.xy.copy() for a in m.atoms}; x, y = (D, A) if A.mol is m else (A, D)
                    if A.mol is m: fr._adopt(A)
                    fr.attack(D, A); _beside(fr, x, y, A, was)
                todo = [x for x in todo if x is not m]; break
            else: raise ValueError("mechanism: a species in this step is not joined to the others by any arrow")
    def _onto_pi(self, fr, todo, want, at):
        """An electrophile bonding to both ends of a double bond at once (Br2, a carbenoid) comes in over its middle, what
        leaves it pointing away."""
        for d, a in want:
            for x, y in ((d, a), (a, d)):
                z = next((p for q in want for p, r in (q, q[::-1]) if r == y and p != x), None)
                X, Y, Z = at(x), at(y), z and at(z)
                if Z is None or Y.mol is fr or X.mol is not fr or Z.mol is not fr or fr.find(X, Z) is None: continue
                u = unit(np.array([-(Z.xy - X.xy)[1], (Z.xy - X.xy)[0]])); mid = (X.xy + Z.xy) / 2
                room = lambda s: min([norm(mid + s * u * 1.5 - w.xy) for w in fr.atoms if w is not X and w is not Z] or [9.0])
                u = u * max((1, -1), key=lambda s: (round(room(s), 1), s * u[1], s * u[0]))
                fr._adopt(Y); nb = fr.nbrs(Y)
                fr._settle(Y, mid + u * 1.9, ang(-u), [ang(Y.xy - nb[0].xy)] if len(nb) == 1 else None); return True

def _cross_towards(m, a, b, o):
    """Join a and b where one of them is a C=O carbon or the like whose partner stands beside it, not where join() would
    put it: the carbon becomes a cross with its new bond on that side, C-O still up, so that both keep their places.
    False where join() does as well."""
    for E, N in ((a, b), (b, a)):
        plan = m._cross_plan(E); O = next((n for n in m.nbrs(E) if m.find(E, n).order == 2 and n.drawn), None)
        f = 90.0 * round(ang(N.xy - E.xy) / 90.0) % 360
        if plan is None or O is None or f == plan[1]: continue
        nb = m.nbrs(E); turn = lambda q: [abs(adiff(t, ang(n.xy - E.xy))) for n, t in zip(nb, q)]
        best = min(itertools.permutations([(f + k) % 360 for k in (90.0, 180.0, 270.0)]), key=lambda q: (round(max(turn(q)), 1), round(sum(turn(q)), 1), q))
        pos = m._relay(E, dict(zip(nb, best)), ignore=m.frag(N)) if max(turn(best)) < 61 else None
        if pos is None: continue
        m._apply_pos(E, pos); u = ang(O.xy - E.xy); away = u - math.copysign(120.0, adiff(f, u)); E._cross = True
        E._flat = {n.uid: 0.0 if n is O else adiff(away, ang(n.xy - E.xy)) for n in nb}   # (flat again once a group leaves)
        big = len(m.frag(E)) >= len(m.frag(N)); m.join(*((E, N) if big else (N, E)), order=o, angle=f if big else f + 180.0); return True
    return False
def _tail(m, y):
    """A small chain reagent (ethoxide) whose end was left standing upright: laid over, as a zigzag runs."""
    n = next((n for n in m.nbrs(y) if n.label != "H"), None); T = [t for t in m.nbrs(n) if t is not y] if n is not None else []
    if len(T) != 1 or any(m.nbrs(T[0])[1:]) or abs(math.sin(math.radians(ang(T[0].xy - n.xy)))) < 0.97: return
    u = unit(n.xy - y.xy); v = T[0].xy - n.xy; q = n.xy + 2 * (v @ u) * u - v
    if min(norm(q - z.xy) for z in m.atoms if z is not n and z is not T[0]) > 1.4: T[0].xy = q
def _join_level(m, a, b, o):
    """Join a and b where the smaller partner need only be moved, not turned: both keep the pose they had and the chain runs
    on as a level zigzag. False where their free directions don't meet, or something would be in the way."""
    if len(m.frag(b)) > len(m.frag(a)): a, b = b, a
    fb = m.frag(b); ids = {id(x) for x in fb}
    if len(fb) < 3 or any(getattr(x, k, None) is not None for x in (a, b) for k in ("_sn2", "_sn2_lg")): return False
    def free(x):
        t = [ang(n.xy - x.xy) for n in m.nbrs(x)]
        if x.label != "C" or not 1 <= len(t) <= 2: return []
        if len(t) == 1: return [t[0] + 120.0, t[0] - 120.0]
        return [ang(-(dirv(t[0]) + dirv(t[1])))] if abs(abs(adiff(*t)) - 120.0) < 15 else []
    d = ang(b.xy - a.xy); ts = [t for t in free(a) if any(abs(adiff(t + 180.0, u)) < 3 for u in free(b)) and abs(adiff(t, d)) < 60]
    for t in sorted(ts, key=lambda t: abs(adiff(t, d))):
        v = a.xy + dirv(t) - b.xy; pos = {x.uid: x.xy + v for x in fb}
        if min([norm(pos[x.uid] - y.xy) for x in fb for y in m.atoms if id(y) not in ids and not (x is b and y is a)]) < 1.4: continue
        m.join(a, b, order=o, angle=t)
        for x in fb: x.xy = pos[x.uid]
        return True
    return False
def _spread(m, a, b):
    """A ring carbon that now carries two labelled groups on a level (HO- and -NH2 over a cyclohexane): 96 deg apart, so that
    their labels don't meet."""
    for c in (a, b):
        ex = [n for n in m.nbrs(c) if not m.ring_of(m.find(c, n))]
        if len(m.nbrs(c)) != 4 or len(ex) != 2 or not all(n.drawn and n.label != "H" for n in ex) or abs(ex[0].xy[1] - ex[1].xy[1]) > 0.5: continue
        mid = ang(ex[0].xy + ex[1].xy - 2 * c.xy)
        for n in ex: t = ang(n.xy - c.xy); m.swing(n, c, math.copysign(48.0, adiff(t, mid)) + adiff(mid, t))
def _beside(m, x, y, E, was):
    """Two reagents with skeletons of their own are set down as on paper: the partner (holding y) stands beside x's
    molecule and level with it, as it is drawn by itself (`was`) or mirrored left to right, its reacting end nearest. Where
    there is no such place it stays where attack() put it. E: the electrophilic one of x and y."""
    P = _unit(m, y); lg = _lgn(m, E)
    if sum(a.label != "H" for a in P) < (2 if lg is not None else 3) or any(a.uid not in was for a in P): return
    if y.drawn and len(label_units(y.label)) > 1: return       # (CH3-I, Ph3P-Br: the label would run into the gap)
    S = [a.xy for a in m.frag(x)]; lo, hi = np.min(S, 0), np.max(S, 0); d0 = m._dock_dist(x, y); best = None
    wedged = any(b.style in ("wedge", "hash") for b in m.bonds if any(b.a is a for a in P))
    signs = [a for a in m.atoms if a.charge and not any(a is z for z in P) and a is not x]
    for over in (False, True)[:1 if wedged else 2]:
        for t in (0, 15, -15, 30, -30, 45, -45, 180, 165, 195, 150, 210, 135, 225):
            for g in (0.0, 0.3, 0.6, 1.0):
                at = x.xy + dirv(t) * (d0 + g); pos = {id(a): at + (was[a.uid] - was[y.uid]) * ((-1, 1) if over else (1, 1)) for a in P}
                Q = np.array(list(pos.values())); a, b = Q.min(0), Q.max(0); right = abs(t) < 90
                if (hi[0] - a[0] if right else b[0] - lo[0]) > 0.6 or abs(at[0] - (a[0] if right else b[0])) > 0.9: continue
                if m._gap(y, x, pos) < 1.1 or m._sight(y, x, pos) < 0.5 or _line_clash(m, y, x, pos): continue
                if any(norm(q - z.xy) < 1.5 for q in Q for z in signs): continue      # (room for its charge)
                if lg is not None:                         # (an SN2 still comes from the back)
                    c, l = (x.xy, lg.xy) if E is x else (at, pos[id(lg)])
                    if abs(adiff(ang((at if E is x else x.xy) - c), ang(l - c))) < 145: continue
                key = (round(abs(float(a[1] + b[1] - lo[1] - hi[1])) / 2 + g, 2), over, abs(adiff(t, 0 if right else 180)), not right)
                if best is None or key < best[0]: best = key, pos
    if best is None: return
    for a in P: a.xy = best[1][id(a)]; a._face = None
def _ph3(rm, atoms=False):
    """How many triphenylphosphorus groups rm has (atoms=True: their atoms, the P first), the P bonded to nothing metallic."""
    from rdkit import Chem
    q = Chem.MolFromSmarts("[P;!$(P~[!#1;!#5;!#6;!#7;!#8;!#9;!#14;!#15;!#16;!#17;!#34;!#35;!#53])](" + ")(".join(["c1[cH][cH][cH][cH][cH]1"] * 3) + ")")
    hit = rm.GetSubstructMatches(q); return hit if atoms else len(hit)
def _species(smi, abbrev="auto"):
    """from_smiles(), a triphenylphosphorus written PPh3 as every textbook's Wittig, Mitsunobu and Appel arrows have it."""
    from rdkit import Chem
    ps = Chem.SmilesParserParams(); ps.removeHs = False; rm = Chem.MolFromSmiles(smi, ps); hit = _ph3(rm, True) if rm else []
    if not hit or any(rm.GetAtomWithIdx(i).GetAtomMapNum() for mt in hit for i in mt[1:]): return from_smiles(smi, abbrev=abbrev)
    rw = Chem.RWMol(rm)
    for mt in hit: a = rw.GetAtomWithIdx(mt[0]); a.SetNoImplicit(True); a.SetNumExplicitHs(3); a.SetIsotope(99)
    for i in sorted({i for mt in hit for i in mt[1:]}, reverse=True): rw.RemoveAtom(i)
    rm = Chem.MolFromSmiles(Chem.MolToSmiles(rw), ps); at = [a.GetIdx() for a in rm.GetAtoms() if a.GetIsotope() == 99]
    for i in at: rm.GetAtomWithIdx(i).SetIsotope(0)
    smi = Chem.MolToSmiles(rm); order = [int(i) for i in re.findall(r"\d+", rm.GetProp("_smilesAtomOutputOrder"))]
    return from_smiles(smi, abbrev=abbrev, labels={order.index(i): "PPh3" for i in at})
def _one_way(species, texts):
    """The one way a mechanism is written here, whatever atom order, map numbers, species order (after the substrate) and
    arrow order it came in: (species, step texts, {number given: number used}), or None if it cannot be read. The numbers
    follow each atom's surroundings and the arrows that use it, so equal requests are laid out by the same arithmetic."""
    from rdkit import Chem
    ps = Chem.SmilesParserParams(); ps.removeHs = False; ms = [Chem.MolFromSmiles(x, ps) for x in species.split(".")]
    if any(m is None for m in ms): return None
    atoms = [(k, a) for k, m in enumerate(ms) for a in m.GetAtoms()]; ix = {(k, a.GetIdx()): i for i, (k, a) in enumerate(atoms)}
    num = {a.GetAtomMapNum(): i for i, (_, a) in enumerate(atoms) if a.GetAtomMapNum()}; steps = []
    if len(num) != sum(1 for _, a in atoms if a.GetAtomMapNum()): return None
    for text in texts:                                     # each arrow as (kind, tail, head), its shared atom last in the tail
        out = []
        for t in [t for t in re.split(r"[;,\n]", text) if t.strip()]:
            m = _ARROW.fullmatch(t)
            if not m: return None
            a, b, kind, c, d = m.groups(); tail, head = [x for x in (a, b) if x], [x for x in (c, d) if x]
            if any(int(x.strip("H")) not in num for x in tail + head): return None
            tok = lambda x: (num[int(x.strip("H"))], x[0] == "H"); el = lambda x: "H" if x[0] == "H" else atoms[tok(x)[0]][1].GetSymbol()
            if d and len({c, d} & set(tail)) == 1:         # "3=4>4-7" is "3=4>7"
                near = c if c in tail else d
                if not (b and el(near) in _GIVES and el(a if near == b else b) not in _GIVES):
                    head = [d if near == c else c]; tail.sort(key=lambda x: x == near)
            elif b and c in tail and not d: tail.sort(key=lambda x: x == c)
            elif b and el(b) in _GIVES and el(a) not in _GIVES: tail = [b, a]
            out.append((kind, "=" if b and re.match(r"\s*H?\d+\s*=", t) else "-", [tok(x) for x in tail], [tok(x) for x in head]))
        steps.append(out)
    rank = lambda v: [sorted(set(v)).index(x) for x in v]
    col = rank([(k > 0, a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge(), a.GetTotalNumHs(), a.GetNumRadicalElectrons(), a.GetDegree(), a.GetIsAromatic(),
                 a.GetPropsAsDict(True, True).get("_CIPCode", "")) for k, a in atoms])
    def refine(col):
        while True:
            use = [[] for _ in atoms]
            for k, st in enumerate(steps):
                for kind, sym, tail, head in st:
                    for e, end in enumerate((tail, head)):
                        for j, (i, h) in enumerate(end): use[i].append((k, kind, sym, e, j, h, tuple((col[z], y) for z, y in tail), tuple((col[z], y) for z, y in head)))
            new = rank([(col[i], tuple(sorted(use[i])), tuple(sorted((str(b.GetBondType()), str(b.GetStereo()), col[ix[k, b.GetOtherAtomIdx(a.GetIdx())]]) for b in a.GetBonds())))
                        for i, (k, a) in enumerate(atoms)])
            if max(new) == max(col): return new
            col = new
    col = refine(col)
    while True:                                            # atoms alike in every way: either may be called the first
        seen = Counter(col[i] for i in num.values()); tie = min((c for c, n in seen.items() if n > 1), default=None)
        if tie is None: break
        i = min(i for i in num.values() if col[i] == tie); col = refine([2 * c + (c == tie and z != i) for z, c in enumerate(col)])
    order = {n: j + 1 for j, n in enumerate(sorted(num, key=lambda n: col[num[n]]))}; name = {i: order[n] for n, i in num.items()}
    for m in ms:
        for a in m.GetAtoms(): a.SetAtomMapNum(order.get(a.GetAtomMapNum(), 0))
    ms = [Chem.MolToSmiles(m) for m in ms]; w = lambda x: "H" * x[1] + str(name[x[0]])
    return ".".join(ms[:1] + sorted(ms[1:])), ["; ".join(sorted(s.join(map(w, a)) + k + "-".join(map(w, b)) for k, s, a, b in st)) for st in steps], order
def _in_flow(text, uses):
    """One step's arrows in the order the electrons flow, from the donor on, whatever order they were written in."""
    left = [t.strip() for t in re.split(r"[;,\n]", text) if t.strip()]; out = []
    ends = lambda t: [set(re.findall(r"H?\d+", e)) for e in (t.split(">") + [""])[:2]]
    hit = lambda t: any(ends(u)[1] & ends(t)[0] for u in left if u is not t)
    while left:
        nxt = [t for t in left if out and ends(out[-1])[1] & ends(t)[0]] or [t for t in left if not hit(t)] or left
        t = min(nxt, key=lambda t: (len(ends(t)[0]), -sum(uses[x.strip("H")] for x in ends(t)[1]))); left.remove(t); out.append(t)
    return "; ".join(out)
def _same_seats(m, smi, role):
    """Of atoms alike by symmetry (acetone's two methyls) the arrows use the same one however the SMILES was written: the
    map numbers move, within the molecule's symmetry, to the seats furthest right in the drawing."""
    from rdkit import Chem
    ps = Chem.SmilesParserParams(); ps.removeHs = False; rm = Chem.MolFromSmiles(smi, ps); by = {a.mapno: a for a in m.atoms if a.mapno}
    if rm is None or not by: return
    for a in rm.GetAtoms(): a.SetIntProp("n", a.GetAtomMapNum()); a.SetAtomMapNum(0)
    q = Chem.RemoveHs(rm) if not any(a.label == "H" for a in m.atoms) else rm
    at = [a.GetIntProp("n") for a in q.GetAtoms()]
    d = to_rdkit(m); w, ix = d[0], d[1]
    for a in w.GetAtoms(): a.SetAtomMapNum(0)
    back = {i: a for a in m.atoms for i in [ix.get(a.uid)] if i is not None}; rank = {ix[a.uid]: k for k, a in enumerate(sorted(m.atoms, key=lambda a: tuple(-np.round(a.xy, 3)))) if a.uid in ix}
    best = None
    for g in w.GetSubstructMatches(q, uniquify=False, useChirality=True, maxMatches=5000):
        got = sorted((role.get(n, 999), rank.get(i, 999), i, n) for n, i in zip(at, g) if n)
        if all(i in back for *_, i, _ in got) and (best is None or [x[:2] for x in got] < [x[:2] for x in best]): best = got
    if not best: return
    for a in m.atoms: a.mapno = None
    for _, _, i, n in best: back[i].mapno = n
def _mk(a):
    """An atom's name in the arrows: its map number, or the id of the H it is drawn for."""
    return getattr(a, "_mech_h", None) or getattr(a, "mapno", None)
def _heavy(atoms): return sum(a.label != "H" for a in atoms)
def _face_as_before(m, was):
    """Turn the whole step back so that the substrate stands as it did before (join() may have turned it, or turned it over, onto a larger
    partner): by the 30-degree step nearest the turn its atoms made."""
    A = [a for a in m.atoms if a.uid in was]
    if len(A) < 2: return
    P = np.array([was[a.uid] for a in A]); Q = np.array([a.xy for a in A]); P = P - P.mean(0); Q = Q - Q.mean(0)
    turn = lambda Q: (float((Q[:, 0] * P[:, 1] - Q[:, 1] * P[:, 0]).sum()), float((Q * P).sum()))
    flipped = math.hypot(*turn(Q * (-1, 1))) > math.hypot(*turn(Q)) + 0.1
    if flipped: m.flip(); Q = Q * (-1, 1)
    t = 30.0 * round(math.degrees(math.atan2(*turn(Q))) / 30.0)
    if flipped or abs(t) >= 60: m.rotate(t)
def _takes_part(m, p):
    return any(_mk(a) in p["use"] or p["use"] & set(p["hs"].get(_mk(a), ())) for a in m.atoms)
def _shown_h(plan, el):
    """The H atoms drawn out in each step: only those an arrow of that step uses, so that a species reads the same (HO-, OH,
    H2O) wherever its H atoms stay put. An O, or an N with one or two H atoms, has them all drawn if it has one drawn
    (H-O-H, never H-OH)."""
    show = []
    for p in plan:
        used = {x for x in p["use"] if isinstance(x, str)}; show.append(set(used))
        for n, hs in p["hs"].items():
            if used & set(hs) and (el[n] == "O" or el[n] != "C" and len(hs) < 3): show[-1] |= set(hs)
    return show
def _draw_h(m, hs, show, el):
    """Draw out the H atoms of m that this step shows, as atoms of their own."""
    for a in list(m.atoms):
        n = getattr(a, "mapno", None)
        if n is None or n not in hs: continue
        have = {getattr(x, "_mech_h", None) for x in m.nbrs(a)}; miss = [h for h in hs[n] if h in show and h not in have]
        if not miss: continue
        drawn = [x for x in m.nbrs(a) if x.label == "H" and _mk(x) is None]     # (an H the SMILES draws)
        new = drawn[:len(miss)]
        if len(new) < len(miss):
            r = len(miss) - len(new)
            new += [m.attach(a, None, "H") for _ in range(r)] if not a.drawn else m.unfold(a, r)
        for h, x in zip(miss, new): x._mech_h = h
def _as_drawn(m):
    """A by-product standing by itself, drawn as the same species drawn on its own is (its house orientation)."""
    if sum(a.label != "H" for a in m.atoms) < 2 or any(getattr(a, "generic", False) for a in m.atoms): return m
    from rdkit import Chem
    try: return _species(Chem.MolToSmiles(to_rdkit(m)[0]))
    except Exception: return m                             # (an R group and the like: as it left)
def _react(m, p, at, k):
    """Carry out a step's arrows on m: bonds broken, made and changed in order, then the charges and unpaired electrons."""
    old = lambda q: m.find(at(q[0]), at(q[1])); brk, new, chg = [], [], []
    seq = [tuple(d[1:]) if d[0] == "new" else tuple(d) for _, _, d in p["ar"] if isinstance(d, tuple)] + \
          [s for _, s, _ in p["ar"] if isinstance(s, tuple)]
    for a in m.atoms: a._opened = False
    done = set(); bent = []; bare = [a for a in m.atoms if a.label == "C" and not a.show]; pose = p.get("pose")
    for q in seq:
        f = frozenset(q)
        if f in done: continue
        done.add(f); v = p["dE"].get(f, 0); b = old(q); o = (b.order if b else 0) + v // 2
        if b is None and o > 0: new.append((q, o))
        elif b is not None and o <= 0: brk.append(q)
        elif b is not None and v: chg.append((q, o))
    if pose:                                               # a ring closed: its atoms are in place already
        for a in m.atoms:
            if a.uid in pose: a.xy = pose[a.uid].copy()
        here = [e for e in new if at(e[0][0]).uid in pose and at(e[0][1]).uid in pose]
        for (x, y), o in here: m.bond(at(x), at(y), order=o)
        for (x, y), _ in here:                             # (their H atoms and what else is small, out of the new ring)
            for a in (at(x), at(y)):
                for h in [h for h in m.nbrs(a) if h.label == "H" and h.uid not in p["hin"]]:
                    m.atoms.remove(h); i = m.bonds.index(m.find(a, h)); b = m.bonds.pop(i)
                    h.xy = pose[h.uid] = a.xy + dirv(m.free_angle(a)); m.atoms.append(h); m.bonds.insert(i, b)
        new = [e for e in new if e not in here]
    for q in brk:
        a, b = at(q[0]), at(q[1])
        if b.label == "H" or len(m.frag(a)) and len(m.branch(b, a)) < len(m.branch(a, b)): a, b = b, a
        if a.label == "H" and b.drawn or m.ring_of(old(q)): m.unbond(a, b)      # (a ring opened)
        else: m.merge(m.release(a, b))
    for (x, y), o in new:
        a, b = at(x), at(y)
        if _three_ring(m, a, b): continue
        if any(z is b for z in m.frag(a)):
            raise ValueError(_BY_HAND.format(k + 1))
        cum = [c for c in (a, b) if len(m.nbrs(c)) == 2 and not c.drawn and all(m.find(c, n).order == 2 for n in m.nbrs(c))]
        if not _cross_towards(m, a, b, o) and not _join_level(m, a, b, o): m.join(a, b, order=o); _spread(m, a, b)
        if cum: bent.append(cum[0])
        for c in (a, b):                                   # (a carbon of an opened epoxide or bromonium ion: 120 deg again)
            t = sorted(ang(n.xy - c.xy) % 360 for n in m.nbrs(c))
            if len(t) == 3 and max((t[i - 2] - t[i]) % 360 for i in range(3)) > 135 and not any(m.ring_of(m.find(c, n)) for n in m.nbrs(c)):
                m._trigonal(c, True)
    for q, o in chg: old(q).order = o
    for c in bent:                                         # O=C=O bent by the attack: every atom moves here anyway, so the
        dbl = [n for n in m.nbrs(c) if m.find(c, n).order == 2]     # C=O left stands up, as in any other structure
        if len(dbl) == 1 and not m.nbrs(dbl[0])[1:]: m.rotate(90.0 - ang(dbl[0].xy - c.xy), about=c.xy)
    for x, v in p["q"].items():
        a = at(x)
        if a is None: continue
        a.charge = v; r = p["dN"].get(x, 0)
        if r % 2: a.radical = 0 if a.radical else 1
    for c in {id(c): c for q in [q for q, _ in chg + new] + brk for c in (at(q[0]), at(q[1])) if c is not None}.values():      # a new nitrile, nitrilium, acylium or allene: straight
        nb = m.nbrs(c)
        if len(nb) != 2 or sum(m.find(c, n).order for n in nb) != 4 - (c.label == "C" and c.charge == 1) or max(m.find(c, n).order for n in nb) == 1 or c.label == "S": continue
        x, y = sorted(nb, key=lambda n: len(m.branch(n, c))); off = adiff(ang(c.xy - y.xy), ang(x.xy - c.xy))
        if abs(off) > 5 and not m.ring_of(m.find(c, x)): m.swing(x, c, off)
    for a in bare:                                         # (a migrating methyl, labelled while it stood alone)
        if a.label != "C" and m.nbrs(a): a.label = "C"; a.show = False
    if pose and p["conc"]:                                 # (nothing leaves: every atom stays where it was)
        for a in m.atoms:
            if a.uid in pose: a.xy = pose[a.uid].copy()
    return bool(bent or pose)
_BY_HAND = ("mechanism: step {} closes a ring that is not laid out here (one end of a chain attacking the other, drawn stereochemistry, an E "
            "alkene the ring would show Z, or a bridged product): place this mechanism by hand (REFERENCE.md, Mechanisms: the ring product first, "
            "copied and opened for the reactant; examples/11_ring_forming.py)")
def _ring_ready(fr, live, p, k):
    """If this step closes a ring of four or more, draw what reacts round that ring: every atom where the product has it,
    the new bond at the right (or the partner that brings the fewer ring atoms, moved out a little). fr takes in the
    partners concerned; the rest of `live` is returned. p["pose"] keeps the atoms' places after the step, p["conc"] says
    that all its arrows run round the ring."""
    from rdkit import Chem
    from rdkit.rdBase import BlockLogs
    from ._smiles import from_smiles
    new = list(dict.fromkeys(tuple(sorted(d[1:], key=str)) for _, _, d in p["ar"] if isinstance(d, tuple) and d[0] == "new"))
    ms = [fr] + live; at = lambda x: next((a for m in ms for a in m.atoms if _mk(a) == x), None)
    ends = [(at(x), at(y)) for x, y in new]; nb = {}
    for a, b in [(b.a, b.b) for m in ms for b in m.bonds] + ends: nb.setdefault(a.uid, set()).add(b.uid); nb.setdefault(b.uid, set()).add(a.uid)
    def ring(a, b):                                        # shortest way back from b to a, not by their own bond
        seen, todo = {a.uid: None}, [a.uid]
        for x in todo:
            for y in sorted(nb[x]):
                if y in seen or (x == a.uid and y == b.uid): continue
                seen[y] = x; todo.append(y)
        out = [b.uid] if b.uid in seen else []
        while out and seen[out[-1]] is not None: out.append(seen[out[-1]])
        return out
    rings = [(g, e) for g, e in ((ring(a, b), (a, b)) for a, b in ends) if len(g) > 3]
    if not rings: return live
    path, shut = rings[0]
    if any(b.style in ("wedge", "hash") for m in ms for b in m.bonds): raise ValueError(_BY_HAND.format(k + 1))
    g = set(path); hin = {a.uid for m in ms for a in m.atoms if a.uid in g and a.label == "H"}   # (an H passed on inside the ring)
    onto = [m for m in ms if hin and any(x.uid in g and y.uid not in g and y.label != "H" and any(y is z for z in m.atoms) for a, b in ends for x, y in ((a, b), (b, a)))]
    used = [m for m in ms if m is not fr and (any(m is x for x in onto) or any(a.uid in g for a in m.atoms))]; frag = {a.uid: i for i, m in enumerate(ms) for a in m.atoms}
    m_atoms = {id(m): list(m.atoms) for m in ms}; far = [a.uid for m in onto for a in m.atoms]
    if hin and len(g) < 5 and len({frag[u] for u in g}) == 1:
        raise ValueError(f"mechanism: step {k + 1} hands an H to an atom next door in the same molecule, a ring of {len(g)} with no room for its arrows. "
                         "Write it as two steps through the water, alcohol or base there ('3>H5; H5-5>5', then '5>H4; H4-4>4')")
    for m in used: fr.merge(m)
    ms = [fr]; rd, idx = to_rdkit(fr); rd = Chem.RWMol(rd); Chem.Kekulize(rd, clearAromaticFlags=True); uid = {i: u for u, i in idx.items()}
    if any(b.GetStereo() > Chem.BondStereo.STEREOANY for b in rd.GetBonds()): raise ValueError(_BY_HAND.format(k + 1))
    for f, v in p["dE"].items():                           # both sides of the step at once: every bond either has, at its lower order
        if any(isinstance(x, str) and at(x).uid not in hin for x in f): continue
        i, j = (idx[at(x).uid] for x in f); b = rd.GetBondBetweenAtoms(i, j)
        if b is None: rd.AddBond(i, j, Chem.BondType.SINGLE)
        else: b.SetBondType({2: Chem.BondType.DOUBLE}.get(int(min(b.GetBondTypeAsDouble(), b.GetBondTypeAsDouble() + v // 2)), Chem.BondType.SINGLE))
    for u in hin: rd.GetAtomWithIdx(idx[u]).SetAtomicNum(8)   # (two bonds and no H of its own: laid out as an O would be)
    for a in rd.GetAtoms():                                # (mCPBA's O with its old bonds and its new ones: room for four)
        if a.GetDegree() > 2 and a.GetSymbol() == "O" and hin or a.GetDegree() > 4: a.SetAtomicNum(16)   # (or a CMe2Br's C)
    hs = [a.GetIdx() for a in rd.GetAtoms() if a.GetAtomicNum() == 1]
    for a in rd.GetAtoms():
        a.SetNoImplicit(False); a.SetNumExplicitHs(0); a.SetNumRadicalElectrons(0); a.SetAtomMapNum(0)
        if a.GetFormalCharge() and uid.get(a.GetIdx()) in g and not (a.GetSymbol() == "N" and a.GetDegree() > 3): a.SetFormalCharge(0)
    for i in sorted(hs, reverse=True): rd.RemoveAtom(i)
    keep = [i for i in range(len(hs) + rd.GetNumAtoms()) if i not in hs]
    for a in rd.GetAtoms():
        if a.GetSymbol() == "N" and a.GetDegree() > 3: a.SetFormalCharge(1)   # (a tertiary amine that closed the ring)
    quiet = BlockLogs()                                    # (RDKit's own banner for a failure: the error below says it)
    try: Chem.SanitizeMol(rd)
    except Exception: raise ValueError(_BY_HAND.format(k + 1)) from None
    del quiet; L = from_smiles(Chem.MolToSmiles(rd), abbrev=False)
    if any(getattr(a, "_tmpl", None) for a in L.atoms): raise ValueError(_BY_HAND.format(k + 1))
    xy = {uid[keep[i]]: L[n].xy.copy() for n, i in enumerate(map(int, re.findall(r"\d+", rd.GetProp("_smilesAtomOutputOrder")))) if keep[i] in uid}
    p["conc"] = bool(hin) or len(p["ar"]) > 1 and all(at(x) is not None and at(x).uid in g for x in p["use"])
    count = Counter(frag[u] for u in g); few = min(count, key=lambda i: (count[i], -i)) if len(count) > 1 else None
    pair = few is None and (not p["conc"] or any(not isinstance(t, tuple) and at(t) in shut for _, t, d in p["ar"] if isinstance(d, tuple) and d[0] == "new"))
    if pair and not hin and len(path) > 4: raise ValueError(_BY_HAND.format(k + 1))   # (a longer chain meeting itself reads best placed by eye)
    c = np.mean([xy[u] for u in g], 0); right = [xy[u] for u in g if frag[u] == few] if few is not None else [xy[a.uid] for a in shut]
    t = -math.radians(ang(np.mean(right, 0) - c)); t = math.pi - math.radians(ang(np.mean([xy[u] for u in far if u in xy], 0) - c)) if far else t; R = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
    xy = {u: np.round(R @ (q - c), 6) for u, q in xy.items()}; el = {a.uid: a for a in fr.atoms}
    def up(sg): return (round(sum(sg * q[1] for u, q in xy.items() if el[u].drawn), 2), round(sum(sg * q[1] for q in xy.values()), 2),
                        sorted((round(sg * q[1], 2), round(q[0], 2), el[u].label) for u, q in xy.items()))
    if up(-1) > up(1): xy = {u: q * (1, -1) for u, q in xy.items()}
    for a in fr.atoms:
        if a.uid in xy: a.xy = xy[a.uid].copy()
    for a in list(fr.atoms):
        if a.uid in xy: continue
        o = fr.nbrs(a)[0]; fr.atoms.remove(a); t = fr.free_angle(o); fr.atoms.append(a); a.xy = xy[a.uid] = o.xy + dirv(t)
    for m in onto:                                         # (mCPBA: the C the O-H bond's electrons go to on the H's side)
        ids = {a.uid for a in m_atoms[id(m)]}
        for _, s, d in p["ar"]:
            if not isinstance(s, tuple) or not isinstance(d, tuple) or d[0] != "new": continue
            O, Y = sorted((at(d[1]), at(d[2])), key=lambda a: a.uid in ids); H = next((at(x) for x in s if at(x) is not O), None)
            if O.uid not in g or Y.uid not in ids or H is None or H.uid not in g: continue
            u = unit(np.mean([xy[(y if y.uid in ids else x).uid] for x, y in ends if (x.uid in ids) != (y.uid in ids)], 0) - O.xy)
            if cross(u, H.xy - O.xy) * cross(u, Y.xy - O.xy) < 0:
                for a in m_atoms[id(m)]: v = a.xy - O.xy; a.xy = O.xy + 2 * (v @ u) * u - v; xy[a.uid] = a.xy.copy()
    p["pose"] = {u: q.copy() for u, q in xy.items()}; p["hin"] = hin; p["ring"] = g
    for a in fr.atoms:                                     # (H2C=O, H2C=PPh3: a plain vertex of the ring)
        if a.uid in g and getattr(a, "_pairc", False) and (p["conc"] or not a.charge): a.label = "C"; a.show = a._pairc = False
    p["few"] = {a.uid for a in fr.atoms if few is not None and frag[a.uid] == few}
    for a in fr.atoms:
        if a.uid in p["few"]: a.xy = a.xy + (0.6, 0.0)
    for i in sorted({frag[a.uid] for m in onto for a in m_atoms[id(m)]}):   # (a C=C adding to one ring atom, mCPBA's O: moved off it)
        pr = [(a, b) if a.uid in g else (b, a) for a, b in ends if (a.uid in g) != (b.uid in g) and i in (frag[a.uid], frag[b.uid])]
        d = unit(np.mean([y.xy for _, y in pr], 0) - np.mean([x.xy for x, _ in pr], 0)) * 0.9
        for a in fr.atoms:
            if frag[a.uid] == i: a.xy = a.xy + d
        for y, w in [(pr[0][1], pr[-1][1]), (pr[-1][1], pr[0][1])] if len(pr) == 2 and fr.find(pr[0][1], pr[1][1]) else ():   # its groups
            ex = [n for n in fr.nbrs(y) if n is not w]; t = ang(w.xy - y.xy)     # as on any C=C, the single one pointing away
            if any(fr.ring_of(fr.find(y, n)) for n in ex) or len(ex) not in (1, 2): continue
            tg = sorted((t + 120.0, t - 120.0), key=lambda v: abs(adiff(v, ang(d))))
            ex.sort(key=lambda n: abs(adiff(ang(n.xy - y.xy), tg[0])))
            for n, v in zip(ex, tg): fr.swing(n, y, adiff(v, ang(n.xy - y.xy)))
    if pair:                                               # one end attacking the other (a betaine, an amine oxide's H): the ring's
        path = [el[u] for u in path]; n = len(path); old = [a.xy.copy() for a in path]; c = np.mean(old, 0); R = 0.5 / math.sin(math.pi / (n + 1))
        side_ = [_off_ring(fr, a, g) for a in path]        # atoms on the regular polygon with a side more, its gap where the bond forms
        sg = 1 if adiff(ang(old[1] - c), ang(old[0] - c)) > 0 else -1; mid = ang((old[0] + old[-1]) / 2 - c)
        for i, v in enumerate(side_):
            t = mid + sg * 360.0 / (n + 1) * (i + 1); q = c + dirv(t) * R; turn = adiff(t, ang(old[i] - c))
            for z in v: z.xy = q + rotv(z.xy - old[i], turn)
            path[i]._opened = True                         # (check(): a wide angle there is the layout's)
    for x in {e.uid: e for q in ends for e in q}.values():   # an end of the ring: its groups as they stand before
        rn = [n for n in fr.nbrs(x) if n.uid in g]; ex = [n for n in fr.nbrs(x) if n.uid not in g]
        if len(rn) != 1 or not ex or any(fr.ring_of(fr.find(x, n)) for n in ex): continue
        t = ang(rn[0].xy - x.xy); three = sum(fr.find(x, n).order for n in rn + ex) == 4 and len(ex) == 1 and not x.charge
        if len(ex) == 2: ex.sort(key=lambda n: -((ang(n.xy - x.xy) - t) % 360)); tg = {ex[0]: t - 120.0, ex[1]: t + 120.0}
        elif three and max(fr.find(x, n).order for n in rn + ex) > 2: tg = {ex[0]: t + 180.0}
        elif len(ex) != 2: continue
        for n, v in tg.items(): fr.swing(n, x, adiff(v, ang(n.xy - x.xy)))
    for b in fr.bonds:                                     # an E or Z the SMILES gives that the ring cannot show
        e = getattr(b, "_ez", None); u = b.b.xy - b.a.xy; side = lambda a: u[0] * (a.xy - b.a.xy)[1] - u[1] * (a.xy - b.a.xy)[0]
        if e and (side(e[0]) * side(e[1]) > 0) == (e[2] == "E"): raise ValueError(_BY_HAND.format(k + 1))
    return [m for m in live if not any(m is x for x in used)]
def _ease(m, ldir):
    """Where a step's new bond has set two groups on each other (Boc2O's tetrahedral intermediate), turn the smaller side of
    a single bond over about that bond (its wedges swap), or 30 deg aside, the one move that clears most at each go. ldir(a):
    the way a's label reads."""
    vis = [a for a in m.atoms if not a.hidden]; bs = [b for b in m.bonds if not (b.a.hidden or b.b.hidden)]
    pr = [(a, b) for i, a in enumerate(vis) for b in vis[i + 1:] if m.find(a, b) is None and not any(m.find(n, b) for n in m.nbrs(a))]
    wide = {id(a): min(1.0, sum(map(_glyph_w, a.label)) - 0.22) * np.array({"right": (1, 0), "left": (-1, 0), "up": (0, 1), "down": (0, -1)}[ldir(a)]) for a in vis if a.drawn and len(a.label) > 1}
    def cost():
        P = {id(a): [a.xy] + ([a.xy + wide[id(a)]] if id(a) in wide else []) for a in vis}
        return round(sum(max(0.0, 0.9 - min(norm(p - q) for p in P[id(a)] for q in P[id(b)])) for a, b in pr if norm(a.xy - b.xy) < 2.2) +
                     sum(_seg_x(p.a.xy, p.b.xy, q.a.xy, q.b.xy) for i, p in enumerate(bs) for q in bs[i + 1:] if not {id(p.a), id(p.b)} & {id(q.a), id(q.b)}), 3)
    now = cost()
    for _ in range(4):
        if now < 0.05: return
        best = None
        for k, b in enumerate(m.bonds):
            if b.order != 1 or m.ring_of(b) or b.a.label == "H" or b.b.label == "H": continue
            A, B = m.branch(b.a, b.b), m.branch(b.b, b.a); br, x, y = (A, b.a, b.b) if len(A) < len(B) else (B, b.b, b.a)
            old = [z.xy.copy() for z in br]; u = unit(x.xy - y.xy); rest = [ang(n.xy - y.xy) for n in m.nbrs(y) if n is not x]
            for t in (0, 30, -30):                         # (0: over)
                if len(br) < 2 and not t or t and any(abs(adiff(ang(u) + t, w)) < 59 for w in rest): continue
                for z, q in zip(br, old): v = q - y.xy; z.xy = y.xy + (rotv(v, t) if t else 2 * (v @ u) * u - v)
                key = (cost() + 0.05 * bool(t), len(br), k, t)
                if best is None or key < best[0]: best = key, br, [z.xy.copy() for z in br]
            for z, q in zip(br, old): z.xy = q
        if best is None or best[0][0] > now - 0.05: return
        (now, *_, t), br, pos = best; ids = {id(z) for z in br}
        for z, q in zip(br, pos): z.xy = q
        now = cost()
        for b in m.bonds if not t else ():
            if id(b.a) in ids and b.style in ("wedge", "hash"): b.style = "hash" if b.style == "wedge" else "wedge"
            if id(b.a) in ids and id(b.b) in ids and b.side in ("left", "right"): b.side = "left" if b.side == "right" else "right"
def _reopen(m, g):
    """A ring that only an H passed on had closed is a chain again: its square corners go back to 120 deg."""
    for c in [a for a in m.atoms if a.uid in g and a.label != "H"]:
        nb = m.nbrs(c)
        if any(m.ring_of(m.find(c, n)) for n in nb): continue
        if len(nb) == 3:
            th = sorted(ang(n.xy - c.xy) % 360 for n in nb)
            if min((th[i] - th[i - 1]) % 360 for i in range(3)) < 100: m._trigonal(c, True)
        if len(nb) != 2 or max(m.find(c, n).order for n in nb) > 2: continue
        x, y = sorted(nb, key=lambda n: len(m.branch(n, c))); d = adiff(ang(x.xy - c.xy), ang(y.xy - c.xy))
        if abs(d) < 115: m.swing(x, c, math.copysign(120.0, d) - d)
def _off_ring(m, a, g):
    """a and what hangs on it outside the ring g (atom uids)."""
    out, todo = [a], [a]
    while todo:
        for z in m.nbrs(todo.pop()):
            if z.uid not in g and not any(z is q for q in out): out.append(z); todo.append(z)
    return out
def _three_ring(m, a, b):
    """Close a three-membered ring (a bromonium ion, an epoxide): a and b already share a neighbour, or are next to each
    other's. The atom outside the older bond stands at the apex over it, on its open side. False if this is not one."""
    com = [n for n in m.nbrs(a) if m.find(n, b) is not None]
    if len(com) != 1: return False
    c = com[0]; tri = [a, b, c]
    apex = min(tri, key=lambda t: (sum(len(m.branch(n, t)) for n in m.nbrs(t) if not any(n is z for z in tri)), t.label == "C"))
    p, q = [t for t in tri if t is not apex]
    if m.find(p, q) is None: apex, (p, q) = c, (a, b); return False
    mid = (p.xy + q.xy) / 2; u = unit(np.array([-(q.xy - p.xy)[1], (q.xy - p.xy)[0]])); fr = {id(apex)} | {id(x) for n in m.nbrs(apex)
        if not any(n is z for z in tri) for x in m.branch(n, apex)}
    rest = [x.xy for x in m.atoms if id(x) not in fr and x is not p and x is not q]
    side = max((1, -1), key=lambda k: (round(min([norm(mid + k * u * 0.87 - r) for r in rest] or [9.0]), 1), k * u[1], k * u[0]))
    d = mid + side * u * math.sqrt(3) / 2 - apex.xy
    for x in m.atoms:
        if id(x) in fr: x.xy = x.xy + d
    m.bond(a, b); m._moved = getattr(m, "_moved", set()) | {x.uid for x in m.atoms if id(x) in fr}
    for v, o in ((p, q), (q, p)):                          # their own groups swing out clear of the new ring
        ex = [n for n in m.nbrs(v) if n is not o and n is not apex]; t = ang(2 * v.xy - o.xy - apex.xy)
        if not ex or len(ex) > 2 or any(m.ring_of(m.find(v, n)) for n in ex): continue
        ex.sort(key=lambda n: adiff(ang(n.xy - v.xy), t))
        pos = m._relay(v, {n: t + 30.0 * (2 * i - len(ex) + 1) for i, n in enumerate(ex)})
        if pos is not None: m._apply_pos(v, pos)
    return True
