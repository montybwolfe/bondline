"""bondline engine: Scene methods, part 3 of 3: pointers, orbitals, dipoles, wiggles, brackets and branched and
cycle arrows as primitives, drawing and saving (_draw, save, save_pdf, zoom), the checks (check, balance,
validate, continuity, review), and side_by_side and layout_hits."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
from ._core import *  # noqa: F401,F403
from types import SimpleNamespace
import json
import matplotlib.path as _mpath
from matplotlib.colors import to_rgba


def _step(fn, s):
    """A step given as a Mol, a list of Mols or row items (what row() returned: its structures): its Mols, as a list."""
    out = []
    for x in (s if isinstance(s, (list, tuple)) else [s]):
        if isinstance(x, Group): out += list(x.mols)
        elif isinstance(x, Mol): out.append(x)
        else: raise TypeError(f"{fn}(): a step is a Mol or a list of them (or what row() returned, without its '+' and "
                              f"arrows), not {type(x).__name__}" + (f" {x!r}" if isinstance(x, (str, int, float)) else ""))
    return out


def _label_subs(units, bo=1, onium=False):
    """Substituents written into a label after its anchor (H3, Me2, Et, Boc, tBu, F3, R2 ...), or None if the
    label holds anything else (O2 of CO2Me, a bracket), when its valence cannot be read from the label. A numbered
    group (R¹ of NR¹R²) is one substituent, a counted one (R₂ of NR₂) is several."""
    n = 0
    for k, x in enumerate(units):
        if k == 0: continue
        if x == "MIDA": return None                    # (a chelate on B, like pin: not one substituent)
        mm = re.fullmatch(r"(H|(?:tert|sec|iso|t|i|n|s|c)?(?:%s)|R|R'|X|F|Cl|Br|I)(\d*)" % _ABBR_RE, x)
        if not mm: return None
        n += 1 if r_ident(units, k, bo, onium) else int(mm.group(2) or 1)
    return n



def _chair_hint(g1, g2):
    """Advice for two groups on neighbouring chair() atoms whose labels meet: their axial and equatorial (or two
    equatorial) bonds converge in projection, so one longer and the other shorter parts them; names the better way."""
    m = g1.mol; n1, n2 = m.nbrs(g1), m.nbrs(g2)
    if g2.mol is not m or len(n1) != 1 or len(n2) != 1: return ""
    p1, p2 = n1[0], n2[0]
    if not (getattr(p1, "_tmpl", None) == getattr(p2, "_tmpl", None) == "chair") or m.find(p1, p2) is None: return ""
    u1, u2 = unit(g1.xy - p1.xy), unit(g2.xy - p2.xy)
    gap = lambda l1, l2: norm(p1.xy + u1 * l1 - p2.xy - u2 * l2)
    x, y = (g1, g2) if gap(1.2, 0.85) >= gap(0.85, 1.2) else (g2, g1)
    return (f": on a chair these two bonds converge; draw the one to {x} longer (length=1.2) and the one to {y} shorter "
            f"(length=0.85), or put the ring on other chair atoms")

class _SceneFinish:
    def _site_xy(self, a):
        """Centre (pt) of atom a's site dot: on the vertex, except at the bare end of an offset double bond (a terminal
        CH2=), where the vertex is the end of the main line only: there it sits on the middle of the pair's end and caps
        both lines rather than hanging off one."""
        P = self.P(a); nb = [x for x in a.mol.nbrs(a) if not getattr(x, "hidden", False)]
        if a.drawn or len(nb) != 1: return P
        b = a.mol.find(a, nb[0])
        if b is None or b.order != 2 or b.style not in ("plain", "bold"): return P
        s = self._dside(b)
        if s == 0: return P
        return P + perp(unit(self.P(b.b) - self.P(b.a))) * s * self.st.dbl / 2
    def _ptr_target(self, t, d):
        """(point, gap) for a pointer aimed at target t from direction d (unit, from the target towards the note): how far
        from the point its tip stops. The head, as drawn coming in along -d, keeps clear of the atom's label letters
        (1.5 pt: the tip stops at the letters it points at, not beyond the label's far end), or of the bonds round a
        bare atom (1.4 pt: a crowded vertex is pointed at, not run into), its site dot, or the bond's lines."""
        st = self.st; d = unit(np.asarray(d, float))
        if isinstance(t, Atom):
            T = self._site_xy(t) if t.site else self.P(t)
            lo = (self.SITE_R * st.lw + 2.2) if t.site else 0.2 * st.bond
            if t.drawn and t._g:
                hs = [h for g in t._g for h in g["hulls"]]
                E = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs]); s0 = np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int)
                return T, self._head_clear(T, d, lambda Q: _polys_dist(Q, E, s0).min(1), 1.5, 2.0)
            S = [np.r_[P[i], P[i + 1]] for b in t.mol.bonds if t in (b.a, b.b)
                 for pr in (getattr(b, "_prims", None) or [("line", [self.P(b.a), self.P(b.b)])])   # (not drawn yet: centre line)
                 if pr[0] in ("line", "poly") for P in [np.asarray(pr[1], float).reshape(-1, 2)] for i in range(len(P) - 1)]
            if not S: return T, lo
            S = np.array(S); return T, self._head_clear(T, d, lambda Q: _segs_dist(Q, S).min(1) - st.lw / 2, 1.4, lo, 0.6)
        if isinstance(t, Mid): return self._pt(t), 2.0
        a, b = t; T = (self.P(a) + self.P(b)) / 2; bd = a.mol.find(a, b)
        S = [np.r_[P[i], P[i + 1]] for pr in (bd._prims if bd is not None else []) if pr[0] in ("line", "poly")
             for P in [np.asarray(pr[1], float).reshape(-1, 2)] for i in range(len(P) - 1)]
        if not S: return T, 2.0 + st.lw / 2 + (st.dbl if bd is not None and bd.order >= 2 else 0.0)
        S = np.array(S); return T, self._head_clear(T, d, lambda Q: _segs_dist(Q, S).min(1) - st.lw / 2, 2.0, 0.0)
    PTR_HS = 0.8                  # a pointer's head is this size of a reaction arrow's
    def _head_clear(self, T, d, dist, need, lo, cap=1.5):
        """Least distance s >= lo (pt) along d from T at which a pointer's head, its tip at T + s d and pointing back along
        -d, keeps `need` pt from the ink that dist(points) measures; at most `cap` BU beyond lo (a pointer that comes in
        along a bond stops on it, where check() sees it, not past the next atom)."""
        st = self.st; tip0 = np.zeros(2); H = np.asarray(self._head(tip0, -d, self.PTR_HS)[1], float)
        rel = np.vstack([H[i] + (H[(i + 1) % len(H)] - H[i]) * f for i in range(len(H)) for f in np.linspace(0, 1, 5, endpoint=False)])
        S = lo + np.arange(0.0, cap * st.bond, 0.25); Q = (T + S[:, None, None] * d + rel[None]).reshape(-1, 2)
        ok = dist(Q).reshape(len(S), -1).min(1) >= need
        return float(S[int(np.argmax(ok))]) if ok.any() else float(S[-1])
    PTR_SIDES = {"below": (0, -1), "above": (0, 1), "left": (-1, 0), "right": (1, 0)}
    def _ptr_rays(self, p):
        """Segments (pt) along which pointer p's arrows will run, from its targets outward: known before the marks are
        placed (the arrows' lengths are not), so that marks keep out of their way."""
        B = self.st.bond; out = []
        u = np.array(self.PTR_SIDES[p.side], float) if isinstance(p.side, str) else dirv(float(p.side))
        far = 8.0 if isinstance(p.side, str) else p.length + 1.2
        for t in p.targets:
            T = self.P(t) if isinstance(t, Atom) else self._pt(t) if isinstance(t, Mid) else (self.P(t[0]) + self.P(t[1])) / 2
            out.append((T + u * 0.25 * B, T + u * far * B))
        return out
    def _ptr_ink(self, p):
        """What pointer p's note keeps clear of (pt): the line segments and the boxes of its molecules' ink (bonds,
        labels, charges and site labels, site dots, lone pairs)."""
        segs, boxes = [], []; st = self.st
        for m in p.mols():
            for b in m.bonds:
                prs = getattr(b, "_prims", None)               # (not drawn yet, when a row is laid out: its centre line)
                if prs is None: segs.append((self.P(b.a), self.P(b.b))); continue
                for pr in prs:
                    P = np.asarray(pr[1], float).reshape(-1, 2) if pr[0] in ("line", "poly") else None
                    if P is None: continue
                    if pr[0] == "line": segs += [(P[i], P[i + 1]) for i in range(len(P) - 1)]
                    else: boxes.append((*P.min(0), *P.max(0)))
            for a in m.atoms:
                boxes += [g["box"] for g in a._g or []]
                for k in ("_chg", "_rad", "_pc", "_num", "_site", "_amb"):
                    bk = self._mark_box(a, k)
                    if bk: boxes.append(bk)
                if a.site:
                    c, r = self._site_xy(a), self.SITE_R * st.lw; boxes.append((c[0] - r, c[1] - r, c[0] + r, c[1] + r))
                for _, c, d1, d2 in getattr(a, "_lp", []):
                    for d in (d1, d2): boxes.append((d[0] - st.lp_r, d[1] - st.lp_r, d[0] + st.lp_r, d[1] + st.lp_r))
            for pr in getattr(m, "_xprims", []):
                P = np.array(pr[1], float).reshape(-1, 2) if pr[0] in ("line", "poly") else np.array([pr[1] - pr[2], pr[1] + pr[2]])
                boxes.append((*P.min(0), *P.max(0)))
        return segs, boxes
    @staticmethod
    def _ink_extreme(segs, boxes, ax, lo, hi, sg):
        """Furthest reach (sg = +1: largest, -1: smallest coordinate on axis ax) of the ink lying within [lo, hi] on the
        other axis; None if none does."""
        o = 1 - ax; vals = []
        for p0, p1 in segs:
            a0, a1 = p0[o], p1[o]
            if max(a0, a1) < lo or min(a0, a1) > hi: continue
            for q in (p0, p1):
                if lo <= q[o] <= hi: vals.append(q[ax])
            if a1 != a0:
                for e in (lo, hi):
                    t = (e - a0) / (a1 - a0)
                    if 0 <= t <= 1: vals.append(p0[ax] + t * (p1[ax] - p0[ax]))
        for bx in boxes:
            if bx[2 + o] < lo or bx[o] > hi: continue
            vals.append(bx[2 + ax] if sg > 0 else bx[ax])
        return (max if sg > 0 else min)(vals) if vals else None
    def _note_clash(self, b1, b2):
        """Two notes too close: on one line closer than CAP_SEP (they would read as one), or corner to corner closer than
        0.5 BU across and 0.2 BU up or down."""
        B = self.st.bond; dx = max(b2[0] - b1[2], b1[0] - b2[2]); dy = max(b2[1] - b1[3], b1[1] - b2[3])
        return (dy < -0.1 * B and dx < self.CAP_SEP * B) or (dx < 0.5 * B and dy < 0.2 * B)
    def _ptr_geo(self, p, _memo=None):
        """Arrows and note of a pointer (pt): {'prims', 'texts', 'box'}. Its note keeps clear of the notes of the
        pointers declared before it: moved aside along the note line (its arrows then run from the note's nearest
        point), or, for a callout, further out."""
        st = self.st; B = st.bond; col = p.color or st.ink; prims, texts = [], []
        dash = (3.0 * st.lw, 2.0 * st.lw) if p.dashed else None; hs = self.PTR_HS
        memo = {} if _memo is None else _memo; avoid = []
        for q in self.pointers:
            if q is p: break
            if id(q) not in memo: memo[id(q)] = self._ptr_geo(q, memo)
            avoid += [t["box"] for t in memo[id(q)]["texts"]]
        def arrow(pts):
            P = np.asarray(pts, float); tip = P[-1]; h = st.head_len * hs; kk = st.head_notch
            far_ = np.flatnonzero(np.hypot(*(P - tip).T) >= kk * h)
            if len(P) > 2 and len(far_):                  # a curve: the head sits on the chord from where the shaft
                j = int(far_[-1]); a_, b_ = P[j], P[min(j + 1, len(P) - 1)]; lo_, hi_ = 0.0, 1.0   # meets it (as in
                for _ in range(30):                                                               # _curve_arrow): no
                    mid = (lo_ + hi_) / 2                                                         # kink, however short
                    if norm(a_ + (b_ - a_) * mid - tip) >= kk * h: lo_ = mid
                    else: hi_ = mid
                cut = a_ + (b_ - a_) * lo_; d = unit(tip - cut); shaft = list(P[:j + 1]) + [cut, tip - d * 0.8 * h]
            else: d = unit(tip - P[0]); shaft = [P[0], tip - d * 0.8 * h]
            prims.append(("line", shaft, st.lw, col, dash, "butt")); prims.append(("poly", self._head(tip, d, hs)[1], col))
        def tip_for(t, v):                                # (point, tip) on target t for an arrow coming in from v
            T_, g_ = self._ptr_target(t, v); return T_, T_ + v * g_
        def clash(bx): return any(self._note_clash(bx, b2) for b2 in avoid)
        segs, boxes = self._ptr_ink(p)
        if isinstance(p.side, str):
            s_ = np.array(self.PTR_SIDES[p.side], float); ax = 1 if s_[1] else 0; sg = s_[ax]; o = 1 - ax; eo = np.eye(2)[o]
            Ts = [self._ptr_target(t, s_)[0] for t in p.targets]; c_o = float(np.mean([T[o] for T in Ts])); plan = []
            for t, T in zip(p.targets, Ts):               # a bond lying along the pointer's direction is met from one
                v = s_                                    # side at 35 deg, not run along: the outer side of the
                if isinstance(t, tuple) and abs(float(unit(self.P(t[1]) - self.P(t[0])) @ s_)) > math.cos(math.radians(30)):
                    so = np.sign(T[o] - c_o) if abs(T[o] - c_o) > 1e-6 else self._ptr_room_side(p, T, eo)   # targets,
                    v = unit(s_ + eo * so * math.tan(math.radians(35)))                                       # or the
                plan.append((t, *tip_for(t, v), v))                                                           # freer one
            ends = [e for _, _, e, _ in plan]
            far = (min if sg < 0 else max)(e[ax] for e in ends) + sg * p.length * B
            tails_at = lambda f: [e + v * ((f - e[ax]) / v[ax]) for _, _, e, v in plan]
            g0 = self._rich_geo(p.text, 0.0, 0.0, st.tsize, "center", "center", col) if p.text else None
            for _ in range(2):                            # the tails stand clear of everything in the strip the
                tl = tails_at(far); c0 = float(np.mean([q[o] for q in tl]))     # arrows and the note take
                span = [min(q[o] for q in ends + tl), max(q[o] for q in ends + tl)]
                if g0: half = (g0["box"][2 + o] - g0["box"][o]) / 2; span = [min(span[0], c0 - half), max(span[1], c0 + half)]
                ext = self._ink_extreme(segs, boxes, ax, span[0] - 0.1 * B, span[1] + 0.1 * B, sg)
                if ext is not None: far = (min if sg < 0 else max)(far, ext + sg * 0.25 * B)
            tl = tails_at(far); c0 = float(np.mean([q[o] for q in tl])); moved = False
            if p.text:
                def note(c):
                    if ax == 1: return self._rich_geo(p.text, c, far + sg * 0.15 * B, st.tsize, "center", "top" if sg < 0 else "bottom", col)
                    return self._rich_geo(p.text, far + sg * 0.15 * B, c, st.tsize, "right" if sg < 0 else "left", "center", col)
                g = note(c0); hit = [b2 for b2 in avoid if self._note_clash(g["box"], b2)]
                if hit:                                   # aside from an earlier note on the same side: the way whose
                    tg_ = {id(x) for t in p.targets for x in ((t.a, t.b) if isinstance(t, Mid) else t if isinstance(t, tuple) else (t,))}
                    lab = [x["box"] for m in p.mols() for a in m.atoms if id(a) not in tg_ for x in (a._g or [])]
                    E_ = np.array([[*q0, *q1] for q0, q1 in segs], float).reshape(-1, 4)
                    def paths(bx):                        # arrows (from the note's nearest point) cross least ink
                        out = []
                        for t, T, e, v in plan:
                            q = np.array([min(max(T[0], bx[0]), bx[2]), min(max(T[1], bx[1]), bx[3])]); q = q + unit(T - q) * 1.5
                            out.append((q, tip_for(t, unit(q - T))[1]))
                        return out
                    Ts_ = [T for _, T, _, _ in plan]
                    def cost(bx):                         # bonds crossed or run along, labels and earlier notes entered
                        n = 0
                        for (q, e), T in zip(paths(bx), Ts_):
                            n += sum(1 for r in E_ if _seg_x(q, e, r[:2], r[2:])) + sum(1 for b2 in lab + avoid if seg_box_gap(q, e, b2) < 1.5)
                            Q = np.array([q + (e - q) * f for f in np.linspace(0, 1, 24)]); Q = Q[np.hypot(*(Q - T).T) > 0.45 * B]
                            if len(Q) and len(E_) and _segs_dist(Q, E_).min() < st.lw + 0.6: n += 1
                        return n
                    bc = (hit[0][o] + hit[0][2 + o]) / 2; pref = 1 if c_o >= bc else -1; best = None
                    for way in (pref, -pref):
                        c, gx = c0, g
                        for _ in range(len(avoid) + 1):
                            hx = [b2 for b2 in avoid if self._note_clash(gx["box"], b2)]
                            if not hx: break
                            b2 = max(hx, key=lambda b_: way * b_[2 + o] if way > 0 else -b_[o]); gb = gx["box"]
                            c += (b2[2 + o] + self.CAP_SEP * B - gb[o] + 0.01) if way > 0 else (b2[o] - self.CAP_SEP * B - gb[2 + o] - 0.01)
                            gx = note(c)
                        for k in range(3):                # at the nearest place clear of the notes, or a little further
                            gk = note(c + way * k * B)
                            if any(self._note_clash(gk["box"], b2) for b2 in avoid): continue
                            sc = (cost(gk["box"]), k)
                            if best is None or sc < best[0]: best = (sc, c + way * k * B, gk)
                    if best is not None: c0, g, moved = best[1], best[2], True
                texts.append(g)
            if moved:                                     # from the note's nearest point, straight to each target
                bx = g["box"]
                for t, T, e, v in plan:
                    q = np.array([min(max(T[0], bx[0]), bx[2]), min(max(T[1], bx[1]), bx[3])]); q = q + unit(T - q) * 1.5
                    arrow([q, tip_for(t, unit(q - T))[1]])
            else:
                for (t, T, e, v), q in zip(plan, tl): arrow([q, e])
        else:
            u = dirv(float(p.side)); T, gap = self._ptr_target(p.targets[0], u)
            ha = "left" if u[0] > 0.45 else "right" if u[0] < -0.45 else "center"
            va = "bottom" if u[1] > 0.45 else "top" if u[1] < -0.45 else "center"
            cv = bool(p.bend and p.text)                  # a curved callout: the note stands to one side, its near end
            if cv:                                        # short of the target, so the arrow can leave that end level
                sx = (1 if u[0] > 0 else -1) if abs(u[0]) > 0.05 else (1 if p.bend < 0 else -1)
                ha = "left" if sx > 0 else "right"
            E = np.array([[*q0, *q1] for q0, q1 in segs], float).reshape(-1, 4)
            labs = {tuple(g_["box"]) for m_ in p.mols() for a_ in m_.atoms for g_ in (a_._g or [])}
            def free(bx):                                                       # white between a note box and the ink;
                def lv(b2):                                                     # a label beside the note, on a line of
                    if tuple(b2) not in labs or max(b2[0] - bx[2], bx[0] - b2[2]) <= 0: return 0.0   # it, keeps twice
                    ov = min(bx[3], b2[3]) - max(bx[1], b2[1])                  # as much (OTMS  formation would read as
                    return self.TEXT_CLEAR * B / 14.4 if ov > 0.5 * (b2[3] - b2[1]) else 0.0   # one line)
                return min([box_gap(bx, b2) - lv(b2) for b2 in boxes] + [seg_box_gap(q[:2], q[2:], bx) - st.lw / 2 for q in E] + [99.0])
            g0 = self._rich_geo(p.text, 0.0, 0.0, st.tsize, ha, va, col) if p.text else None
            def at(k, da):                                                      # out along u, turned by da: the note
                ref = T + dirv(float(p.side) + da) * (gap + (p.length + 0.1 * k) * B)   # keeps TEXT_CLEAR from all
                if cv: ref[0] = max(ref[0], T[0] + 0.3 * B) if sx > 0 else min(ref[0], T[0] - 0.3 * B)   # ink (and is
                return ref                                                      # clear of earlier notes), at the
            ok = lambda ref: g0 is None or (free(tuple(np.add(g0["box"], [*ref, *ref]))) >= self.TEXT_CLEAR * B / 14.4
                                            and not clash(tuple(np.add(g0["box"], [*ref, *ref]))))
            cands = sorted((k + 2 * abs(da) / 15, abs(da), k, da) for k in range(25)   # nearest place, a turn of 15
                           for da in ((0,) if g0 is None else (0, -15, 15, -30, 30, -45, 45)))   # deg costing 0.2 BU out
            ref = next((r_ for _, _, k, da in cands for r_ in (at(k, da),) if ok(r_)), None)
            if ref is None:                                                     # no clear place: the freest one
                ref = max((at(k, da) for _, _, k, da in cands), key=lambda r_: free(tuple(np.add(g0["box"], [*r_, *r_]))) - 2.0 * clash(tuple(np.add(g0["box"], [*r_, *r_]))))
            g = self._rich_geo(p.text, ref[0], ref[1], st.tsize, ha, va, col) if p.text else None
            if p.text:
                texts.append(g); bx = g["box"]
                tail = np.array([min(max(T[0], bx[0]), bx[2]), min(max(T[1], bx[1]), bx[3])])
                tail = tail if norm(tail - T) > 0 else ref
                tail = tail + unit(T - tail) * 1.5
            else: tail = ref
            tip = tip_for(p.targets[0], unit(tail - T))[1]
            if p.bend and p.text:                         # a curved callout, as in teaching figures: it leaves the end of the
                bx = g["box"]; capH = self.F.cap * st.tsize   # note's line nearest the target, level, and sweeps round to it
                mids = sorted({round(r[2] + capH / 2, 3) for r in g["runs"] if r[0].strip()})
                yl = min(mids, key=lambda y: abs(y - T[1])) if mids else (bx[1] + bx[3]) / 2
                left = sx > 0                             # the end facing the target, heading towards it
                P0 = np.array([bx[0] - 1.5 if left else bx[2] + 1.5, yl]); t0 = np.array([-1.0 if left else 1.0, 0.0])
                D = norm(T - P0); t1 = unit(T - (P0 + t0 * 0.5 * D)); tp = tip_for(p.targets[0], -t1)[1]
                level = bezier([P0, P0 + t0 * 0.55 * D, tp - t1 * 0.45 * D, tp], 48)
                def room(P):                              # white between the curve and the ink it passes (its last
                    Q = [q for q in P if norm(q - T) > gap + 0.25 * B]          # stretch, into the target, aside)
                    if not Q: return 99.0
                    Q = np.array(Q); d = 99.0
                    for q0, q1 in segs:
                        ab = q1 - q0; t = np.clip(((Q - q0) @ ab) / max(ab @ ab, 1e-9), 0, 1)
                        d = min(d, float(np.hypot(*(q0 + t[:, None] * ab - Q).T).min()) - st.lw)
                    for b2 in boxes:
                        c = np.clip(Q, [b2[0], b2[1]], [b2[2], b2[3]]); d = min(d, float(np.hypot(*(Q - c).T).min()) - st.lw / 2)
                    return d
                plain = arc(tail, tip, p.bend)            # else from the note's nearest edge, an even arc, its tip set
                tq = tip_for(p.targets[0], unit(plain[-2] - plain[-1]))[1]        # for the way it comes in
                plain = arc(tail, tq, p.bend)
                best = level if room(level) >= 1.5 or room(level) >= room(plain) else plain
                cur = [np.vstack([c._pts, c._head]) for c in self.curlies
                       if getattr(c, "_pts", None) is not None and getattr(c, "_head", None) is not None]
                def curl_room(P):                         # white between the whole curve, tip included, and the curly
                    P = np.asarray(P, float); d = 99.0    # arrows (two heads at one atom must not run together)
                    for Cp in cur: d = min(d, float(_segs_dist(P, np.hstack([Cp[:-1], Cp[1:]])).min()) - st.lw)
                    return d
                tg = p.targets[0]; ats = [tg] if isinstance(tg, Atom) else []      # the target's own marks: its head
                mk = [bx for a_ in ats for k_ in ("_chg", "_rad", "_pc") for bx in [self._mark_box(a_, k_)] if bx]   # keeps
                mk += [(q[0] - st.lp_r, q[1] - st.lp_r, q[0] + st.lp_r, q[1] + st.lp_r)                        # off a
                       for a_ in ats for _, _c, d1, d2 in getattr(a_, "_lp", []) for q in (d1, d2)]           # charge too
                def tip_room(P):
                    if not mk: return 99.0
                    P = np.asarray(P, float); Q = P[np.hypot(*(P - P[-1]).T) <= 1.2 * st.head_len * hs]
                    return min(box_dist(q, bx) for q in Q for bx in mk) - st.head_w * hs / 2
                if (cur and curl_room(best) < 2.5) or tip_room(best) < 1.0:   # in from another side: the nearest turn
                    def level_at(r):                                          # that clears them
                        t1r = dirv(ang(t1) + r); tpr = tip_for(p.targets[0], -t1r)[1]
                        return bezier([P0, P0 + t0 * 0.55 * D, tpr - t1r * 0.45 * D, tpr], 48)
                    opts = [(0, best)] + [(abs(r), level_at(r)) for r in (10, -10, 20, -20, 35, -35, 50, -50, 75, -75)] + [(0, plain)]
                    def worst(P): return min((curl_room(P) - 2.5) if cur else 9.0, tip_room(P) - 1.0, 9.0)   # both kept,
                    best = max(opts, key=lambda o: (worst(o[1]) >= 0, room(o[1]) >= 1.5, -o[0] if worst(o[1]) >= 0   # else
                                                    else worst(o[1])))[1]                                   # the least bad
                arrow(best)
            elif p.bend: arrow(arc(tail, tip, p.bend))     # no note: an even arc
            else: arrow([tail, tip])
        pts = [q for pr in prims for q in (pr[1] if pr[0] in ("line", "poly") else [])]
        for t in texts: pts += [np.array(t["box"][:2]), np.array(t["box"][2:])]
        P = np.array(pts, float); return {"prims": prims, "texts": texts, "box": (*P.min(0), *P.max(0))}
    def _dipole_prims(self, ex):
        """The dipole arrow's shaft, head and crossbar (S.dipole): 0.8 of the bond long, 0.45 BU off it (off the outer line
        of a triple bond, or of a double bond whose second line is on that side)."""
        st = self.st; _, a, b, col, side = ex; A, B = self.P(a), self.P(b); u = unit(B - A); n = perp(u); L = norm(B - A)
        if side in ("left", "right"): sg = 1 if side == "left" else -1
        else:                                          # the side whose midpoint stands further from the other atoms
            pts = np.array([self.P(x) for x in a.mol.atoms if x is not a and x is not b and not x.hidden] or [[1e6, 1e6]])
            sg = max((1, -1), key=lambda k: float(np.hypot(*(pts - ((A + B) / 2 + n * k * 0.45 * st.bond)).T).min()))
        bd = a.mol.find(a, b); far = 0.0                # a triple bond's outer line, or a double's second line on this
        if bd is not None and bd.style in ("plain", "bold") and (bd.order == 3 or bd.order == 2 and   # side: 0.45 BU from it
                                                                 self._dside(bd) * (1 if bd.a is a else -1) == sg):
            far = st.dbl
        o = n * sg * (0.45 * st.bond + far); tail, tip = A + u * 0.1 * L + o, A + u * 0.9 * L + o; col = col or st.ink
        hd = self._head(tip, u, 0.5); hd = (hd[0], hd[1], col)
        c = tail + u * 0.16 * L; h = 0.11 * st.bond
        return [("line", [tail, tip - u * 0.5 * st.head_len * 0.5], st.lw, col, None, "butt"), hd,
                ("line", [c - n * h, c + n * h], st.lw, col, None, "butt")]
    def _wiggle_prims(self, ex):
        """The wiggle's line (S.wiggle): a sine wave (or a dashed line) square to the bond through the point at
        fraction at from a to b, 1.5 waves across a bond's middle, 2 at an end."""
        st = self.st; _, a, b, at, col, dashed, length = ex; A, B = self.P(a), self.P(b)
        u = unit(B - A); n = perp(u); end = at >= 0.99 or at <= 0.01
        Lh = 0.5 * (length if length is not None else (0.5 if end else 0.75)) * st.bond
        p = A + (B - A) * at; col = col or st.ink
        bd = a.mol.find(a, b); vis = getattr(bd, "_vis", None) if bd is not None else None
        if vis is not None and not end:                  # across the bond's drawn part (between its labels' edges)
            p0, p1 = (vis[0], vis[1]) if bd.a is a else (vis[1], vis[0]); p = np.asarray(p0) + (np.asarray(p1) - np.asarray(p0)) * at
        if dashed:
            return [("line", [p - n * Lh, p + n * Lh], st.lw, col, (3.0 * st.lw, 2.0 * st.lw), "butt")]
        t = np.linspace(-Lh, Lh, 80); waves = 2.0 if end else 1.5; amp = 0.075 * st.bond
        P = p + np.outer(t, n) + np.outer(amp * np.sin(2 * math.pi * waves * (t + Lh) / (2 * Lh)), u)
        return [("line", list(P), st.lw, col, None, "round")]
    def _ptr_room_side(self, p, T, eo):
        """+1 or -1 along eo: the side of point T with more room (its nearest atom further away)."""
        A = np.array([self.P(a) for m in p.mols() for a in m.atoms]); best = (-1.0, 1)
        for so in (1, -1):
            q = T + eo * so * 0.8 * self.st.bond; d = float(np.hypot(*(A - q).T).min()) if len(A) else 99.0
            if d > best[0] + 1e-6: best = (d, so)
        return best[1]
    def _orbital_label(self, ex):
        """Rich-text geometry of an orbital's name (S.orbital label=): just past the tip of its lobe along angle (the
        sphere's edge for s), on the side the lobe points to."""
        if len(ex) < 9 or not ex[8]: return None
        st = self.st; a, kind, angle, size = ex[1], ex[2], ex[3], ex[6]; A = self.P(a); u = dirv(angle)
        lab = a.drawn and not a.hidden and a._g
        off = self._lobe_tip(a, u, A, size) if (lab and kind != "s") else 0.0
        reach = self._s_sphere(ex)[0] if kind == "s" else off + self.LOBE_L * st.bond * size
        q = A + u * (reach + 0.5 * st.size)
        ha = "left" if u[0] > 0.3 else "right" if u[0] < -0.3 else "center"
        va = "bottom" if u[1] > 0.3 else "top" if u[1] < -0.3 else "center"
        col = ex[7] if len(ex) > 7 else None; T = A + u * reach; need = 0.5 * st.size
        g = self._rich_geo(ex[8], q[0], q[1], st.tsize, ha, va, col)
        for _ in range(3):                                 # its ink (a subscript's descent too) 5 pt clear of the tip
            ext = [self.F.path(t, x, y, sz, i, bd).get_extents() for t, x, y, sz, i, bd in g["runs"] if t.strip() and not self.F.missing(t)]
            if not ext: break
            x0, y0 = min(e.x0 for e in ext), min(e.y0 for e in ext); x1, y1 = max(e.x1 for e in ext), max(e.y1 for e in ext)
            gap = math.hypot(max(x0 - T[0], 0.0, T[0] - x1), max(y0 - T[1], 0.0, T[1] - y1))
            if gap >= need - 0.05: break
            q = q + u * (need - gap + 0.1); g = self._rich_geo(ex[8], q[0], q[1], st.tsize, ha, va, col)
        return g
    def _lobe_form(self, a, t):
        """(q, tip, cap) of the lobe along t on atom a: the full teardrop, slimmer where a bond of the atom leaves
        within 50 deg of its axis (a DMSO sulfur's p orbital between its methyls), so the two never run side by side."""
        d = min([abs(adiff(ang(self.P(n) - self.P(a)), t)) for n in a.mol.nbrs(a)] + [90.0])
        if d >= 50: return self.LOBE_Q, self.LOBE_TIP, self.LOBE_CAP
        tip = max(10.0, min(self.LOBE_TIP, d - 14)); return max(0.4, self.LOBE_Q - 0.009 * (50 - d)), tip, min(self.LOBE_CAP, tip - 4)
    def _lobe_half(self, L, q=None, soft=True, form=None):
        """Upper half of a lobe's outline (pt; x along its axis from the tip, y across), tip to far end: a cubic from the
        tip, leaving it LOBE_TIP deg off the axis, into a round far end q as wide as the lobe is long, met LOBE_CAP deg off
        the axis (soft=False: straight sides, tangent to the end; form: (q, tip, cap) from _lobe_form)."""
        if form is not None: q = form[0]
        q = self.LOBE_Q if q is None else q; R = q * L / 2; xc = L - R
        tip, cap = (form[1:] if form is not None else (self.LOBE_TIP, self.LOBE_CAP)) if soft else (math.degrees(math.asin(R / xc)),) * 2
        b = math.radians(cap); J = np.array([xc - R * math.sin(b), R * math.cos(b)])
        k = 0.36 * norm(J); P0, P3 = np.zeros(2), J
        P1, P2 = k * dirv(tip), J - k * np.array([math.cos(b), math.sin(b)])
        t = np.linspace(0.0, 1.0, 24, endpoint=False)[:, None]
        side = (1 - t) ** 3 * P0 + 3 * (1 - t) ** 2 * t * P1 + 3 * (1 - t) * t ** 2 * P2 + t ** 3 * P3
        ph = np.linspace(math.pi / 2 + b, 0.0, 36)
        return np.vstack([side, np.column_stack([xc + R * np.cos(ph), R * np.sin(ph)])])
    def _lobe_tip(self, a, u, A=None, size=1.0):
        """How far along u from atom a its lobe's tip sits (pt): at the nucleus of a bare vertex; on a labelled atom
        behind the letter, so the lobe shows from a bond's margin off the ink on, LOBE_OPEN line widths across there."""
        if not (a.drawn and not a.hidden and a._g): return 0.0
        A = self.P(a) if A is None else A; fm = self._lobe_form(a, ang(u)); H = self._lobe_half(self.LOBE_L * self.st.bond * size, form=fm)
        w = (self.LOBE_OPEN if fm[0] >= self.LOBE_Q else 1.5) * self.st.lw          # (a slim lobe beside a bond: just open)
        d = float(np.interp(w / 2, H[:24, 1], H[:24, 0]))
        return self._exit_hull(a, u, A, self.LOBE_GAP, whole=True) - d
    def _orbital_prims(self, ex):
        st = self.st; _, a, kind, angle, shade, ne, size = ex[:7]; col = (ex[7] if len(ex) > 7 else None) or st.ink
        A = self.P(a); out = []; L = self.LOBE_L * st.bond * size
        grey = "#B8B8B8" if col == st.ink else _mix(col, 0.38)
        lab = a.drawn and not a.hidden and a._g
        def lobe(t, k=1.0, q=None):                        # one lobe along t (a small back lobe has straight sides); a
            u = dirv(t); v = perp(u)                                                         # labelled atom's lobe
            H = self._lobe_half(k * L, q, k == 1.0, self._lobe_form(a, t) if k == 1.0 else None)
            o = self._lobe_tip(a, u, A, size) if lab else 0.0   # comes out from behind its letter, its tip hidden: cut there,
            full = None                                    # the outline left open (no pinch of two strokes reads as a dot)
            if lab:                                        # and its fill running on behind the letter, up to its ink
                c = self._exit_hull(a, u, A, self.LOBE_GAP, whole=True) - o
                F = H if o >= 0 else np.vstack([[-o, float(np.interp(-o, H[:, 0], H[:, 1]))], H[H[:, 0] > -o + 1e-6]])
                F = np.column_stack([F[:, 0], np.where(F[:, 0] < c - st.lw / 2, np.maximum(F[:, 1] - st.lw / 2, 0.0), F[:, 1])])
                full = np.vstack([F, (F * [1, -1])[::-1][1:]]); full = A + u * o + full[:, :1] * u + full[:, 1:] * v   # (from the
                # nucleus on, as wide as the inside of the outline where that has stopped short of the letter)
                y0 = float(np.interp(c, H[:, 0], H[:, 1])); H = np.vstack([[c, y0], H[H[:, 0] > c + 1e-6]])
            loc = np.vstack([H, (H * [1, -1])[::-1][1:]])
            return A + u * o + loc[:, :1] * u + loc[:, 1:] * v, full
        if kind == "s":                                    # a sphere, shaded for phase "up" and white for "down" (s + s in
            R, c0, v = self._s_sphere(ex)                  # and out of phase look different), its nucleus a dot on a bare
            P = A + R * np.array([dirv(t) for t in np.arange(0.0, 360.0, 5.0)])   # atom (not a bond's dash read as a minus)
            out.append(("orb", P, grey if shade == "up" else "white", col))
            if not lab: out.append(("dot", A, 1.2 * st.lp_r, st.ink, "top"))
        else:                                              # a hybrid lobe has its small back lobe, of the other phase
            back = [] if lab or any(abs(adiff(ang(self.P(n) - A), angle + 180)) < 40 for n in a.mol.nbrs(a)) else \
                   [(angle + 180, shade == "down", 0.36, 0.8)]   # (on a bond it reads as a stray mark, and off a label's
                                                                  # edge it floats free: only a bare vertex shows it)
            lobes = [(angle, shade == "up", 1.0, None)] + ([(angle + 180, shade == "down", 1.0, None)] if kind == "p" else back)
            for t, filled, k, q in lobes:
                P, full = lobe(t, k, q)
                hulls = [h for x in a._g for h in x["hulls"]] if lab else None
                out.append(("orb", P, grey if filled else "white", col) + (("open", full, hulls) if lab else ()))
        re_ = 0.8 * st.lp_r
        if kind != "s": c0, v = self._lobe_pair(A, dirv(angle), self._lobe_tip(a, dirv(angle), A, size), size, re_, self._lobe_form(a, angle))
        for k in range(ne):                                # (an orbital's electrons: a little smaller than a lone pair's, so
            out.append(("dot", c0 + (0 if ne == 1 else (2 * k - 1)) * v, re_, st.ink))   # two sit apart)
        return out
    def _lobe_pair(self, A, u, off, size, r=None, form=None):
        """Where a lobe's electron pair sits: its centre in the full part of the lobe (0.68 along from its tip, off along
        u) and the half-spacing vector: dots of radius r, as far apart as an atom's lone pair allows but 0.6 pt of white
        inside the outline."""
        st = self.st; L = self.LOBE_L * st.bond * size; f = 0.68; r = st.lp_r if r is None else r
        H = self._lobe_half(L, form=form); half = float(np.interp(f * L, H[:, 0], H[:, 1]))   # its half-width there
        h = max(r + 0.3, min(st.lp_sep / 2, half - st.lw / 2 - r - 0.6))
        return A + u * (off + f * L), perp(u) * h
    def _s_sphere(self, ex):
        """An s orbital's radius (pt) and where its electrons sit (centre, half-spacing vector): inside the sphere along
        angle, beside a bare atom's nucleus, or just past the element's own letters (the O of OH, not its H), the sphere
        growing to hold them there."""
        st = self.st; a, angle, ne, size = ex[1], ex[3], ex[5], ex[6]; A = self.P(a); u = dirv(angle)
        R = 0.42 * st.bond * size; r = 0.8 * st.lp_r; v = perp(u) * (min(st.lp_sep / 2, 0.35 * R) if ne == 2 else 0.0)
        if not (ne and a.drawn and not a.hidden and a._g): return R, A + u * 0.5 * R, v
        one = SimpleNamespace(_g=a._g[:1])                                  # (its anchor unit alone: the O of OH, Cl, O⁻; as far off
        c0 = A + u * (max(self._exit_hull(one, u, A + s * v, st.lp_gap, whole=True) for s in (1, -1)) + r)   # as a lone pair;
        return max(R, norm(c0 + v - A) + r + 1.0 + st.lw / 2), c0, v                    # 1 pt inside)
    def _highlight(self, g, col):
        """A fill behind a block of text (pt): its ink with 1.5 pt to spare across and 1 pt up and down."""
        ext = [self.F.path(t, x, y, sz, i, bd).get_extents() for t, x, y, sz, i, bd in g["runs"] if t.strip() and not self.F.missing(t)]
        b = (min(e.x0 for e in ext), min(e.y0 for e in ext), max(e.x1 for e in ext), max(e.y1 for e in ext)) if ext else g["box"]
        x0, y0, x1, y1 = b[0] - 1.5, b[1] - 1.0, b[2] + 1.5, b[3] + 1.0
        return ("poly", [np.array([x0, y0]), np.array([x1, y0]), np.array([x1, y1]), np.array([x0, y1])], col)
    def _frame_prims(self, ex, texts):
        """A frame's rectangle (pt) round its items, or an empty box; its label in the top left corner."""
        st = self.st; B = st.bond; _, its, pad, label, size, at = ex
        if its:                                           # (their captions as drawn, one under several of them too)
            fr = self.__dict__.setdefault("_framing", set()); fr.add(id(ex))
            try: x0, y0, x1, y1 = self._span_box([Group(i) if isinstance(i, Mol) else i for i in its if not isinstance(i, str)])
            finally: fr.discard(id(ex))
            x0, y0, x1, y1 = x0 - pad * B, y0 - pad * B, x1 + pad * B, y1 + pad * B
            if label: y1 += 1.2 * st.tsize                 # (room for its label above what it frames)
        else:
            cx, cy = at[0] * B, at[1] * B; w, h = size[0] * B, size[1] * B; x0, y0, x1, y1 = cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2
        C = [np.array(q) for q in ((x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0), (x1, y0))]   # round once more: every
        if label:                                                                                    # corner mitred
            g = self._rich_geo(f"<b>{label}</b>", x0 + 0.25 * B, y1 - 0.2 * B, st.tsize, "left", "top"); texts.append({"runs": g["runs"], "color": st.ink, "box": g["box"]})
        return [("line", C, st.lw, st.ink, None, "butt")]
    def _brackets(self, ex, texts):
        g = self._bracket_geo(ex); texts += g["texts"]; return g["prims"]
    def _bracket_geo(self, ex, boxes=None):
        """Brackets round ex's structures (pt): {'prims', 'texts', 'box'}; the box holds the charge (upper right) and the
        count (a subscript, lower right) set beside them. boxes: structure boxes already measured, by id."""
        st = self.st; p = ex[3] * st.bond; boxes = boxes or {}
        bs = np.array([boxes[id(m)] if id(m) in boxes else self._mol_box(m, curlies=False) for m in ex[1]])
        x0, y0, x1, y1 = bs[:, 0].min() - p, bs[:, 1].min() - p, bs[:, 2].max() + p, bs[:, 3].max() + p; t = 0.18 * st.bond
        out = [("line", [np.array([x0 + t, y0]), np.array([x0, y0]), np.array([x0, y1]), np.array([x0 + t, y1])], st.lw, st.ink, None, "butt"),
               ("line", [np.array([x1 - t, y0]), np.array([x1, y0]), np.array([x1, y1]), np.array([x1 - t, y1])], st.lw, st.ink, None, "butt")]
        texts = []; h = st.lw / 2; box = [x0 - h, y0 - h, x1 + h, y1 + h]
        if ex[2] == "‡":                                   # the double dagger drawn as strokes, a stem and two bars, at the
            H = 0.78 * 0.85 * st.size; W = 0.55 * H; w = self.DAGGER_W * st.lw   # weight of the lettering (a font's ‡ is ornamental)
            cx = x1 + 0.08 * st.bond + W / 2; top = y1 + H / 2
            out += [("line", [np.array([cx, top]), np.array([cx, top - H])], w, st.ink, None, "butt")]
            out += [("line", [np.array([cx - W / 2, top - f * H]), np.array([cx + W / 2, top - f * H])], w, st.ink, None, "butt") for f in (0.26, 0.64)]
            box = [box[0], box[1], max(box[2], cx + W / 2 + w / 2), max(box[3], top)]
        elif ex[2]: texts.append(self._rich_geo(ex[2], x1 + 0.08 * st.bond, y1, 0.85 * st.size, "left", "center"))
        if len(ex) > 4 and ex[4] is not None:              # a count: a subscript beside the lower end (dimer ₂, polymer ₙ)
            texts.append(self._rich_geo(str(ex[4]), x1 + 0.08 * st.bond, y0, 0.85 * st.size, "left", "center"))
        for g in texts:
            b = g["box"]; box = [min(box[0], b[0]), min(box[1], b[1]), max(box[2], b[2]), max(box[3], b[3])]
        return {"prims": out, "texts": [{"runs": g["runs"], "color": st.ink, "box": g["box"]} for g in texts], "box": tuple(box)}
    def _arrow_branch_sides(self, it):
        """A reaction arrow's branches by side: {'above': [...], 'below': [...]}; a branch without side= goes where the
        arrow's own text leaves room (above, unless only the space below is free)."""
        busy_a = bool(self._parts(it.above)) or it.step is not None; busy_b = bool(self._parts(it.below))
        out = {}
        for b in it.branches: out.setdefault(b[3] or ("below" if busy_a and not busy_b else "above"), []).append(b)
        return out
    def _arrow_junctions(self, it, L, blocks):
        """Where the branches of a horizontal reaction arrow of shaft length L (pt) join it, and whether they fit: ({side:
        [(distance along the shaft from its tail, offset from its centre line)]}, in _arrow_branch_sides order; ok).
        blocks: {side: (half-width, far edge from the centre line)} of what the arrow carries there, centred on it. On a
        side the reagents ('in') come before the by-products ('out'): both kinds start from the ends, one kind alone is
        centred (at= to choose), and the labels of a kind stand side by side CAP_SEP apart. Reagents join before what the
        arrow carries on their side and by-products leave after it (labels level with it CAP_SEP from it). A branch joins
        the line of its side (one half of an equilibrium arrow), a reagent clear of a head at that line's start; where that
        line is short and they don't fit on it, the other line past its end (on ->> a reagent joins the first arrow and a
        by-product leaves the second). Junctions stay on the line they join even when ok is False."""
        st = self.st; B = st.bond; hl = st.head_len; cs = self.CAP_SEP * B; k = it.kind; out, ok = {}, True
        yoff = {"<=>": 0.115, "<=>>": 0.115, "<<=>": 0.115, "=>": 0.11, "<=": 0.11, "->>": 0.3}.get(k, 0.0) * B
        wc = it.__dict__.setdefault("_bw", {})          # (label widths, measured once while _item_geo fits the arrow)
        wd = lambda lab: wc[id(lab)] if id(lab) in wc else wc.setdefault(id(lab), (lambda b: b[2] - b[0])(
            self._reagent_ext(lab)[1] if isinstance(lab, Mol) else self._rich_geo(lab, 0, 0, st.tsize)["box"]))
        def lines(sd, kind):                            # the lines a branch may join, its side's own first: (start, end,
            own = ((0.0, 0.58 * L) if sd == "above" else (0.42 * L, L)) + (False, yoff, None) if k == "->>" else \
                (0.25 * L, 0.75 * L, k == "<=>>", yoff, None) if (k, sd) in (("<=>>", "below"), ("<<=>", "above")) else \
                (0.0, L, k == "<->" or (k in ("<=>", "<<=>") and sd == "below"), yoff, None)   # a head at its start, offset,
            if k == "->>" and (sd == "above") != (kind == "in"):   # an edge it must stay past); then, when its side's line
                return [own, ((0.42 * L, L) if kind == "out" else (0.0, 0.58 * L)) + (False, -yoff, 0.58 * L if kind == "out" else 0.42 * L)]
            if (k, sd) in (("<=>>", "below"), ("<<=>", "above")):  # is short, the other line beyond it: on ->> a reagent
                return [own, (0.0, L, k == "<<=>", -yoff, 0.25 * L if kind == "in" else 0.75 * L)]   # joins the first arrow and a
            return [own]                                           # by-product leaves the second; beside an equilibrium's
        for sd, bs in self._arrow_branch_sides(it).items():
            Lr = [b[4] * B for b in bs]; w = [wd(b[0]) for b in bs]; h, far = blocks.get(sd, (None, 0.0)); u = [0.0] * len(bs); A = {}
            yo = [yoff] * len(bs); both = len({b[1] for b in bs}) == 2
            for kind, sg in (("in", -1), ("out", 1)):
              g = [n for n, b in enumerate(bs) if b[1] == kind]; o = [0.0]
              if not g: continue
              for a, b in zip(g, g[1:]): o.append(o[-1] + max(0.3 * B, (w[a] + w[b]) / 2 + cs - sg * 0.9 * (Lr[b] - Lr[a])))
              for ua, ub, hs, yk, xp in lines(sd, kind):
                lvl = {n: h is not None and yk + Lr[n] + 0.25 * B < far + 0.1 * B for n in g}   # label level with them
                if kind == "in":                           # its end within the line, past a head at its start; joining
                    lo = max(ua + (hl if hs else 0.0) + 0.9 * Lr[n] + 0.15 * B - o[j] for j, n in enumerate(g))   # before the
                    hi = min(min(ub - hl - 0.2 * B, L / 2 - h if h is not None else 1e18,                         # head
                                 xp - 0.2 * B if xp is not None else 1e18,
                                 L / 2 - h - cs - w[n] / 2 + 0.9 * Lr[n] if lvl[n] else 1e18) - o[j] for j, n in enumerate(g))
                else:                                      # leaving after a head at the line's start and before the head
                    hb = 0.1 * B if k in ("<=>", "<=>>", "<<=>") and yk > 0 and sd == "above" else 0.0   # (a half head's taller barb)
                    hi = min(ub - hl - hb - 0.55 * Lr[n] - 0.2 * B - o[j] for j, n in enumerate(g))
                    lo = max(max(ua + (hl if hs else 0.0) + 0.3 * B, L / 2 + h if h is not None else -1e18,
                                 xp + 0.2 * B if xp is not None else -1e18,
                                 L / 2 + h + cs + w[n] / 2 - 0.9 * Lr[n] if lvl[n] else -1e18) - o[j] for j, n in enumerate(g))
                ats = [bs[n][2] * L - o[j] for j, n in enumerate(g) if bs[n][2] is not None]
                pref = ats[0] if ats else (lo if kind == "in" else hi) if both else (ua + ub) / 2 - o[-1] / 2
                a = min(max(pref, lo), hi) if kind == "in" else max(min(pref, hi), lo)
                for j, n in enumerate(g): u[n] = min(max(a + o[j], ua), ub); yo[n] = yk   # (on its line even when they don't fit)
                if lo <= hi + 1e-6: break
              else: ok = False
              A[kind] = g
            if both:                                       # the last reagent's label clear of the first by-product's
                i_, o_ = A["in"][-1], A["out"][0]
                ok = ok and u[o_] - u[i_] >= 0.3 * B - 1e-6 and \
                    u[o_] + 0.9 * Lr[o_] - (u[i_] - 0.9 * Lr[i_]) >= (w[i_] + w[o_]) / 2 + cs - 1e-6
            out[sd] = [(v, yo[n]) for n, v in enumerate(u)]
        return out, ok
    def _curve_arrow(self, pts, scale=1.0, log=True):
        """Shaft and head of a curved black arrow drawn along the polyline pts (tail -> tip). The shaft is cut where its
        chord to the tip equals the head's notch depth, then runs straight along that chord a little way into the head
        (as straight arrows do), so nothing of it shows past the head; the head's axis is that chord, so the head sits
        symmetrically on the curve."""
        st = self.st; h = st.head_len * scale; k = st.head_notch; P = np.asarray(pts, float); tip = P[-1]
        dist = np.hypot(*(P - tip).T); far = np.flatnonzero(dist >= k * h)
        if not len(far):                                        # too short to curve: a straight arrow
            d = unit(tip - P[0]); shaft = [P[0], tip - d * 0.8 * h]
        else:
            j = int(far[-1]); a, b = P[j], P[min(j + 1, len(P) - 1)]; lo, hi = 0.0, 1.0
            for _ in range(40):                                 # chord |a + t(b - a) - tip| = k h, t in [0, 1]
                mid = (lo + hi) / 2
                if norm(a + (b - a) * mid - tip) >= k * h: lo = mid
                else: hi = mid
            cut = a + (b - a) * lo; d = unit(tip - cut)
            shaft = list(P[:j + 1]) + [cut, tip - d * 0.8 * h]
        if log: self._arrow_log.append({"shaft": np.array(shaft), "tip": tip, "d": d, "h": h, "w": st.head_w * scale, "k": k,
                                        "lw": st.lw, "curved": len(far) > 0, "half": 0})
        return [("line", shaft, st.lw, st.ink, None, "butt"), self._head(tip, d, scale)]
    def _cycle_prims(self, cy, texts, place=False):
        """Arcs, branches, step names and feeds of a cycle (pt). place=True (before a build) moves structures given as
        branch or feed labels to where they belong."""
        st = self.st; C = cy["c"] * st.bond; R = cy["r"] * st.bond; sgn = -1 if cy["cw"] else 1; out = []
        boxes = [self._ibox(it) for it, a in cy["its"]]; angs = [a for it, a in cy["its"]]; g = cy["gap"] * st.bond
        hulls = []                                    # a structure station's outline: the convex hull of its letters and
        for it, a in cy["its"]:                       # bond ends, so an arc runs on to within the gap of what is drawn
            ms = it.mols if isinstance(it, Group) else [it] if isinstance(it, Mol) else []   # (not of its box's empty
            P = [q for m in ms for at in m.atoms for x in (at._g or []) for q in ((x["box"][0], x["box"][1]),   # corners)
                 (x["box"][2], x["box"][1]), (x["box"][2], x["box"][3]), (x["box"][0], x["box"][3]))]          # but not
            P += [tuple(self.P(at)) for m in ms for at in m.atoms if not at.hidden and not at.drawn]          # into the
            ids = {id(m) for m in ms}; own = [c for c in self.curlies if self._owners(c) and self._owners(c) <= ids]   # gaps;
            caps = [cp for cp in self.captions if ms and all(id(m) in ids for m in self._cmem(cp))]   # its marks, captions (as
            G = self._caps_geo(caps, self._sbox, lambda cp: [np.vstack([c._pts, c._head]) for c in own if {id(m) for m in   # drawn),
                                                              self._cmem(cp)} & self._owners(c)], align=True) if caps else {}  # brackets,
            for b in [self._mark_box(at, k) for m in ms for at in m.atoms for k in ("_chg", "_rad", "_pc", "_num", "_site", "_amb")] + \
                    [G[id(cp)]["box"] for cp in caps] + self._own_brackets(ms) + [self._ptr_geo(p)["box"] for p in self.pointers
                                                                                  if ms and p.mols() and all(id(m) in ids for m in p.mols())]:
                if b: P += [(b[0], b[1]), (b[2], b[1]), (b[2], b[3]), (b[0], b[3])]   # pointers, curly arrows and lone pairs too
            P += [tuple(q) for c in own for q in np.vstack([c._pts, c._head])]
            P += [tuple(d + (s * st.lp_r, t * st.lp_r)) for m in ms for at in m.atoms for _, _, d1, d2 in at._lp for d in (d1, d2)
                  for s, t in ((-1, -1), (1, 1))]
            hulls.append(_hull(np.array(P, float)) if len(P) >= 3 else None)
        def outside(t, k):
            p = C + dirv(t) * R
            if hulls[k] is None or len(hulls[k]) < 3: return box_dist(p, boxes[k]) > g
            return _hull_dist(p, hulls[k]) > g
        arcs, heads = [], []
        for i in range(len(angs)):
            j = (i + 1) % len(angs); a0, a1 = angs[i], angs[j]
            span = (a1 - a0) * sgn % 360 or 360; t0 = 0.0
            while t0 < span and not outside(a0 + sgn * t0, i): t0 += 0.5
            t1 = span
            while t1 > t0 and not outside(a0 + sgn * t1, j): t1 -= 0.5
            ts = np.linspace(a0 + sgn * t0, a0 + sgn * t1, 80); pts = C + np.array([dirv(t) for t in ts]) * R
            ar = self._curve_arrow(pts); out += ar
            arcs.append(ts); heads.append(np.asarray(ar[1][1], float))
        def geom(i, kind, side):
            """Shape, label and clearance helpers for a branch on arc i."""
            ts = arcs[i]; Hh = _hull(heads[i])                # the arc's own head: a branch keeps 2.5 pt clear of it
            def shape(at, L):
                t = ts[int(min(max(at, 0.0), 1.0) * (len(ts) - 1))]; P0 = C + dirv(t) * R
                T = unit(perp(dirv(t)) * sgn); r = dirv(t) * (1 if side == "out" else -1)
                end = P0 + r * L + (T if kind == "out" else -T) * 0.9 * L
                if kind == "in": pts = bezier([end, end - r * 0.55 * L, P0 - T * 0.55 * L, P0], 60)
                else: pts = bezier([P0, P0 + T * 0.55 * L, end - r * 0.55 * L, end], 60)   # the mirror of an incoming branch
                return P0, r, end, pts
            def clear_of_head(pts):                  # all points at once (as _hull_dist, vectorised)
                P = np.asarray(pts, float); e = np.roll(Hh, -1, axis=0) - Hh; w = P[:, None, :] - Hh[None]
                ins = (e[None, :, 0] * w[..., 1] - e[None, :, 1] * w[..., 0] >= 0).all(1)
                t = np.clip((w * e[None]).sum(2) / np.maximum((e * e).sum(1), 1e-12), 0, 1)
                d = np.hypot(*(Hh[None] + t[..., None] * e[None] - P[:, None]).transpose(2, 0, 1)).min(1)
                return not ins.any() and d.min() >= st.lw / 2 + 2.5
            return ts, shape, clear_of_head
        mb = {}
        def lab_geo(label, end, r):
            ha = "left" if r[0] > 0.3 else "right" if r[0] < -0.3 else "center"
            va = "bottom" if r[1] > 0.3 else "top" if r[1] < -0.3 else "center"
            q = end + r * 0.25 * st.bond
            if isinstance(label, Mol):                       # a structure: its box set where a text block would go
                if id(label) not in mb: mb[id(label)] = self._reagent_ext(label)[1]   # (its captions hang under it)
                b0 = mb[id(label)]; w, h = b0[2] - b0[0], b0[3] - b0[1]
                x0 = {"left": q[0], "right": q[0] - w, "center": q[0] - w / 2}[ha]; y0 = {"bottom": q[1], "top": q[1] - h, "center": q[1] - h / 2}[va]
                bx = (x0, y0, x0 + w, y0 + h); return {"runs": [], "box": bx, "mol": (label, x0 - b0[0], y0 - b0[1])}, bx
            if va == "top": q = q - (0, self._ink_shift(label, "below", st.tsize))      # a superscript leading the label
            elif va == "bottom": q = q + (0, self._ink_shift(label, "above", st.tsize))  # keeps the line's distance
            g2 = self._rich_geo(label, q[0], q[1], st.tsize, ha, va); return g2, g2["box"]
        def put(g2):                                          # a structure label moves to its place (before a build)
            if "mol" in g2 and place:
                m, dx, dy = g2["mol"]
                if abs(dx) > 1e-9 or abs(dy) > 1e-9: m.move(dx / st.bond, dy / st.bond); mb[id(m)] = g2["box"]
            elif g2["runs"]: texts.append({"runs": g2["runs"], "color": st.ink, "box": g2["box"]})
        def sep(gb, b): return max(gb[0] - b[2], b[0] - gb[2], gb[1] - b[3], b[1] - gb[3])
        brs = []                                              # where each branch joins: reagents in before by-products out
        for n_br, (i, label, kind, at, reach, side) in enumerate(cy["branches"]):
            auto = at is None
            if auto:
                same = [b for b in cy["branches"] if b[0] == i and b[3] is None and b[5] == side]
                ins = [b for b in same if b[2] == "in"]; outs = [b for b in same if b[2] == "out"]
                grp = ins if kind == "in" else outs; k = next(j for j, b in enumerate(grp) if b is cy["branches"][n_br])
                if not (ins and outs) and len(grp) == 1: at = 0.5
                elif kind == "in": at = 0.3 if len(grp) == 1 else 0.2 + 0.25 * k / (len(grp) - 1)
                else: at = 0.7 if len(grp) == 1 else 0.55 + 0.25 * k / (len(grp) - 1)
            ts = arcs[i]; Larc = abs(math.radians(ts[-1] - ts[0])) * R
            at = min(max(at, min(0.45, 0.35 * st.bond / Larc)), max(0.55, 1.0 - (1.6 * st.head_len + 0.35 * st.bond) / Larc))
            brs.append([i, label, kind, at, reach, side, auto])
        need = {}                                             # one reach for every branch on an arc: the longest any label needs
        for i, label, kind, at, reach, side, auto in brs:
            ts, shape, coh = geom(i, kind, side); L = reach * st.bond
            for _ in range(60):
                P0, r, end, pts = shape(at, L); g2, gb = lab_geo(label, end, r)
                if all(sep(gb, b) > 0.3 * st.bond for b in boxes): break
                L += 0.2 * st.bond
            need[(i, side)] = max(need.get((i, side), 0.0), L)
        for b in brs:                                         # a by-product leaving late starts earlier, clear of the arc's head,
            i, label, kind, at, reach, side, auto = b        # and an automatic reagent on the same arc mirrors it
            if kind != "out": continue
            ts, shape, coh = geom(i, kind, side); a2 = at
            while not coh(shape(a2, need[(i, side)])[3]) and a2 > 0.35: a2 = max(0.35, a2 - 0.02)
            b[3] = a2
            if auto:
                for b2 in brs:
                    if b2[0] == i and b2[5] == side and b2[2] == "in" and b2[6] and abs(b2[3] - (1 - at)) < 1e-9: b2[3] = 1 - a2
        placed_lbl, placed_paths, placed_junc = [], [], []
        words = [b for (it, _), b in zip(cy["its"], boxes) if isinstance(it, Text)]   # text set so far (stations, labels)
        def busy(gb, more=(), level=0.0):                     # what a label set here would run into: 1 for each label or
            pad = 0.3 * st.bond; n = sum(1 if sep(gb, b) > 0 else 10 for b in [*boxes, *placed_lbl, *more] if sep(gb, b) < pad)
            n += sum(1 for b in words if min(gb[3], b[3]) - max(gb[1], b[1]) > 0 and pad <= sep(gb, b) < level)
            for Pq in placed_paths + [C + np.array([dirv(t) for t in ts_]) * R for ts_ in arcs] + \
                    [np.asarray(p_[1], float) for p_ in out if p_[0] == "poly"]:
                if (((Pq >= (gb[0] - 2, gb[1] - 2)) & (Pq <= (gb[2] + 2, gb[3] + 2))).all(1)).any(): n += 10
            return n          # station within 0.3 BU, 10 for one whose box it overlaps or a line or arrowhead within 2 pt of
        cy["crowded"] = False # its box; 1 for text level with it closer than level (they would read as one line)
        for i, label, kind, at, reach, side, auto in brs:
            ts, shape, coh = geom(i, kind, side)
            def attempt(a_req):
                L = need[(i, side)]
                for _ in range(60):                   # lengthen the branch until its label is clear: arrow and label stay together
                    a2 = a_req
                    while True:                       # and start it earlier on the arc until it leaves the arc's head alone
                        P0, r, end, pts = shape(a2, L)
                        if coh(pts) or a2 <= 0.35: break
                        a2 = max(0.35, a2 - 0.02)
                    g2, gb = lab_geo(label, end, r)
                    if all(sep(gb, b) > 0.3 * st.bond for b in boxes) and all(sep(gb, b) > 1.2 * st.bond for b in placed_lbl): break
                    L += 0.2 * st.bond
                return pts, g2, gb, P0
            def crosses(pts, gb, P0):                 # 2: its line through another branch's label or its label on another's
                pad = st.lw / 2 + 1.5                 # line; 1: the same junction as another branch on this arc; 0: clear
                for b in placed_lbl:
                    if (((pts >= (b[0] - pad, b[1] - pad)) & (pts <= (b[2] + pad, b[3] + pad))).all(1)).any(): return 2
                for Pq in placed_paths:
                    if (((Pq >= (gb[0] - pad, gb[1] - pad)) & (Pq <= (gb[2] + pad, gb[3] + pad))).all(1)).any(): return 2
                if any(min(_hull_dist(p, H) if H is not None and len(H) >= 3 else box_dist(p, b) for p in pts) < pad
                       for H, b in zip(hulls, boxes)): return 2      # (or through a station)
                return 1 if any(j == i and norm(P0 - Pj) < 0.8 * st.bond for j, Pj in placed_junc) else 0
            best = None                               # the requested place, or the nearest one that crosses nothing (failing
            for a_try in [at] + [at + sg * 0.05 * k for k in range(1, 12) for sg in (1, -1)]:   # that, shares a junction at worst)
                if not 0.15 <= a_try <= 0.9: continue
                res = attempt(a_try); sev = crosses(res[0], res[2], res[3])
                if best is None or sev < best[0]: best = (sev, res)
                if sev == 0: break
            pts, g2, gb, P0 = best[1]
            if side == "in" and (best[0] or busy(gb, level=1.5 * st.bond)): cy["crowded"] = True    # no clean place inside: a larger cycle
            placed_paths.append(np.asarray(pts)); placed_junc.append((i, P0))
            if kind == "in": out.append(("line", list(pts), st.lw, st.ink, None, "butt"))
            else: out += self._curve_arrow(pts)
            placed_lbl.append(gb); put(g2)
            if not isinstance(label, Mol): words.append(gb)
        for i, label, at, side in cy.get("steps", []):      # step names beside their arcs, where nothing else stands
            ts = arcs[i]; best = None                         # (outside first, then inside, unless a side is given; farther
            for d in (0.0, 0.5, 1.0):                         # from the arc only where every place beside it is crossed)
                for sd in ([side] if side else ["out", "in"]):
                    for a_ in ([at] if at is not None else [0.5, 0.35, 0.65, 0.25, 0.75, 0.15, 0.85]):
                        t = ts[int(min(max(a_, 0.0), 1.0) * (len(ts) - 1))]; r = dirv(t) * (1 if sd == "out" else -1)
                        g2, gb = lab_geo(label, C + dirv(t) * R + r * (st.lw / 2 + d * st.bond), r); n = busy(gb, level=1.5 * st.bond)
                        if best is None or n < best[0]: best = (n, g2, gb)
                        if n == 0: break
                    if best[0] == 0: break
                if best[0] < 10: break
            put(best[1]); placed_lbl.append(best[2]); words.append(best[2]); cy["crowded"] |= best[0] > 0 and at is None   # (no clean place: a larger cycle, unless put with at=)
        for i, label, reach, note in cy.get("feeds", []):    # straight arrows into stations from outside
            b = boxes[i]; c = np.array([(b[0] + b[2]) / 2, (b[1] + b[3]) / 2]); u = unit(c - C) if norm(c - C) > 1e-6 else dirv(angs[i])
            ex_ = min((b[2] - b[0]) / 2 / abs(u[0]) if abs(u[0]) > 1e-9 else 1e9, (b[3] - b[1]) / 2 / abs(u[1]) if abs(u[1]) > 1e-9 else 1e9)
            tip = c + u * (ex_ + 0.2 * st.bond); L = (reach or 1.4) * st.bond; best = None
            n0 = perp(u); n0 = n0 if (n0[0] > 1e-9 or (abs(n0[0]) <= 1e-9 and n0[1] > 0)) else -n0
            for _ in range((100 if reach in (None, 1.4) else 1) if note else 0):   # its note beside it, on the right (or
                tail = tip + u * L; gl = lab_geo(label, tail, u)[1]   # above) unless that side is taken, the arrow longer
                for n in (n0, -n0):                                    # while neither side is clear (unless reach= is
                    q = (tail + tip) / 2 + n * 0.35 * st.bond          # given)
                    g3 = self._rich_geo(note, q[0], q[1], st.tsize, "left" if n[0] > 0.3 else "right" if n[0] < -0.3 else "center",
                                        "bottom" if n[1] > 0.3 else "top" if n[1] < -0.3 else "center")
                    k = busy(g3["box"], [gl])
                    if best is None or k < best[0]: best = (k, g3, L)
                    if k == 0: break
                if best[0] == 0: break
                L += 0.2 * st.bond
            tail = tip + u * (best[2] if best else L)
            out += self._curve_arrow([tail, tip]); put(lab_geo(label, tail, u)[0])
            gl = lab_geo(label, tail, u)[1]; placed_lbl.append(gl)
            if note: texts.append({"runs": best[1]["runs"], "color": st.ink, "box": best[1]["box"]}); placed_lbl.append(best[1]["box"])
        return out
    def _draw(self, ax, prims, texts, grid=None):
        """grid=(x0, y0, px per pt across, px per pt up) for a bitmap: each run of text starts on a whole pixel, so
        the same letter is drawn with the same pixels wherever it stands (two L's of one complex, the H of every H⁺);
        a shift of half a pixel at most, so nothing else moves."""
        st = self.st
        if grid is not None:
            gx, gy, sx, sy = grid; snap = lambda x, y: (gx + round((x - gx) * sx) / sx, gy + round((y - gy) * sy) / sy)
            texts = [dict(t, runs=[(s_, *snap(x, y), sz, it, bd) for s_, x, y, sz, it, bd in t["runs"]]) for t in texts]
        ink = {id(pr): k for k, m in enumerate(self.mols)
               for pr in [q for b in m.bonds for q in getattr(b, "_prims", None) or []] + getattr(m, "_jprims", [])}
        def outline(pr):                                   # a bond's butt-ended stroke (each dash) or join fill as
            if id(pr) not in ink: return None              # closed outlines, anticlockwise
            if pr[0] == "line" and len(pr[1]) == 2 and pr[5:6] == ("butt",) and (not pr[4] or len(pr[4]) == 2):
                P = np.asarray(pr[1], float); L = norm(P[1] - P[0])
                if not L: return None
                u = (P[1] - P[0]) / L; n = perp(u) * pr[2] / 2; on, off = pr[4] or (L, 0.0)
                if on <= 0 or on + off <= 0: return None
                Qs = [np.array([P[0] + u * a - n, P[0] + u * min(a + on, L) - n, P[0] + u * min(a + on, L) + n, P[0] + u * a + n])
                      for a in np.arange(0.0, L - 1e-9, on + off)]
            elif pr[0] == "poly" and not (len(pr) > 3 and isinstance(pr[3], dict)) and len(pr[1]) > 2: Qs = [np.asarray(pr[1], float)]
            else: return None
            return [Q if np.sum(Q[:, 0] * np.roll(Q[:, 1], -1) - np.roll(Q[:, 0], -1) * Q[:, 1]) >= 0 else Q[::-1] for Q in Qs]
        runs = {}                                          # a molecule's strokes and join fills, one colour: filled as
        for pr in prims:                                   # one outline (nonzero), so where they meet nothing is drawn
            Qs = outline(pr)                               # twice (darker) or split (a paler seam: a speck in the ink)
            if Qs: runs.setdefault((ink[id(pr)], to_rgba(pr[3] if pr[0] == "line" else pr[2])), []).append((pr, Qs))
        runs = {id(next((q for q, _ in r[::-1] if q[0] == "line"), r[-1][0])): r for r in runs.values() if len(r) > 1}
        skip = {id(pr) for r in runs.values() for pr, _ in r} - set(runs)   # (drawn where its last line stands, as its
                                                                            # lines were in turn: later bonds on top)
        for pr in prims:
            if id(pr) in skip: continue
            if id(pr) in runs:
                r = runs[id(pr)]; pr = r[0][0]
                Qs = [Q for _, q in r for Q in q]
                ax.add_patch(PathPatch(_MPath(np.vstack([np.vstack([Q, Q[:1]]) for Q in Qs]),
                                              np.hstack([[_MPath.MOVETO] + [_MPath.LINETO] * (len(Q) - 1) + [_MPath.CLOSEPOLY] for Q in Qs])),
                                       fc=pr[3] if pr[0] == "line" else pr[2], ec="none", lw=0, snap=False,
                                       zorder=2 if any(q[0] == "line" for q, _ in r) else 1))
                continue
            if pr[0] == "line":
                P = np.array(pr[1]); kw = {"dashes": pr[4]} if pr[4] else {}
                cap = pr[5] if len(pr) > 5 else "round"
                ax.plot(P[:, 0], P[:, 1], lw=pr[2], color=pr[3], solid_capstyle=cap, dash_capstyle=cap,   # (unsnapped: a
                        solid_joinstyle="miter" if cap == "butt" else "round", snap=False, **kw)   # level or upright line
                                                                    # snapped to the pixel grid leaves a step at its joins)
            elif pr[0] == "poly":
                if len(pr) > 3 and isinstance(pr[3], dict):   # a perspective ring's outline: a hairline of its own colour
                    ax.add_patch(Polygon(np.array(pr[1]), closed=True, fc=pr[2], ec=pr[2], lw=self.SEAM, joinstyle="miter"))
                else: ax.add_patch(Polygon(np.array(pr[1]), closed=True, fc=pr[2], ec="none", lw=0))
            elif pr[0] == "circle": ax.add_patch(Circle(pr[1], pr[2], fc="white" if not pr[4] else pr[3], ec=pr[3],
                                                        lw=pr[5] if len(pr) > 5 else 0.8 * st.lw))
            elif pr[0] == "dot": ax.add_patch(Circle(pr[1], pr[2], fc=pr[3], ec="none",
                                                     zorder={("top",): 2.5, ("bottom",): 0.5}.get(tuple(pr[4:]), 1)))
            elif pr[0] == "orb" and pr[4:5] == ("open",):   # a lobe from behind a label: its fill runs on behind the letter
                F = np.array(pr[5]); lo, hi = F.min(0) - 1, F.max(0) + 1; vs = [[lo, [hi[0], lo[1]], hi, [lo[0], hi[1]], lo]]
                for h in pr[6]:                            # (clipped to outside the letters' outlines, so none shows in an O)
                    h = np.asarray(h, float); ar = np.sum(h[:, 0] * np.roll(h[:, 1], -1) - np.roll(h[:, 0], -1) * h[:, 1])
                    h = h if ar < 0 else h[::-1]; vs.append(np.vstack([h, h[:1]]))   # (clockwise: a hole in the box)
                cp = _MPath(np.vstack(vs), np.hstack([[_MPath.MOVETO] + [_MPath.LINETO] * (len(v) - 2) + [_MPath.CLOSEPOLY] for v in vs]))
                ax.add_patch(Polygon(F, closed=True, fc=pr[2], ec="none", lw=0, clip_path=(cp, ax.transData)))
                ax.add_patch(Polygon(np.array(pr[1]), closed=False, fill=False, ec=pr[3], lw=st.lw, joinstyle="round", capstyle="butt"))   # its outline open, ending square a hair off the letter
            elif pr[0] == "orb": ax.add_patch(Polygon(np.array(pr[1]), closed=True, fc=pr[2], ec=pr[3], lw=st.lw, joinstyle="round"))
        for t in texts:
            if t.get("halo"):
                for s, x, y, sz, it, bd in t["runs"]:
                    if s.strip(): ax.add_patch(PathPatch(self.F.path(s, x, y, sz, it, bd), fc="white", ec="white", lw=2.2 * st.lw, joinstyle="round"))
            for s, x, y, sz, it, bd in t["runs"]:
                if s.strip(): ax.add_patch(PathPatch(self.F.path(s, x, y, sz, it, bd), fc=getattr(s, "c", None) or t["color"], ec="none", lw=0,
                                                     snap=False))   # (Agg would round an H's or L's square stems to 3 or 4 px)
    def bbox(self):
        prims, texts = self._build(); pts = []
        for pr in prims:
            if pr[0] in ("line", "poly", "orb"): pts += [np.array(p) for p in pr[1]]
            else: pts += [pr[1] - pr[2], pr[1] + pr[2]]
        for t in texts:
            for s, x, y, sz, it, bd in t["runs"]:
                if s.strip():
                    e = self.F.path(s, x, y, sz, it, bd).get_extents(); pts += [np.array([e.x0, e.y0]), np.array([e.x1, e.y1])]
        if not pts: raise ValueError("the scene is empty: nothing to save (put structures in with row(), flow() or add() first)")
        P = np.array(pts); return (*P.min(0), *P.max(0)), prims, texts
    PAGES = {"A4": (595.276, 841.89), "letter": (612.0, 792.0), "A3": (841.89, 1190.551)}
    def save_pdf(self, path, page="A4", margin_cm=2.0, landscape=False, numbers=True):
        """Print-ready PDF: the figure at its true size (the ACS scale, 1 pt = 1 pt) centred on A4 pages ('letter' and
        'A3' too) inside margin_cm margins, vector throughout, text as outlines. A figure taller than a page is split
        between its rows, never through a structure, arrow or caption, over as many pages as it needs, numbered at
        the foot ('2 / 3'). A figure wider than the page is scaled down to fit, the same on every page (a note says so
        when its labels would print below 7.5 pt); landscape=True turns the pages instead. Lay long mechanisms out
        with flow() so their rows suit the page (its default 16 cm fits A4 portrait). For a tight PDF of just the
        figure (to place in a document), use save('figure.pdf'). Returns the number of pages."""
        from matplotlib.backends.backend_pdf import PdfPages
        (x0, y0, x1, y1), prims, texts = self.bbox()
        objs = []                                              # (y_lo, y_hi, kind, object) of everything drawn
        for pr in prims:
            if pr[0] in ("line", "poly", "orb"): P = np.asarray(pr[1], float); lo, hi = P[:, 1].min(), P[:, 1].max()
            else: lo, hi = pr[1][1] - pr[2], pr[1][1] + pr[2]
            w = pr[2] / 2 if pr[0] == "line" else (self.st.lw / 2 if pr[0] in ("circle", "orb") else 0.0)
            objs.append((lo - w, hi + w, "p", pr))
        for t in texts:
            ys = [e for s, x, y, sz, it, bd in t["runs"] if s.strip() for e in
                  [self.F.path(s, x, y, sz, it, bd).get_extents()] for e in (e.y0, e.y1)]
            if ys: objs.append((min(ys), max(ys), "t", t))
        blocks = []                                            # rows: stretches of height nothing crosses
        for lo, hi, _, _ in sorted(objs, key=lambda o: -o[1]):
            if blocks and hi > blocks[-1][0] - 1.0: blocks[-1][0] = min(blocks[-1][0], lo)
            else: blocks.append([lo, hi])
        pw0, ph0 = self.PAGES[page]; m = margin_cm / 2.54 * 72; W = x1 - x0
        pw, ph = (ph0, pw0) if landscape else (pw0, ph0)
        foot = 0.6 * m if numbers else 0.0
        s = min(1.0, (pw - 2 * m) / W, (ph - 2 * m) / max(hi - lo for lo, hi in blocks))
        if s * self.st.size < 7.5:
            print(f"bondline: {path} is scaled to {s:.0%} to fit the page, so its labels print at {s * self.st.size:.1f} pt: "
                  "wrap it with flow(width_cm=...) or use landscape=True for a larger print")
        pages, cur = [], None                                  # fill pages from the top, whole rows at a time
        for lo, hi in blocks:
            if cur and (cur[1] - lo) * s <= ph - 2 * m: cur[0] = lo
            else: cur = [lo, hi]; pages.append(cur)
        n = len(pages); xm = (x0 + x1) / 2
        with matplotlib.rc_context(_RC), PdfPages(path, metadata={"CreationDate": None, "Producer": "bondline", "Creator": "bondline"}) as pdf:
            for i, (lo, hi) in enumerate(pages):
                fig = _Figure(figsize=(pw / 72, ph / 72)); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
                top = hi + m / s if n > 1 else (lo + hi) / 2 + ph / (2 * s)    # one page: centred; several: from the top
                ax.set_xlim(xm - pw / (2 * s), xm + pw / (2 * s)); ax.set_ylim(top - ph / s, top)
                keep = [o for o in objs if o[1] >= lo - 0.5 and o[0] <= hi + 0.5]
                self._draw(ax, [o[3] for o in keep if o[2] == "p"], [o[3] for o in keep if o[2] == "t"])
                if numbers and n > 1:
                    g = self._rich_geo(f"{i + 1} / {n}", xm, top - (ph - foot) / s, 8.0 / s)
                    self._draw(ax, [], [{"runs": g["runs"], "color": self.st.ink}])
                pdf.savefig(fig)
        return n
    DPI = 1200                    # default PNG resolution at the figure's true size: the line-art standard of ACS
    MAX_PX = 12000                # journals (the strictest major publisher); a huge figure is capped at this long edge
    SAVE_EXT = (".png", ".svg", ".pdf", ".cdxml", ".jpg", ".jpeg", ".tif", ".tiff", ".webp", ".eps", ".ps")   # (raster ones beside PNG: rarely)
    def save(self, path, dpi=None, pad=4.0, debug=False, px=None, layout=None):
        """Render at the fixed scale (1 data unit = 1 pt). Returns (width_pt, height_pt), plain floats to 0.1 pt. Never
        rescale afterwards.
        A PNG comes out at DPI (1200) pixels per inch of its true size, rounded up to whole pixels, sharp in print as
        well as on screen, with the long edge capped at MAX_PX; dpi= sets another resolution, px= an exact long edge in
        pixels. SVG and PDF are vector and ignore both.
        layout= a path: also write a layout map there (JSON), each drawn element's box as fractions of the saved image
        from its left and top edges (see layout_hits()). A .cdxml path writes a ChemDraw document (save_cdxml)."""
        ext = os.path.splitext(str(path))[1].lower()       # (before any work: a name matplotlib cannot write, or none,
        if ext not in self.SAVE_EXT:                       # would fail deep in it or be saved under another name)
            raise ValueError(f"save({str(path)!r}): name the file .png (the figure to deliver), .svg, .pdf or .cdxml (ChemDraw)")
        if layout is not None and not isinstance(layout, (str, os.PathLike)): raise TypeError(f"save(): layout= is a file path ('fig.layout.json'), not {layout!r}")
        if layout is not None and ext == ".cdxml": raise ValueError("save(): a layout map gives places in a picture, so save the .png with layout= and the .cdxml without it")
        for f in (path, layout):                           # (a results/ folder that doesn't exist yet: Claude Science)
            if f is not None and os.path.dirname(str(f)): os.makedirs(os.path.dirname(str(f)), exist_ok=True)
        if str(path).lower().endswith(".cdxml"):
            txt, w, h = self._cdxml(pad)
            with open(path, "w", encoding="utf-8", newline="\n") as fh: fh.write(txt)
            return round(float(w), 1), round(float(h), 1)
        (x0, y0, x1, y1), prims, texts = self.bbox()
        x0 -= pad; y0 -= pad; x1 += pad; y1 += pad; w, h = x1 - x0, y1 - y0
        if px is not None: dpi = px * 72.0 / max(w, h) * (1 + 1e-9)        # a hair over, so the edge is exactly px
        elif dpi is None: dpi = min(self.DPI, self.MAX_PX * 72.0 / max(w, h))
        ext = os.path.splitext(str(path))[1].lower(); W, H = w, h
        if ext not in (".svg", ".pdf"):                    # a bitmap is whole pixels: the canvas rounded up, the part-pixel
            W, H = ((math.ceil(v * dpi / 72 - 1e-3) + 1e-6) * 72 / dpi for v in (w, h)); x1, y1 = x0 + W, y0 + H   # white
        with matplotlib.rc_context(_RC):                  # dashes and svg ids as the engine needs, for this render only
            fig = _Figure(figsize=(W / 72, H / 72), dpi=dpi); ax = fig.add_axes([0, 0, 1, 1])
            ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.axis("off")
            self._draw(ax, prims, texts, grid=(x0, y0, dpi / 72.0, dpi / 72.0) if ext not in (".svg", ".pdf") else None)
            if debug:
                for mi, m in enumerate(self.mols):
                    for i, a in enumerate(m.atoms):
                        p = self.P(a); ax.text(p[0] + 2, p[1] + 2, f"{mi}.{a.name if a.name is not None else i}", fontsize=4.5, color="#1565C0")
                                                                    # vector files carry no date and fixed ids: re-saves are identical
            kw = {".svg": {"metadata": {"Date": None}}, ".pdf": {"metadata": {"CreationDate": None}}}.get(ext, {})
            fig.savefig(path, dpi=dpi, **kw)
        self._last = (path, dpi, x0, y1)
        if ext == ".png": _FIGURE_DIRS.add(os.path.dirname(os.path.abspath(str(path))))
        if layout is not None:
            with open(layout, "w") as f: json.dump(self._layout(path, x0, y1, W, H, dpi, ext), f, indent=1, sort_keys=True)
        return round(float(w), 1), round(float(h), 1)      # (not numpy's: the same text on every stack)
    def _layout(self, path, x0, y1, W, H, dpi, ext):
        """The layout map of the last build: atoms (by the debug overlay's ids, mol.name-or-index), their marks, bonds,
        curly arrows (by their index in the order drawn), reaction arrows, free text and captions, each with its box
        as [left, right] and [top, bottom] fractions of the image."""
        prims, texts = self._build(); out = []; aid = {}
        for mi, m in enumerate(self.mols):
            for i, a in enumerate(m.atoms): aid[id(a)] = f"{mi}.{a.name if a.name is not None else i}"
        def pbox(ps):
            P = []
            for pr in ps:
                if pr[0] in ("line", "poly", "orb"):
                    Q = np.asarray(pr[1], float); w = pr[2] / 2 if pr[0] == "line" else self.st.lw / 2 if pr[0] == "orb" else 0.0
                    P += [Q.min(0) - w, Q.max(0) + w]                # (a lobe's outline and a circle's are stroked: half a line out)
                else:
                    w = pr[2] + ((pr[5] if len(pr) > 5 else 0.8 * self.st.lw) / 2 if pr[0] == "circle" else 0.0)
                    P += [np.asarray(pr[1], float) - w, np.asarray(pr[1], float) + w]
            return P
        def tbox(runs):
            P = []
            for s_, x, y, sz, it, bd in runs:
                if s_.strip(): e = self.F.path(s_, x, y, sz, it, bd).get_extents(); P += [np.array([e.x0, e.y0]), np.array([e.x1, e.y1])]
            return P
        def put(kind, P, **kw):
            if not P: return
            P = np.array(P); lo, hi = P.min(0), P.max(0)
            f = lambda v: round(float(min(1.0, max(0.0, v))), 4)
            kw.update(kind=kind, left=[f((lo[0] - x0) / W), f((hi[0] - x0) / W)], top=[f((y1 - hi[1]) / H), f((y1 - lo[1]) / H)])
            out.append(kw)
        def desc(x):
            if isinstance(x, LP): return f"lone pair on {aid.get(id(x.atom), '?')}"
            if isinstance(x, Mid): return f"between {aid.get(id(x.a), '?')} and {aid.get(id(x.b), '?')}"
            if isinstance(x, (tuple, list)): return "bond " + "-".join(aid.get(id(y), "?") for y in x)
            return aid.get(id(x), "?")
        for mi, m in enumerate(self.mols):
            for i, a in enumerate(m.atoms):
                if a.hidden: continue
                kw = dict(id=aid[id(a)], label=a.label, drawn=bool(a.drawn), mapno=getattr(a, "mapno", None))
                put("atom", [q for g in (a._g or []) for q in tbox(g["runs"])] or
                    ([self.P(a) - 0.1 * self.st.bond, self.P(a) + 0.1 * self.st.bond] if a.mol.nbrs(a) else []), **kw)
                if a._chg: put("charge", [np.asarray(a._chg[0]) - a._chg[1] - self.st.lw, np.asarray(a._chg[0]) + a._chg[1] + self.st.lw], atom=aid[id(a)])
                if a._rad: put("radical", [np.asarray(a._rad[0]) - a._rad[1], np.asarray(a._rad[0]) + a._rad[1]], atom=aid[id(a)])
                for l, c, d1, d2 in a._lp:
                    put("lone pair", [np.asarray(d) + o for d in (d1, d2) for o in (-self.st.lp_r, self.st.lp_r)], atom=aid[id(a)])
            for b in m.bonds: put("bond", pbox(b._prims), id=f"{aid[id(b.a)]}-{aid[id(b.b)]}", order=b.order)
        for k, c in enumerate(self.curlies):
            Q = np.vstack([c._pts, c._head]); put("curly arrow", [Q.min(0) - self.st.alw / 2, Q.max(0) + self.st.alw / 2], index=k,
                src=desc(c.src), dst=desc(c.dst), arrow=c.kind)
        for k, it in enumerate(self.items):
            if isinstance(it, Text): put("text", tbox(self._item_geo(it)["runs"]), text=it.s, item=k)
            elif isinstance(it, RArrow):
                g = self._item_geo(it); put("reaction arrow", pbox(g["prims"]), item=k, style=it.kind)
                for t in g["texts"]: put("conditions", tbox(t["runs"]), item=k, text="".join(r[0] for r in t["runs"]).strip())
        for t in texts:
            if t.get("cap"): put("caption", tbox(t["runs"]), text=t["cap"][1] if isinstance(t["cap"][1], str) else str(t["cap"][1]))
        for k, ex in enumerate(e for e in self.extras if e[0] == "profile"):   # an energy profile: its lines, each ΔG arrow
            pf = ex[1]; put("energy profile", [q for P, _, _ in pf["lines"] for q in (np.min(P, 0), np.max(P, 0))], profile=k, style=pf["style"])
            x0_, y0_, x1_, y1_ = pf["axes"]; w_ = self.st.head_w + self.st.lw   # (its axes, ticks and heads)
            put("energy axes", [np.array([x0_ - 0.25 * self.st.bond - self.st.lw, y0_ - w_]), np.array([x1_ + self.st.lw, y1_ + self.st.lw])], profile=k)
            for g in pf["dgeo"]: put("energy arrow", [np.array([g["x"] - self.st.head_w, g["a0"]]), np.array([g["x"] + self.st.head_w, g["a1"]])],
                                     profile=k, points=[g["i"], g["j"]], **({"path": 2} if g.get("path") else {}))   # (path2's grey arrows)
        for kind, kw, p0, p1, t0, t1 in self._lsrc:          # marks, notes, brackets, cycles ... as _build drew them
            ex = {"on": [desc(x) for x in kw["on"]] if isinstance(kw.get("on"), list) else desc(kw["on"])} if kw.get("on") is not None else {}
            if kw.get("text"): ex["text"] = str(kw["text"])
            if "mol" in kw: ex["structure"] = next(i for i, x in enumerate(self.mols) if x is kw["mol"])
            if kind == "catalytic cycle":                  # (its arcs and arrows; each branch label and step name apart)
                for t in texts[t0:t1]: put("cycle label", tbox(t["runs"]), text="".join(r[0] for r in t["runs"]).strip())
                t1 = t0
            put(kind, pbox(prims[p0:p1]) + [q for t in texts[t0:t1] for q in tbox(t["runs"])], **ex)
        size = None if ext in (".svg", ".pdf") else [int(round(W * dpi / 72)), int(round(H * dpi / 72))]
        return {"image": os.path.basename(str(path)), "size_px": size, "units": "fractions of the image from its left and top edges",
                "elements": out}

    # ---------- QA
    def check(self, quiet=False):
        """List drawing problems: bond lengths and angles, clashes and crossings, curly-arrow placement, label and lone-pair
        consistency, stereo depiction and valences. Returns the issues (notes for deliberate geometry are printed apart)."""
        st = self.st; prims_all, texts_all = self._build(); issues = []; notes = []
        if not prims_all and not any(r[0].strip() for t in texts_all for r in t["runs"]): issues.append("the scene is empty: nothing is drawn")
        for e in getattr(self, "extras", []):              # an s orbital's electrons on its label's other letters (the H
            a = e[1]; hs = [h for g in a._g[1:] for h in g["hulls"]] if e[0] == "orbital" and e[2] == "s" and a._g else []   # of OH)
            D = [p[1] for p in self._orbital_prims(e) if p[0] == "dot" and len(p) == 4] if hs else []
            if D and _polys_dist(np.array(D, float), np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs]),
                                 np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int)).min() < st.lp_r + 0.5:
                issues.append(f"the electrons of the s orbital on {a} sit on its label's other letters: give the orbital another angle")
        rxs = []                                           # a curly arrow between two structures with a reaction arrow
        for it in self.items:                              # between them, arching over it or crossing it: electrons
            if not isinstance(it, RArrow): continue        # drawn moving from one step into the next
            P = [np.asarray(pr[1], float).reshape(-1, 2) for pr in self._item_geo(it)["prims"] if pr[0] in ("line", "poly")]
            if not P: continue
            lo, hi = np.vstack(P).min(0), np.vstack(P).max(0); md = (lo + hi) / 2
            ax = 0 if hi[0] - lo[0] >= hi[1] - lo[1] else 1                  # (its long axis: across, or down)
            rxs.append((ax, lo, hi, (np.array([lo[0], md[1]]), np.array([hi[0], md[1]])) if ax == 0 else
                        (np.array([md[0], lo[1]]), np.array([md[0], hi[1]]))))
        def over(Q, ax, lo, hi):                           # its ends either side of the whole arrow, passing within 1 BU
            e = sorted((Q[0][ax], Q[-1][ax])); o = 1 - ax  # of its line
            return e[0] <= lo[ax] and e[1] >= hi[ax] and Q[:, o].min() - st.bond <= (lo[o] + hi[o]) / 2 <= Q[:, o].max() + st.bond
        for i, c in enumerate(self.curlies):
            if len(self._owners(c)) < 2 or getattr(c, "_pts", None) is None or not rxs: continue
            Q = np.vstack([c._pts, c._head])
            if any(over(Q, ax, lo, hi) or any(_seg_x(Q[j], Q[j + 1], *sh) for j in range(len(Q) - 1)) for ax, lo, hi, sh in rxs):
                issues.append(f"curly #{i} ({c.src!r} -> {c.dst!r}) runs across a reaction arrow, from one step into the next: "
                              "a curly arrow moves electrons within one step, so draw it on that step's species (bring the "
                              "partner in with attack() or dock(), or set it beside with '+')")
        react = set()
        for c in self.curlies:
            for x in (c.src, c.dst):
                for a in ([x.atom] if isinstance(x, LP) else [x] if isinstance(x, Atom) else [x.a, x.b] if isinstance(x, Mid)
                          else list(x) if isinstance(x, (tuple, list)) else []):
                    if isinstance(a, Atom): react.add(a.uid); react.update(n.uid for n in a.mol.nbrs(a))
        near_react = lambda a: a.uid in react or any(n.uid in react for n in a.mol.nbrs(a))
        forming = [{c.dst.a.uid, c.dst.b.uid} for c in self.curlies if isinstance(c.dst, Mid) and c.dst.a.mol is c.dst.b.mol
                   and c.dst.a.mol.find(c.dst.a, c.dst.b) is None]   # bonds a concerted step's arrows make (both ends of
                                                                     # a dipole: its cycloaddition, as textbooks draw it)
        for mi, m in enumerate(self.mols):
            for b in m.bonds:
                L = norm(b.b.xy - b.a.xy)
                if not b.free and b.style not in ("dash", "dot") and abs(L - 1) > 0.03:
                    seen, todo = {b.a.uid}, [b.a]                  # is it the only link between two fragments?
                    while todo:
                        x = todo.pop()
                        for y in m.nbrs(x):
                            if y.uid not in seen and not (x is b.a and y is b.b) and not (x is b.b and y is b.a):
                                seen.add(y.uid); todo.append(y)
                    hint = ": to connect two fragments use join(), which lays the new bond out at 1 BU" if b.b.uid not in seen else ""
                    if getattr(b, "_smiles", False) and hint:       # (from_smiles's own layout: join() does not apply)
                        hint = ": RDKit's layout of a crowded centre stretched it; pin the atoms round it with xy="
                    elif getattr(b, "_molfile", False):             # (a molfile's own drawing: neither applies)
                        hint = ": the molfile draws it so; move the atom"
                    issues.append(f"mol{mi}: bond {b.a}-{b.b} length {L:.2f} BU{hint} (flag free=True if intended)")
                ez = getattr(b, "_ez", None)                       # from_smiles: the SMILES's E/Z (its two atoms trans for E)
                if ez and b.order == 2 and all(x in m.nbrs(b.a) + m.nbrs(b.b) for x in ez[:2]):
                    c0, c1 = (cross(b.b.xy - b.a.xy, x.xy - b.a.xy) for x in ez[:2]); tr = ez[2] in ("E", "trans")
                    if abs(c0) > 1e-6 and abs(c1) > 1e-6 and ((c0 > 0) != (c1 > 0)) != tr:
                        issues.append(f"mol{mi}: double bond {b.a}={b.b} is drawn {dict(E='Z', Z='E', trans='cis', cis='trans')[ez[2]]}, "
                                      f"but the SMILES has it {ez[2]}: pin its atoms with xy= so that {ez[0]} and {ez[1]} stand "
                                      f"{'trans' if tr else 'cis'}")
        allb = [(m, b) for m in self.mols for b in m.bonds]
        vis = []
        for m, b in allb:
            if b.style != "plain" or b.order != 1 or b.free or (b.a.drawn == b.b.drawn): continue
            if len(b._prims) == 1 and getattr(b, "_gaps", None): continue   # (behind a front bond up to its label: a
            p, q = b._prims[0][1]; U, L = (b.b, b.a) if b.a.drawn else (b.a, b.b)   # chair's axial H, by depth)
            vis.append((max(0.0, float((q - p) @ unit(self.P(b.b) - self.P(b.a)))) + self._centred_trim(U, b, unit(self.P(L) - self.P(U))), b))
            # (a C=O's near line: not a stub; a bond cut back past its other end, by an s orbital's sphere, shows none)
        for v, b in vis:
            if v < 0.40 * st.bond:
                L = b.a if b.a.drawn else b.b
                hs = [(h, s) for x in (L._g or []) for h, s in zip(x["hulls"], x["sup"]) if h is not getattr(L, "_anchor_hull", None)]
                q = min(map(np.asarray, b._prims[0][1]), key=lambda z: norm(z - self.P(L)))     # the bond's end at the label
                near = min(hs, key=lambda e: _polys_dist(q[None], np.hstack([e[0], np.roll(e[0], -1, 0)]), [0])[0, 0]) if hs else (0, 1)
                if b._limited and (all(s for _, s in hs) and label_units(L.label)[0][:2] != "^{" or near[1] and v >= 0.28 * st.bond):   # the letter in its way is a
                    notes.append(f"bond {b.a}-{b.b} shows {v:.1f} pt: it leaves {L} past the superscript, as ChemDraw draws it; "
                                 "for a longer bond let it meet the label away from the superscript, or up or down")   # superscript: R²
                    continue                                   # at 0-57 deg; in a label with other letters (¹³CH₃, Pd^II) under 4 pt, a stub
                issues.append(f"bond {b.a}-{b.b} shows only {v:.1f} pt between labels (stub)" + (
                    "; its mass number stands up and to the left of the element, in the bond's way: let the bond meet the "
                    "label from the right or from below (mirror the drawing; from_smiles without align= turns isotope labels clear itself)"
                    if b._limited and label_units(L.label)[0][:2] == "^{" else
                    "; the label's other characters stand in its way: write the label to read away from the bond" if b._limited else ""))
        for m, b in allb:                                  # a bond between bare vertices cut back to a stub (an s orbital's
            if b.style != "plain" or b.order != 1 or b.a.drawn or b.b.drawn or b.a.hidden or b.b.hidden or not getattr(b, "_prims", None):
                continue                                   # sphere stops the bonds of its atom)
            p, q = map(np.asarray, b._prims[0][1][:2]); v = float((q - p) @ unit(self.P(b.b) - self.P(b.a)))
            if len(b._prims) == 1 and v < 0.40 * st.bond:
                issues.append(f"bond {b.a}-{b.b} shows only {max(v, 0.0):.1f} pt: something drawn at its end (an s orbital's sphere, a crossing gap) cuts it back")
        for A in getattr(self, "_arrow_log", []):         # nothing may run through a black arrowhead (cycle arcs, branches)
            if "tip" not in A: continue
            tip, d, h, w, kk = A["tip"], A["d"], A["h"], A["w"], A["k"]; n = perp(d)
            H = _mpath.Path(np.array([tip, tip - d * h + n * w, tip - d * kk * h, tip - d * h - n * w]))
            own = np.asarray(A["shaft"], float)
            for pr in prims_all:
                if pr[0] != "line": continue
                P = np.asarray(pr[1], float)
                if P.shape == own.shape and np.allclose(P, own): continue
                seg = np.diff(P, axis=0); Lg = np.hypot(*seg.T)
                Q = np.vstack([P[k] + seg[k] * t for k in range(len(seg)) for t in np.linspace(0, 1, max(2, int(Lg[k] / 0.3) + 1))] or [P])
                if H.contains_points(Q, radius=-(pr[2] / 2 + 0.6)).any() or H.contains_points(Q, radius=(pr[2] / 2 + 0.6)).any():
                    issues.append(f"a line runs into the arrowhead at ({tip[0]:.0f}, {tip[1]:.0f}) pt"); break
        heads = [np.array([A["tip"], A["tip"] - A["d"] * A["h"] + perp(A["d"]) * A["w"], A["tip"] - A["d"] * A["k"] * A["h"],
                           A["tip"] - A["d"] * A["h"] - perp(A["d"]) * A["w"]]) for A in getattr(self, "_arrow_log", []) if "tip" in A]
        for t in texts_all if heads else []:              # nor does text touch one (a step name, a branch label)
            if t.get("atom") or not t["runs"]: continue
            hs = []
            for s_, x, y, sz, it, bd in t["runs"]:
                for ch in s_:
                    H = self.F.hull(ch, it, bd)
                    if H is not None and len(H) >= 3: hs.append(H * sz + (x, y))
                    x += self.F.adv(ch, sz, it, bd)
            if not hs: continue
            allh = np.vstack(hs); E = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs])
            s0 = np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int)
            for Hd in heads:
                if (Hd.min(0) > allh.max(0) + 1).any() or (Hd.max(0) < allh.min(0) - 1).any(): continue
                Q = np.vstack([Hd[k] + (Hd[(k + 1) % 4] - Hd[k]) * u for k in range(4) for u in np.linspace(0, 1, 12)])
                if _polys_dist(Q, E, s0).min() < 1.0 or _mpath.Path(Hd).contains_points(allh).any():
                    issues.append(f"the text '{''.join(r[0] for r in t['runs'])}' touches the arrowhead at ({Hd[0][0]:.0f}, {Hd[0][1]:.0f}) pt"); break
        bond_prims = {id(pr) for m, b in allb for pr in b._prims}      # arrows and cycle branches never run through text
        tlines = [pr for pr in prims_all if pr[0] == "line" and id(pr) not in bond_prims]
        if tlines:
            for t in texts_all:
                if t.get("atom") or not t["runs"]: continue
                hs = []
                for s_, x, y, sz, it, bd in t["runs"]:
                    for ch in s_:
                        H = self.F.hull(ch, it, bd)
                        if H is not None and len(H) >= 3: hs.append(H * sz + (x, y))
                        x += self.F.adv(ch, sz, it, bd)
                if not hs: continue
                allh = np.vstack(hs); tb0, tb1 = allh.min(0) - 2, allh.max(0) + 2
                E = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs]); s0 = np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int)
                for pr in tlines:
                    P = np.asarray(pr[1], float)
                    if (P.max(0) < tb0).any() or (P.min(0) > tb1).any(): continue
                    seg = np.diff(P, axis=0); Lg = np.hypot(*seg.T)
                    Q = np.vstack([P[k] + seg[k] * tt for k in range(len(seg)) for tt in np.linspace(0, 1, max(2, int(Lg[k] / 0.3) + 1))])
                    Q = Q[((Q >= tb0) & (Q <= tb1)).all(1)]
                    if len(Q) and _polys_dist(Q, E, s0).min() < pr[2] / 2 + 0.5:
                        whole = "".join(r[0] for r in t["runs"])
                        issues.append(f"a line runs through the text '{whole}'"); break
        for m, b in allb:                                   # white between a bond and the letters of its own labels
            if not b._prims: continue
            pieces = [(np.asarray(pr[1], float), pr[2]) for pr in b._prims if pr[0] == "line"]
            for L in (b.a, b.b):
                if not L._g or L.hidden or L.clear is not None: continue
                one = getattr(L, "_anchor1", False); ah = getattr(L, "_anchor_hull", None)
                hs = [h for x in L._g for h in x["hulls"] if not (one and h is ah)]     # the bonded letter: its circle
                if not hs: continue
                E = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs])
                s0 = np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int); worst = 99.0
                for P, w in pieces:
                    for i in range(len(P) - 1):
                        p0, q0 = P[i], P[i + 1]; Lp = norm(q0 - p0)
                        if Lp < 1e-6: continue
                        nv = perp((q0 - p0) / Lp) * w / 2; t = np.linspace(0, 1, max(2, int(Lp / 0.25) + 1))[:, None]
                        Q = np.vstack([p0 + nv + (q0 - p0) * t, p0 - nv + (q0 - p0) * t, p0 + np.linspace(-1, 1, 5)[:, None] * nv,
                                       q0 + np.linspace(-1, 1, 5)[:, None] * nv])          # the outline of the drawn line
                        worst = min(worst, float(_polys_dist(Q, E, s0).min()))
                if worst < 0.8 * st.bond / 14.4:
                    issues.append(f"bond {b.a}-{b.b} comes {worst:.1f} pt from the letters of {L} (keep 0.8 pt of white)")
        for m, b in allb:                                   # a dative arrow needs a shaft; an eta line must be readable
            if b.style == "dative" and b.a.drawn and b.b.drawn and not (b.a.hidden or b.b.hidden) and b._vis is not None:
                v = norm(np.asarray(b._vis[1]) - np.asarray(b._vis[0]))
                if v < self._dative_need() - 0.5:
                    issues.append(f"dative bond {b.a}-{b.b} shows {v:.1f} pt, too little for its arrowhead and a shaft; "
                                  f"lengthen it (length=1.6, free=True)")
            e = b.b if getattr(b.b, "_eta", None) else b.a if getattr(b.a, "_eta", None) else None
            if e is not None and not getattr(e, "_persp3d", False) and b._prims and b._prims[0][0] == "line":
                P = np.asarray(b._prims[0][1], float); v = norm(P[-1] - P[0])
                if v < 0.45 * st.bond:
                    M = b.a if e is b.b else b.b
                    issues.append(f"the eta line from {M} shows only {v:.1f} pt before it meets its pi system; put a ring's "
                                  f"centre about 1.75 BU from the metal (as sandwich() does)")
        for m, b in allb:                                   # label-to-label bonds (O-H, X-Pd, N=N) must stay visible
            if b.style != "plain" or not (b.a.drawn and b.b.drawn) or b.a.hidden or b.b.hidden or not b._prims: continue
            p, q = b._prims[0][1][0], b._prims[0][1][-1]
            if norm(np.array(q) - np.array(p)) < 0.18 * st.bond:
                issues.append(f"bond {b.a}-{b.b} between two labels shows only {norm(np.array(q) - np.array(p)):.1f} pt; "
                              "lengthen it (length=1.3, free=True) or write one condensed label")
        def own_pi(b1, b2):                                 # a metal's line to the centre of a pi system crosses that
            for x, y in ((b1, b2), (b2, b1)):               # system's own bonds by design (flat or in perspective), and a
                c = x.b if getattr(x.b, "_eta", None) else x.a if getattr(x.a, "_eta", None) else None   # floating
                if c is not None and y.a in c._eta and y.b in c._eta: return True                      # substituent its
                f = x.b if getattr(x.b, "_float", None) else x.a if getattr(x.a, "_float", None) else None   # ring edge
                if f is not None and {y.a.uid, y.b.uid} == {f._float[0].uid, f._float[1].uid}: return True
            return False
        E = np.array([np.r_[self.P(b.a), self.P(b.b)] for m, b in allb], float).reshape(-1, 4)
        lo, hi = np.minimum(E[:, :2], E[:, 2:]) - 1e-3, np.maximum(E[:, :2], E[:, 2:]) + 1e-3
        near = np.triu(((lo[:, None] <= hi[None]) & (lo[None] <= hi[:, None])).all(-1), 1)
        for i, j in zip(*np.nonzero(near)):                # (pairs whose boxes overlap, in combinations() order: two
            (m1, b1), (m2, b2) = allb[i], allb[j]          # segments apart cannot cross)
            if {b1.a.uid, b1.b.uid} & {b2.a.uid, b2.b.uid} or own_pi(b1, b2): continue
            if _seg_x(self.P(b1.a), self.P(b1.b), self.P(b2.a), self.P(b2.b)):
                if any(g[2] is b2 for g in getattr(b1, "_gaps", [])) or any(g[2] is b1 for g in getattr(b2, "_gaps", [])):
                    continue                                # drawn in perspective: the back bond is broken
                issues.append(f"bonds cross: {b1.a}-{b1.b} and {b2.a}-{b2.b}")
        stubs = [(norm(np.array(b._prims[0][1][-1]) - np.array(b._prims[0][1][0])), b) for m, b in allb
                 if b.a.drawn and b.b.drawn and not (b.a.hidden or b.b.hidden) and b.style == "plain" and not b.free
                 and b._prims and b._prims[0][0] == "line" and abs(norm(b.b.xy - b.a.xy) - 1) < 0.03]
        for mm in self.mols:                                # within one structure (S-O and Si-O in two molecules differ
            ss = [(s_, b) for s_, b in stubs if b.a.mol is mm]   # by their letters, not by drawing)
            if len(ss) < 2: continue
            med = float(np.median([s_ for s_, b in ss]))
            for s_, b in ss:
                if abs(s_ - med) > 0.4 and not b._limited:
                    issues.append(f"bond {b.a}-{b.b} between labels is {s_:.1f} pt, others {med:.1f} pt (should match)")
        for m in self.mols:
            for a in m.atoms:
                for l, c0, d1, d2 in a._lp:
                    if abs(norm(d1 - self.P(a)) - norm(d2 - self.P(a))) > 0.2: issues.append(f"lone pair on {a} is lopsided")
        segs_drawn = [(b, np.array(pr[1][i]), np.array(pr[1][i + 1])) for m, b in allb for pr in b._prims if pr[0] == "line"
                      for i in range(len(pr[1]) - 1) if b.style in ("plain", "bold", "dative")] + \
                     [(b, np.asarray(pr[3]["spine"][0], float), np.asarray(pr[3]["spine"][1], float)) for m, b in allb
                      for pr in b._prims if pr[0] == "poly" and len(pr) > 3 and isinstance(pr[3], dict)]  # perspective outlines
        E = np.array([np.r_[p_, q_] for _, p_, q_ in segs_drawn], float).reshape(-1, 4)
        lo, hi = np.minimum(E[:, :2], E[:, 2:]) - 1e-3, np.maximum(E[:, :2], E[:, 2:]) + 1e-3
        near = np.triu(((lo[:, None] <= hi[None]) & (lo[None] <= hi[:, None])).all(-1), 1)
        for i, j in zip(*np.nonzero(near)):                # (as above: only segments whose boxes overlap can cross)
            (b1, p1, q1), (b2, p2, q2) = segs_drawn[i], segs_drawn[j]
            if b1 is b2 or {b1.a.uid, b1.b.uid} & {b2.a.uid, b2.b.uid} or own_pi(b1, b2): continue
            if _seg_x(p1, q1, p2, q2): issues.append(f"bond {b1.a}-{b1.b} is drawn through bond {b2.a}-{b2.b}")
        boxes = [(g["box"], a) for m in self.mols for a in m.atoms for g in (a._g or [])]
        for (b1, a1), (b2, a2) in itertools.combinations(boxes, 2):
            if a1 is not a2 and b1[0] < b2[2] + 0.5 and b2[0] < b1[2] + 0.5 and b1[1] < b2[3] + 0.5 and b2[1] < b1[3] + 0.5:
                issues.append(f"labels overlap: {a1} / {a2}" + _chair_hint(a1, a2))
        def hull_gap(H1, H2):
            return min(min(_hull_dist(p, H2) for p in H1), min(_hull_dist(p, H1) for p in H2))
        glyphs = [(h, a) for m in self.mols for a in m.atoms for g in (a._g or []) for h in g["hulls"]]
        for (h1, a1), (h2, a2) in itertools.combinations(glyphs, 2):
            if a1 is a2: continue
            if norm(h1.mean(0) - h2.mean(0)) > 4 * st.size: continue
            if hull_gap(h1, h2) < 1.5: issues.append(f"labels of {a1} and {a2} are cramped (< 1.5 pt apart)" + _chair_hint(a1, a2))
        lbx = {}                                           # labels of two unbonded atoms side by side on one line, less
        for m in self.mols:                                # than a word space apart, read as one word (CH3CH3, OHS)
            for a in m.atoms:
                if a._g and not a.hidden:
                    B = np.array([g["box"] for g in a._g]); lbx[a] = (B[:, 0].min(), B[:, 1].min(), B[:, 2].max(), B[:, 3].max(), m)
        for (a1, b1), (a2, b2) in itertools.combinations(lbx.items(), 2):
            if b1[4] is not b2[4] or b1[4].find(a1, a2) is not None: continue
            if min(b1[3], b2[3]) - max(b1[1], b2[1]) < 0.6 * min(b1[3] - b1[1], b2[3] - b2[1]): continue
            gap = max(b2[0] - b1[2], b1[0] - b2[2])
            if 0 <= gap < 0.4 * st.size:
                issues.append(f"labels of {a1} and {a2} run together on one line ({gap:.1f} pt apart): they read as one; "
                              "turn one of the groups, or move the atoms apart")
        for m in self.mols:
            for a in m.atoms:
                for mk in (a._chg, a._rad):
                    if not mk: continue
                    for h, a2 in glyphs:
                        if a2 is not a and _hull_dist(mk[0], h) < mk[1] + 1.2:
                            issues.append(f"charge/radical on {a} is cramped against the label of {a2}")
        tb = []
        for t in texts_all:
            if t.get("atom"): continue
            pts = [(x, y - 0.25 * sz, x + self.F.adv(s, sz, it, bd), y + self.F.cap * sz) for s, x, y, sz, it, bd in t["runs"] if s.strip()]
            if pts: tb.append((min(p[0] for p in pts), min(p[1] for p in pts), max(p[2] for p in pts), max(p[3] for p in pts), "".join(r[0] for r in t["runs"]), t))
        texts_only = tb
        for m in self.mols:                                # a charge typed into a label is neither placed nor counted
            for a in m.atoms:
                if not a.hidden and a.drawn and re.search(r"[⊕⊖]|\^\{?\d*[+−-]", a.label or "") and \
                        (m.nbrs(a) or a.lps or a.uid in react):    # (a spectator ion's formula, Ru(bpy)3^{2+}, may carry it)
                    issues.append(f"charge written into the label '{a.label}' of {a}: set {a}.charge instead (it is placed "
                                  "clear of bonds and arrows and counted by validate())")
                if not a.hidden and a.drawn and "•" in (a.label or ""):   # (Br•, CH3•, tBuO•: a text dot, read by no export)
                    issues.append(f"radical written into the label '{a.label}' of {a}: set {a}.radical = True instead (its dot "
                                  "is placed clear of bonds and the exports read it)")
        for m in self.mols:                                # a one-bond group (Me, OMe, Ph, R) on a vertex with more bonds
            for a in m.atoms:                              # is a label on the wrong atom
                k = sum({"dash": 0.5, "dot": 0, "dative": 0}.get(b.style, 1) for b in m.bonds   # skeleton bonds: a TS's
                        if a in (b.a, b.b) and not (b.b if b.a is a else b.a).hidden)              # partial one half, an
                k = int(k) if k == int(k) else k                                                   # H-bond none
                on = (a.charge or 0) > 0 and _ucore(label_units(a.label)[0]) in ("N", "O", "S", "P", "Se")  # EtO+-H, R2NH2+
                if not a.hidden and a.label in ONE_BOND and k > 1 + on:
                    issues.append(f"{a} is labelled {a.label} but has {k} bonds: a one-bond group on the wrong atom?")
        for t in texts_all:                               # every glyph must exist in the house font (no tofu boxes)
            for r in t["runs"]:
                miss = self.F.missing(r[0])
                if miss:
                    whole = "".join(x[0] for x in t["runs"])
                    issues.append(f"text '{whole}' has characters the house font cannot draw: " + ", ".join(f"'{c}' (U+{ord(c):04X})" for c in dict.fromkeys(miss))); break
        def ov(b1, b2, pad=0.6): return b1[0] < b2[2] + pad and b2[0] < b1[2] + pad and b1[1] < b2[3] + pad and b2[1] < b1[3] + pad
        def hulls_of(runs):                                # glyph outlines of laid-out runs (pt)
            out = []
            for s_, x, y, sz, it, bd in runs:
                for ch in s_:
                    H = self.F.hull(ch, it, bd)
                    if H is not None and len(H) >= 3: out.append(H * sz + (x, y))
                    x += self.F.adv(ch, sz, it, bd)
            return out
        def gap(A, B):                                      # white between two sets of convex outlines
            if not A or not B: return 99.0
            EA = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in A]); sA = np.cumsum([0] + [len(h) for h in A[:-1]]).astype(int)
            EB = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in B]); sB = np.cumsum([0] + [len(h) for h in B[:-1]]).astype(int)
            return float(min(_polys_dist(np.vstack(A), EB, sB).min(), _polys_dist(np.vstack(B), EA, sA).min()))
        inkb = [(lambda H: (*H.min(0), *H.max(0)) if len(H) else t[:4])(np.vstack(hulls_of(t[5]["runs"]) or [np.zeros((0, 2))]))
                for t in texts_only]                       # texts by their ink, as lines are spaced (a caption under one
        for (t1, b1), (t2, b2) in itertools.combinations(zip(texts_only, inkb), 2):     # without descenders may carry a
            if ov(b1, b2): issues.append(f"texts overlap: '{t1[4]}' / '{t2[4]}'")      # superscript 0.2 em below it)
        for it in self.items:                              # a reaction arrow (placed by row() or by hand) runs through no
            if not isinstance(it, RArrow): continue        # atom label, and its outline (an equilibrium arrow's halves)
            g = self._item_geo(it); own = [t_["runs"] for t_ in g["texts"]]; QL, QP = [], []   # through no other text
            for pr in g["prims"]:
                if pr[0] not in ("line", "poly"): continue
                P = np.asarray(pr[1], float) if pr[0] == "line" else np.vstack([pr[1], pr[1][:1]]).astype(float)
                seg = np.diff(P, axis=0); Lg = np.hypot(*seg.T)
                (QL if pr[0] == "line" or len(pr[1]) != 5 else QP).extend(P[k] + seg[k] * tt for k in range(len(seg))   # (free text:
                                                                         for tt in np.linspace(0, 1, max(2, int(Lg[k] / 0.4) + 1)))  # half arrows only)
            for t in texts_all:
                if not t["runs"] or t["runs"] in own: continue
                Q = np.array(QL + QP if t.get("atom") else QP)
                if not len(Q): continue
                hs = hulls_of(t["runs"])
                if not hs: continue
                allh = np.vstack(hs)
                if (Q.max(0) < allh.min(0) - 2).any() or (Q.min(0) > allh.max(0) + 2).any(): continue
                E = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs]); s0 = np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int)
                if float(_polys_dist(Q, E, s0).min()) < st.lw / 2 + 0.5:
                    issues.append(f"a reaction arrow runs through {'the label' if t.get('atom') else 'the text'} '{''.join(r[0] for r in t['runs'])}'")
        for it in self.items:                              # a reaction arrow's text keeps clear of its shaft and head: the
            if not isinstance(it, RArrow): continue        # nearest ink at least 2.5 pt from the line's edge (capitals sit
            g = self._item_geo(it)                         # 4.6 pt off; a superscript once rode up to 1.3 pt)
            for kind, lim in (("line", 2.5), ("poly", 1.2)):   # shaft lines; heads (their barbs sit 2.75 pt off the shaft,
                segs = [np.array(pr[1], float) for pr in g["prims"] if pr[0] == kind and len(pr[1]) > 1]   # so text under
                if not segs: continue                                                                         # a head is
                E = np.vstack([np.hstack([P[:-1], P[1:]] if kind == "line" else [P, np.roll(P, -1, axis=0)]) for P in segs])  # closer)
                for t in g["texts"]:
                    H = hulls_of(t["runs"])
                    if not H: continue
                    dmin = float(_segs_dist(np.vstack(H), E).min()) - (st.lw / 2 if kind == "line" else 0.0)
                    if dmin < lim * st.bond / 14.4:
                        issues.append(f"arrow text '{''.join(r[0] for r in t['runs'])}' comes within {dmin:.1f} pt of its arrow")
        for it in self.items:                              # nor do a reaction arrow and its text run into a structure's
            if not isinstance(it, RArrow): continue        # bonds (its own reagent structures apart): 1 pt of white
            own = {id(m) for m in it._mols + getattr(it, "_bmols", [])}
            E = [(*q[i], *q[i + 1]) for m in self.mols if id(m) not in own for b in m.bonds for pr in b._prims
                 if pr[0] == "line" for q in [np.asarray(pr[1], float)] for i in range(len(q) - 1)]
            if not E: continue
            E = np.array(E); g = self._item_geo(it); Q = []
            for pr in g["prims"]:
                if pr[0] not in ("line", "poly") or len(pr[1]) < 2: continue
                P = np.asarray(pr[1], float); P = np.vstack([P, P[:1]]) if pr[0] == "poly" else P; seg = np.diff(P, axis=0)
                Q += [P[k] + seg[k] * tt for k in range(len(seg)) for tt in np.linspace(0, 1, max(2, int(np.hypot(*seg[k]) / 0.4) + 1))]
            for t in g["texts"]: Q += list(np.vstack(hulls_of(t["runs"]) or [np.zeros((0, 2))]))
            Q = np.array(Q).reshape(-1, 2)
            bb = (Q.min(0) - 3, Q.max(0) + 3) if len(Q) else None
            if bb is None: continue
            E = E[(np.maximum(E[:, 0], E[:, 2]) >= bb[0][0]) & (np.minimum(E[:, 0], E[:, 2]) <= bb[1][0])
                  & (np.maximum(E[:, 1], E[:, 3]) >= bb[0][1]) & (np.minimum(E[:, 1], E[:, 3]) <= bb[1][1])]
            if len(E) and float(_segs_dist(Q, E).min()) < st.lw + 1.0 * st.bond / 14.4:
                issues.append("a reaction arrow or its text comes within 1 pt of a bond of a structure beside it: give the "
                              "row more room (gap=) or move the structure")
        for t, ib in zip(texts_only, inkb):
            for bx, a in boxes:
                if not ov(t, bx): continue                  # boxes are only a first sieve: a minus or a dot is far smaller
                tg = hulls_of(t[5]["runs"]); lg = [h for g in (a._g or []) for h in g["hulls"]]
                if gap(tg, lg) < 0.6 * st.bond / 14.4: issues.append(f"text '{t[4]}' overlaps the label of {a}")
            H = hulls_of(t[5]["runs"]); EH = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in H]) if H else None
            sH = np.cumsum([0] + [len(h) for h in H[:-1]]).astype(int); ls = []   # the word gaps, line by line: runs
            em = max((r[3] for r in t[5]["runs"]), default=0)                       # within half an em of the run below
            for r in sorted(t[5]["runs"], key=lambda r: r[2]):                      # share its line (a script rides there)
                if ls and r[2] - ls[-1][-1][2] < 0.5 * em: ls[-1].append(r)
                else: ls.append([r])
            LB = [(*G.min(0), *G.max(0)) for G in (np.vstack(hulls_of(l) or [np.zeros((0, 2))]) for l in ls) if len(G)]
            for m, b in allb:                               # (0.6 pt of white from its glyphs' ink: the line box's leading
                for p0, p1, ex in self._bond_lines(b):      # is white, and so is the corner of a box over Ar^1's A)
                    if box_gap((*np.minimum(p0, p1), *np.maximum(p0, p1)), ib) > st.lw / 2 + 0.6 + ex + 0.01: continue   # (far)
                    if any(box_dist(p, ib) < st.lw / 2 + 0.6 + ex for p in np.linspace(p0, p1, 14)) and \
                            (EH is None or any(box_dist(p, lb) == 0 for p in np.linspace(p0, p1, 30) for lb in LB) or   # (a word gap)
                             min(float(_segs_dist(np.vstack(H), np.array([[*p0, *p1]])).min()),
                                 float(_polys_dist(np.linspace(p0, p1, 30), EH, sH).min())) < st.lw / 2 + 0.6 + ex):
                        issues.append(f"text '{t[4]}' runs into bond {b.a}-{b.b}"); break
        for m in self.mols:
            for a in m.atoms:
                for nm, t in [("charge", a._chg[2] if a._chg else None), ("radical", a._rad[2] if a._rad else None)] + \
                             [("lone pair", l.angle) for l in a.lps]:
                    if t is not None and self._in_ring(a, t): issues.append(f"{nm} on {a} is drawn inside a ring")
        onb = set()                                        # (pairs named below: an atom on a bond, and that bond's ends)
        for m in self.mols:                                # a bare vertex drawn on a bond it is not part of (a ring
            if getattr(m, "_newman", None): continue       # swung onto another): it reads as a junction of that bond
            V = [a for a in m.atoms if not a.drawn and not a.hidden and getattr(a, "_tmpl", None) != "chair"]
            if not V: continue
            P = np.array([self.P(a) for a in V]); hit = set()
            for _, b in allb:                              # (its lines as drawn: a gap where it passes behind clears it;
                if b.a.hidden or b.b.hidden: continue      # any structure's bond: a partner's end on it reads as a branch)
                for p0, p1, ex in self._bond_lines(b):
                    d_ = p1 - p0; L2 = float(d_ @ d_)
                    if L2 < 1e-9: continue
                    tt = np.clip(((P - p0) @ d_) / L2, 0, 1); D = np.hypot(*(P - (p0 + tt[:, None] * d_)).T) / st.bond
                    for k in np.nonzero(D < 0.15)[0]:
                        if V[k] in (b.a, b.b) or V[k].uid in hit: continue
                        hit.add(V[k].uid); onb |= {(V[k].uid, b.a.uid), (V[k].uid, b.b.uid)}
                        issues.append(f"{V[k]} lies on bond {b.a}-{b.b} ({D[k]:.2f} BU from it): move one of them")
        for m in self.mols:                                # a bond's bare end nearly touching an atom it is not bonded to,
            if getattr(m, "_newman", None): continue       # nor bonded to one atom with, reads as bonded to it (humulene's
            A = [a for a in m.atoms if not a.hidden and not getattr(a, "_tmpl", None)]   # methyls in its ring; two ring
            PA = [self.P(a) for a in A]                    # corners read apart, and a chair, cage or Newman drawn in
            for (a, pa), (c, pc) in itertools.combinations(zip(A, PA), 2):   # perspective sets atoms close by design;
                d = norm(pa - pc) / st.bond                # one already named on the other's bond is not named again)
                if d >= TOUCH or (a.uid, c.uid) in onb or (c.uid, a.uid) in onb: continue
                na, nc = m.nbrs(a), m.nbrs(c)
                if not any(len(n) == 1 and not x.drawn for x, n in ((a, na), (c, nc))): continue
                if c not in na and not any(x in nc for x in na):
                    issues.append(f"{a} and {c} are not bonded but drawn {d:.2f} BU apart, where they read as touching: "
                                  f"turn one of their groups away")
        for m, b in allb:
            for bx, a in boxes:
                if a in (b.a, b.b): continue
                for p0, p1, ex in self._bond_lines(b):
                    if box_gap((*np.minimum(p0, p1), *np.maximum(p0, p1)), bx) > st.margin + 1.0 + ex + 0.01: continue   # (far)
                    pts = np.linspace(p0, p1, 24); d = min(box_dist(p, bx) for p in pts)
                    if d >= st.margin + 1.0 + ex: continue      # near: the white between the line and the letters
                    hs = [h for g in (a._g or []) for h in g["hulls"]]   # themselves, at least a bond end's own margin
                    if d < 1.0 + ex or (hs and min(_hull_dist(p, h) for p in pts for h in hs) - st.lw / 2 - ex < st.margin):
                        issues.append(f"bond {b.a}-{b.b} runs into label {a}"); break   # (less reads as touching: OTBS|)
        VV = [V for mv in self.mols for V in mv.atoms if not V.drawn and not V.hidden and mv.nbrs(V)]   # a bare vertex less
        VP = np.array([self.P(V) for V in VV]).reshape(-1, 2)  # than 1.8 margins from a label it is not bonded to stands
        for bx, L in boxes:                                    # where a bond to that label would end, and reads as bonded
            if L.hidden or not len(VP): continue               # to it (a ring's corner over the P of a PPh3; 3 pt is clear)
            near = np.hypot(np.maximum(np.maximum(bx[0] - VP[:, 0], VP[:, 0] - bx[2]), 0),
                            np.maximum(np.maximum(bx[1] - VP[:, 1], VP[:, 1] - bx[3]), 0)) < 2 * st.margin + st.lw
            for k in np.nonzero(near)[0]:
                if VV[k] in L.mol.nbrs(L): continue
                d = min(_hull_dist(VP[k], h) for g in L._g for h in g["hulls"]) - st.lw / 2
                if st.margin <= d < 1.8 * st.margin:
                    issues.append(f"a bond ends {math.floor(d * 10) / 10:.1f} pt from the label of {L} at {VV[k]}, where it reads as bonded to it "
                                  f"(keep {1.8 * st.margin:.1f} pt): turn that branch, or move the label")
        for m, b in allb:                                  # a dashed or dotted bond ends where a solid one would at its
            if b.style not in ("dash", "dot"): continue    # own atoms' labels (no dot touching the H of N-H...Cl)
            for a, o in ((b.a, b.b), (b.b, b.a)):
                if not (a.drawn and not a.hidden and a._g): continue
                u = unit(self.P(o) - self.P(a))
                for pr in b._prims:
                    if pr[0] != "line" or len(pr[1]) != 2: continue
                    e = min(pr[1][0], pr[1][-1], key=lambda x: norm(np.asarray(x) - self.P(a)))
                    cap = pr[2] / 2 if pr[5:6] == ("round",) else 0.0
                    if float((np.asarray(e, float) - self.P(a)) @ u) - cap < self._exit(a, u) - 0.3:
                        issues.append(f"the {'dotted' if b.style == 'dot' else 'dashed'} bond {b.a}-{b.b} runs into label {a}: "
                                      f"it should end where a solid bond would"); break
        for m in self.mols:
            for a in m.atoms:
                marks = [(c, st.lp_r) for _, c, d1, d2 in a._lp] + [(mk[0], mk[1]) for mk in (a._chg, a._rad) if mk]
                for c, r in marks:
                    for _, b in allb:
                        for p0, p1, ex in self._bond_lines(b):
                            if min(norm(p - c) for p in np.linspace(p0, p1, 16)) < r + 0.6 + ex:
                                issues.append(f"mark on {a} touches bond {b.a}-{b.b}")
                    for bx, a2 in boxes:
                        if box_dist(c, bx) < r + 0.3 and a2 is not a: issues.append(f"mark on {a} touches label {a2}")
                own = [h for g in (a._g or [])[1:] for h in g["hulls"]]    # a charge or radical on its own label's other
                for c, r in marks[len(a._lp):]:                            # letters (the H of OH2, a stacked Me)
                    if own and min(_hull_dist(c, h) for h in own) < r + 0.3: issues.append(f"mark on {a} touches its own label's letters")
        for pt in self.pointers:                           # a pointer's arrows run clear of bonds and labels to their target
            g = self._ptr_geo(pt); Q = []
            for pr in g["prims"]:
                P = np.asarray(pr[1], float)
                if pr[0] == "line":
                    seg = np.diff(P, axis=0); Lg = np.hypot(*seg.T)
                    Q += [P[k] + seg[k] * t for k in range(len(seg)) for t in np.linspace(0, 1, max(2, int(Lg[k] / 0.4) + 1))]
                elif pr[0] == "poly": Q += list(P)
            if not Q: continue
            Q = np.array(Q); tname = ", ".join(str(t) for t in pt.targets)
            for m, b in allb:
                for p0, p1, ex in self._bond_lines(b):
                    if float(_segs_dist(Q, np.array([[*p0, *p1]])).min()) < st.lw + ex + 0.6:
                        issues.append(f"the pointer to {tname} runs into bond {b.a}-{b.b} (give it another side)"); break
            for m in self.mols:
                for a in m.atoms:
                    hs = [h for x in (a._g or []) for h in x["hulls"]]
                    if not hs or a in pt.targets: continue
                    E = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs]); s0 = np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int)
                    if float(_polys_dist(Q, E, s0).min()) < st.lw / 2 + 0.8:
                        issues.append(f"the pointer to {tname} runs through the label of {a} (give it another side)")
            heads = [np.asarray(pr[1], float)[0] for pr in g["prims"] if pr[0] == "poly"]
            for t, tip in zip(pt.targets, heads):          # each arrow ends at its target
                if isinstance(t, Atom) and t.drawn and t._g:
                    hs = [h for x in t._g for h in x["hulls"]]; E = np.vstack([np.hstack([h, np.roll(h, -1, axis=0)]) for h in hs])
                    miss = float(_polys_dist(tip[None], E, np.cumsum([0] + [len(h) for h in hs[:-1]]).astype(int)).min()) - 4.0
                elif isinstance(t, Atom): miss = norm(tip - self.P(t)) - 0.95 * st.bond
                elif isinstance(t, Mid): miss = norm(tip - self._pt(t)) - 4.0
                else: miss = float(_segs_dist(tip[None], np.array([[*self.P(t[0]), *self.P(t[1])]])).min()) - 6.0
                if miss > 0: issues.append(f"the pointer to {t} stops {miss:.1f} pt short of it")
            own = {id(m) for m in pt.mols()}
            for t in g["texts"]:                           # its note is not taken for another item's: not over a reaction
                nb = t["box"]; note = "".join(r[0] for r in t["runs"])   # arrow (where it reads as a condition), nor on
                for it in self.items:                                     # another structure
                    if not isinstance(it, RArrow) or it.vertical: continue
                    gi = self._item_geo(it); yy = it.y
                    P = np.array([q for pr in gi["prims"] if pr[0] in ("line", "poly") for q in np.asarray(pr[1], float).reshape(-1, 2)])
                    x0, x1 = P[:, 0].min(), P[:, 0].max(); up = nb[1] >= yy
                    between = any(min(nb[2], tb[2]) > max(nb[0], tb[0]) and (yy <= tb[1] and tb[3] <= nb[1] + 1.0 if up else nb[3] - 1.0 <= tb[1] and tb[3] <= yy)
                                  for tb in (t_["box"] for t_ in gi["texts"]))       # (the arrow's own text between them: no)
                    if not between and min(nb[2], x1) - max(nb[0], x0) > 0.3 * (nb[2] - nb[0]) and min(abs(nb[1] - yy), abs(nb[3] - yy)) < 1.2 * st.bond:
                        issues.append(f"the note '{note}' stands over a reaction arrow, where it reads as a condition: declare the "
                                      "pointer before the row() that places its structure, or give it another side")
                for m in self.mols:
                    if id(m) not in own and box_gap(nb, self._mol_box(m, curlies=False, prep=False)) < 0.15 * st.bond:
                        issues.append(f"the note '{note}' runs into another structure ({m.atoms[0]}...): give it another side")
        clear = self.TEXT_CLEAR * st.bond / 14.4           # free text keeps a third of a bond from structures it is not
        def mol_ink(m):                                    # part of (a note under the F of a neighbour's aryl reads as
            L = [[*p0, *p1] for b in m.bonds for p0, p1, ex in self._bond_lines(b)]                                  # its)
            for e in getattr(self, "extras", []):          # (orbital lobes drawn on it are its ink too)
                if e[0] == "orbital" and e[1].mol is m:
                    for q in self._orbital_prims(e):
                        if q[0] == "orb": P = np.asarray(q[1], float); L += [[*P[i], *P[i + 1]] for i in range(len(P) - 1)]
            L = np.array(L, float).reshape(-1, 4)
            return L, [h for a in m.atoms if a.drawn and not a.hidden for g in (a._g or []) for h in g["hulls"]]
        inks = {id(m): mol_ink(m) for m in self.mols}; mbox = {id(m): self._mol_box(m, curlies=False, prep=False) for m in self.mols}
        def near(runs, own, what, txt):
            hs = hulls_of(runs)
            if not hs: return
            HP = np.vstack(hs); bx = (*HP.min(0), *HP.max(0))
            for m in self.mols:
                if id(m) in own or box_gap(bx, mbox[id(m)]) > clear: continue
                L, LH = inks[id(m)]
                d = min([float(_segs_dist(HP, L).min()) - st.lw / 2] if len(L) else [99.0])
                if LH: d = min(d, gap(hs, LH))
                if d < clear - 0.25:
                    issues.append(f"the {what} '{' '.join(str(txt).split())}' comes within {max(d, 0):.1f} pt of {m.atoms[0]}...'s "
                                  f"structure (keep {clear:.0f} pt): move it, or give it another side"); return
        for t in texts_all:                                # (as drawn) a pointer's note: clear of all ink, its own
            if t.get("note") is not None: near(t["runs"], set(), "note", t["note"].text)          # structure's too; a
            elif t.get("cap") is not None:                                                         # caption: of the
                cp = t["cap"]; near(t["runs"], {id(x) for x in (cp[0] if isinstance(cp[0], (tuple, list)) else (cp[0],))},   # ones
                                    "caption", cp[1])                                              # it is not under; free
            elif t.get("free") is not None and t["free"].strip() not in ("+", "⊕", "⊖"):            # text (not a + between
                near(t["runs"], set(), "text", t["free"])                                          # structures): of all
        for cp in self.captions:                           # a caption declared after the row() that places its structures
            if cp[4] is None or cp[4] != cp[3]: continue   # stands on the row's line unspaced: named where it comes closer
            own = {id(m) for m in self._cmem(cp)}; mine = [t for t in texts_only if t[5].get("cap") is cp]   # than the row
            if any(min(t[3], u[3]) > max(t[1], u[1]) and max(u[0] - t[2], t[0] - u[2]) < self.CAP_SEP * st.bond   # keeps
                   for t in mine for u in texts_only if u[5].get("cap") is not cp) or \
                    any(box_gap(t[:4], mbox[id(m)]) < 0.4 * st.bond for t in mine for m in self.mols if id(m) not in own):
                issues.append(f"the caption '{mine[0][4]}' is declared after the row() that places its structure, so the row "
                              "did not space it: declare captions before row()")
        self._drawn = True                                 # frames round items (measured as drawn): apart, as a row laid
        try: frs = [(ex, np.array(self._frame_prims(ex, [])[0][1])) for ex in self.extras if ex[0] == "frame" and ex[1]]
        finally: self._drawn = False                       # out under a framed one keeps them when they are declared by
        nm = lambda e: f"frame {e[3]}" if e[3] else "a frame"                                   # then, or nested
        rw = lambda e: {getattr(self, "_inrow", {}).get(id(o)) for i in e[1] if not isinstance(i, str)
                        for o in (i.mols if isinstance(i, Group) else [i])} - {None}
        for (e1, P1), (e2, P2) in itertools.combinations(frs, 2):
            b1, b2 = (*P1.min(0), *P1.max(0)), (*P2.min(0), *P2.max(0))
            if any(o[0] <= i[0] and o[1] <= i[1] and i[2] <= o[2] and i[3] <= o[3] for o, i in ((b1, b2), (b2, b1))): continue
            if box_gap(b1, b2) < 0.4 * st.bond:
                issues.append(f"{nm(e1)} and {nm(e2)} come within {max(box_gap(b1, b2), 0):.1f} pt of each other: " + (
                    "side by side in one row, they need a wider gap=" if rw(e1) & rw(e2) else
                    "declare a frame before the row() that lays out its items (frame(items), then row(items, under=...); "
                    "for flow() rows, frame the rows it returned, then call flow() again on the same list)"))
        issues += self._arrow_issues(); notes += self._arrow_notes
        issues += self._head_issues()
        issues += self._profile_issues()
        issues += self._fragment_issues()
        metals = METALS | {"Tc", "L"}                     # (the one metal list: a ZrCl4 or a cis-ScCl2 is a metal centre too)
        for m in self.mols:
            for a in m.atoms:
                el = re.sub(r"[^A-Za-z].*", "", label_units(a.label)[0]) if a.drawn else "C"
                nb = m.nbrs(a)
                if getattr(a, "_tmpl", None) == "cage" and len(nb) >= 2:       # a cage in perspective: still no near-overlap
                    ds = sorted(ang(n.xy - a.xy) % 360 for n in nb)
                    gp = min(((ds[(i + 1) % len(ds)] - ds[i]) % 360) for i in range(len(ds)))
                    if gp < 25: issues.append(f"bonds at {a} only {gp:.0f} deg apart")
                if getattr(a, "_tmpl", None) == "chair" and len(nb) >= 3:      # perspective template: still no near-overlap
                    ds = sorted(ang(n.xy - a.xy) % 360 for n in nb)
                    gp = min(((ds[(i + 1) % len(ds)] - ds[i]) % 360) for i in range(len(ds)))
                    if gp < 40: issues.append(f"bonds at {a} only {gp:.0f} deg apart (on a chair, use the axial and equatorial directions from chair())")
                if el in metals or len(nb) < 2 or getattr(a, "_tmpl", None): continue
                nbs = sorted(nb, key=lambda n: ang(n.xy - a.xy) % 360); ds = [ang(n.xy - a.xy) % 360 for n in nbs]
                gaps = [((ds[(i + 1) % len(ds)] - ds[i]) % 360) for i in range(len(ds))]
                tsb = [m.find(a, n).style in ("dash", "dot") for n in nbs]   # two bonds forming or breaking in a cyclic TS
                if len(nbs) >= 4 and all(m.ring_of(m.find(a, n)) for n in nbs): tsb = [True] * len(nbs)   # (four ring
                close = [g for i, g in enumerate(gaps) if g < (30 if tsb[i] and tsb[(i + 1) % len(ds)] else 55)]   # bonds
                # at one atom: the rings' polygons set the gaps, 36 deg in an angular triquinane)
                if close: issues.append(f"bonds at {a} only {min(close):.0f} deg apart")   # a 3- or 4-ring: 30 deg will do
                inring = any(m.ring_of(b, 12) for b in m.bonds if a in (b.a, b.b))     # (a medium ring's too: humulene)
                lop = m._lopsided(a)                       # a T; or any three plain bonds off 120 by more than 15 deg (a C=O
                uneven = not (lop or inring or a.lps) and len(nb) == 3 and m._elem(a) in m.TRIG and not all(   # at 90/135/
                    105 <= g <= 135 for g in gaps) and all(m.find(a, n).style == "plain" for n in nb) and not any(   # 135; not
                    e[0] == "orbital" and e[1] is a for e in self.extras) and not any(   # a centre drawn with its lone pair,
                    m.ring_of(m.find(a, n), len(m.atoms)) for n in nb)     # four ways round, nor a macrocycle's corner)
                if lop or uneven:
                    gs = sorted(gaps); shape = "make a T" if lop and gs[0] >= 80 and gs[2] <= 190 else "are spread unevenly"
                    hint = ""
                    if lop:                                # (an H it had in another step of this Scene bonded to a
                        hs = {h.uid for m2 in self.mols if m2 is not m for a2 in m2.atoms if a2.uid == a.uid   # partner
                              for h in m2.nbrs(a2) if m2._elem(h) == "H"} - {n.uid for n in nb}   # there: unbond()+
                        gone = any(x.uid in hs and any(n.uid != a.uid for n in m2.nbrs(x))       # join() and transfer()
                                   for m2 in self.mols for x in m2.atoms)                        # leave the centre as drawn)
                        hint = (" (its H went to a partner: in that step, m.merge(m.release(H, centre)) then m.join(partner, "
                                "H) redraws the centre)" if gone else " (release() redraws a centre it leaves like this)")
                    opened = [n for n in nb if not m.ring_of(m.find(a, n)) and any(   # a ring another step has, opened here
                        m2.ring_of(m2.find(a2, n2)) for m2 in self.mols if m2 is not m for a2 in m2.atoms if a2.uid == a.uid
                        for n2 in m2.nbrs(a2) if n2.uid == n.uid)]          # by unbond(): release() refuses a ring bond
                    if opened:                             # the turns that spread it: one branch, or two (the third
                        dirs_ = {n.uid: ang(n.xy - a.xy) for n in nb}                          # stays), the smallest
                        def even_(t):                                                          # first
                            v = sorted(t.values()); return all(105 <= (v[(k + 1) % 3] - v[k]) % 360 <= 135 for k in range(3))
                        def turn_(n, to): return 15 * round(adiff(to, dirs_[n.uid]) / 15)
                        best = None
                        for n in nb:
                            for d_ in range(-180, 181, 15):
                                t = dict(dirs_); t[n.uid] += d_
                                if d_ and even_(t) and (best is None or (len(m.branch(n, a)), abs(d_)) < best[0]):
                                    best = ((len(m.branch(n, a)), abs(d_)), [(n, d_)])
                        if best is None:
                            for k_ in nb:                  # k_ stays; the other two go 120 deg either side of it
                                mv = [n for n in nb if n is not k_]
                                for sg in (1, -1):
                                    tw = [(n, turn_(n, dirs_[k_.uid] + sg * (120 if q == 0 else -120))) for q, n in enumerate(mv)]
                                    cost = (sum(len(m.branch(n, a)) for n, _ in tw), sum(abs(d_) for _, d_ in tw))
                                    if best is None or cost < best[0]: best = (cost, [x for x in tw if x[1]])
                        if best and best[1]:               # (a is in no ring here, so swing() turns any branch)
                            hint = (" (a ring opened with unbond() keeps its ring angle here: " + " and ".join(
                                f"swing({n!r}, {a!r}, {d_:g})" for n, d_ in best[1]) + (" turns that branch" if len(best[1]) == 1
                                else " turn those branches") + " out; release() does not break ring bonds)")
                    (notes if uneven and gs[0] >= 95 and gs[2] <= 145 and (near_react(a) or getattr(a, "deliberate", False))
                     else issues).append(f"the three bonds at {a} {shape} ({', '.join(f'{g:.0f}' for g in gs)} deg): draw a "
                                         f"three-bond centre with its bonds 120 deg apart" + hint)
                if len(nb) == 2 and not inring and not any(e[0] == "orbital" and e[1] is a for e in self.extras):
                    # (an orbital picture's frame is in perspective: R2C: as 60 deg)
                    th = min(gaps); bs_ = [m.find(a, n) for n in nbs]; bo_ = sorted(b_.order for b_ in bs_)
                    dip = all(any(n.uid in k for k in forming) for n in nbs)   # a 1,3-dipole drawn bent for its
                    if all(b_.style in ("plain", "bold") for b_ in bs_) and (bo_ == [2, 2] or bo_[-1] == 3) and th < 172 and not dip:
                        issues.append(f"{a} has {'a triple bond' if bo_[-1] == 3 else 'two double bonds'}: an sp centre is "
                                      f"straight (180 deg), drawn at {th:.0f} deg; turn one side through to 180 (swing())")
                    elif not (110 <= th <= 130 or th >= 172 or getattr(a, "_opened", False) or any(m.ring_of(b_, len(m.atoms)) for b_ in bs_)):   # (or a macrocycle's)
                        (notes if (100 <= th <= 140 and near_react(a)) else issues).append(f"bond angle at {a} is {th:.0f} deg (use 120 or 180)")
                    elif (th >= 172 and not a.drawn and bo_ == [1, 1] and not (a.charge or a.radical) and
                          bs_[0].style == bs_[1].style and bs_[0].style not in ("wedge", "hash", "wavy")):
                        # (a bare vertex between two like single or partial bonds in a line: nothing shows it is there)
                        issues.append(f"{a} is a bare vertex between two bonds in a straight line, so it reads as one bond "
                                      "(as in a transition state's C): label it or draw its other groups")
        for m in self.mols:
            for a in m.atoms:
                el = re.sub(r"[^A-Za-z].*", "", label_units(a.label)[0]) if a.drawn else "C"
                if el in metals or getattr(a, "_tmpl", None): continue
                rb = [b for b in m.bonds if a in (b.a, b.b) and m.ring_of(b)]
                if len(rb) != 2: continue
                ex = [n for n in m.nbrs(a) if not any(n in (b.a, b.b) for b in rb)]
                r1, r2 = [ang((b.b if b.a is a else b.a).xy - a.xy) for b in rb]
                bis = ang(-(dirv(r1) + dirv(r2))) if norm(dirv(r1) + dirv(r2)) > 1e-6 else None
                if bis is None: continue
                cen = np.mean([x.xy for x in m.ring_of(rb[0])], axis=0)   # (away from the ring's centre: at a reflex
                if float(dirv(bis) @ (cen - a.xy)) > 0: bis = bis + 180     # vertex the bonds' sum points outwards)
                dev = abs(adiff(ang(ex[0].xy - a.xy), bis)) if len(ex) == 1 else 0
                gem_ok = (not a.drawn) and sum(b.order for b in m.bonds if a in (b.a, b.b)) + abs(a.charge) + a.radical < 4
                delib = getattr(a, "deliberate", False) or any(getattr(e, "deliberate", False) for e in ex)
                bucket = notes if ((near_react(a) and dev <= 35) or delib) else issues    # >35 deg only if marked deliberate
                if len(ex) == 1 and dev > 12 and not (gem_ok and abs(dev - 30) <= 12):
                    bucket.append(f"substituent {ex[0]} on ring atom {a} is {abs(adiff(ang(ex[0].xy - a.xy), bis)):.0f} deg off the exterior bisector")
                if len(ex) == 2:
                    d1, d2 = sorted(adiff(ang(e.xy - a.xy), bis) for e in ex)
                    if abs(d1 + d2) > 12: bucket.append(f"gem substituents on {a} not symmetric about the exterior bisector")
            for a in m.atoms:
                sb = [b for b in m.bonds if b.a is a and b.style in ("wedge", "hash")]
                if not sb or (a.drawn and re.sub(r"[^A-Za-z].*", "", label_units(a.label)[0]) in metals): continue   # (a
                plain = [b for b in m.bonds if a in (b.a, b.b) and b not in sb and b.style not in ("dash", "dot")]   # metal's
                # wedges show the perspective of its square plane or octahedron, not a stereocentre)
                if len(sb) + len(plain) == 3 and (not a.drawn or a.label == "C") and (a.charge > 0 or a.radical) and \
                        not any(e[0] == "orbital" and e[1] is a for e in getattr(self, "extras", [])):   # (its p orbital
                                                                                                          # drawn: perspective)
                    notes.append(f"{sb[0].style} at {a}: a three-coordinate {'cation' if a.charge > 0 else 'radical'} is "
                                 f"planar and keeps no configuration (attack on either face racemises, as in SN1): draw its bonds plain")
                if len(sb) + len(plain) == 4 and len(plain) == 3:
                    ds = sorted(ang((b.b if b.a is a else b.a).xy - a.xy) % 360 for b in plain)
                    gaps = [((ds[(i + 1) % 3] - ds[i]) % 360) for i in range(3)]
                    if max(gaps) >= 180 and not any(m.ring_of(b, 3) for b in plain):   # (a three-membered ring's 60 deg
                        issues.append(f"stereo at {a} is ambiguous: its three plain bonds lie within 180 deg")   # forces it)
                if len(sb) >= 2 and len(plain) + len(sb) == 4:
                    ds = [ang(b.b.xy - a.xy) for b in sb]
                    if any(abs(abs(adiff(x, y)) - 180) < 15 for x, y in itertools.combinations(ds, 2)) and len({b.style for b in sb}) == 1:
                        issues.append(f"stereo at {a}: two {sb[0].style}s drawn opposite each other")
                for b in sb:
                    if getattr(b.a, "_tmpl", None) == "cage" and getattr(b.b, "_tmpl", None) == "cage": continue
                    if not m.ring_of(b) and all(m.ring_of(x) for x in m.bonds if b.a in (x.a, x.b) and x is not b): continue
                                                    # (a ring atom's one bond out: a steroid's C17 side chain)
                    if len(m.nbrs(b.b)) >= 3 and any(x.a is b.b and x.style in ("wedge", "hash") for x in m.bonds):
                        notes.append(f"{b.style} {b.a}-{b.b} joins two stereocentres (IUPAC prefers wedges on exocyclic bonds)")
            orb = {id(e[1]) for e in getattr(self, "extras", []) if e[0] == "orbital"}
            for b in m.bonds:
                if getattr(b.a, "_tmpl", None) == "persp": continue           # a perspective ring's near edges: depth, not stereo
                if id(b.a) in orb: continue                                    # an orbital picture's sigma frame in perspective
                if getattr(b.a, "_tmpl", None) == "cage" and getattr(b.b, "_tmpl", None) == "cage": continue   # a pinned
                                                                               # cage's front edge, drawn as a wedge: depth
                if b.style in ("wedge", "hash") and len(m.nbrs(b.a)) < 3 and not (b.a.drawn and re.sub(r"[^A-Za-z].*", "", label_units(b.a.label)[0]) in metals):
                    issues.append(f"{b.style} {b.a}-{b.b} starts at {b.a}, which is not a stereocentre (narrow end goes on the stereocentre)")
        for m in self.mols:                                # a substituent inside its own ring; a cumulated C=C=C in a small one
            if getattr(m, "_newman", None): continue
            for a in m.atoms:
                if a.hidden or getattr(a, "_tmpl", None): continue
                rs = [r for r in (m.ring_of(m.find(a, n)) for n in m.nbrs(a)) if r]
                for x in m.nbrs(a):
                    if x.hidden or getattr(x, "_tmpl", None) or m.find(a, x).style != "plain" or m.ring_of(m.find(a, x), 12):
                        continue                           # (a steroid's fusion H on a short wedge or hash stands in a ring)
                    r = next((r for r in rs if x not in r and _mpath.Path([y.xy for y in r]).contains_point(x.xy)), None)
                    if r: issues.append(f"{x} on {a} is drawn inside its own {len(r)}-membered ring: put it outside")
                db = [b for b in m.bonds if a in (b.a, b.b) and b.order == 2 and b.style in ("plain", "bold") and m.ring_of(b)]
                if len(db) >= 2:
                    n_ = min(len(m.ring_of(b)) for b in db)
                    (notes if getattr(a, "deliberate", False) else issues).append(
                        f"{a} has two double bonds in a {n_}-membered ring: a cumulated diene (C=C=C) cannot bend into a "
                        f"ring this small; check the bond orders (deliberate=True on the atom for a strained cyclic allene)")
        for m in self.mols:
            for h in m.atoms:
                if h.label != "H" or len(m.nbrs(h)) != 1: continue
                x = m.nbrs(h)[0]; others = [n for n in m.nbrs(x) + m.nbrs(getattr(x, "_newman_pair", x)) if n is not h]   # (a
                if getattr(x, "_ax", None) is not None and abs((ang(h.xy - x.xy) - x._ax + 180) % 360 - 180) < 1: continue
                # (a chair's axial H stands where the chair puts it, beside the far ring atoms in projection only)
                # Newman projection's other carbon too: its groups stand beside these by design, eclipsed)
                near = [y for y in m.atoms if y is not h and y is not x and y not in m.nbrs(h) and not y.hidden   # (its own structure:
                        and y not in others and norm(y.xy - h.xy) < 0.85              # a neighbour in the row is spacing)
                        and not (isinstance(y, Atom) and y.label == "H")]
                # (its parent's own neighbours are the bond-angle rule's business: a short fusion H in its free sector
                # stands 0.85 BU from them by geometry)
                if near: issues.append(f"H on {x} points into the structure (near {near[0]})")
        if self.curlies:                                   # P1-5: explicit X-H that nothing uses (standard depiction is OH, NH2)
            here = {id(y) for c in self.curlies for x in (c.src, c.dst) for y in self._xatoms(x)}
            anywhere = {y.uid for c in self.curlies for x in (c.src, c.dst) for y in self._xatoms(x)}
            for m in self.mols:
                stepm = any(id(a) in here for a in m.atoms); tid = None
                for X in m.atoms:
                    if not X.drawn or X.hidden or re.search(r"[_^<]", X.label): continue
                    if label_units(X.label)[0] not in ("O", "N", "S", "P", "Se"): continue   # (N3 is no single atom)
                    hs = [h for h in m.nbrs(X) if h.label == "H" and len(m.nbrs(h)) == 1]
                    if not hs or any(id(h) in here for h in hs) or getattr(X, "deliberate", False) or any(getattr(h, "deliberate", False) for h in hs): continue
                    if stepm and any(h.uid in anywhere for h in hs): continue        # the H is used in another step
                    if tid is None: c = m.copy(keep_lps=True).tidy(); tid = {a.uid: len(c.nbrs(a)) for a in c.atoms}
                    if tid.get(X.uid) == len(m.nbrs(X)): continue          # only where tidy() folds it (not HO-H+ ...)
                    notes.append(f"explicit H on {X!r} with no arrow on it: fold it into the label (Mol.tidy()) unless it is shown on purpose")
        val = {e: _VAL[e] for e in _VE}                # the elements whose valence check() reads (_VAL, _VE: _chem.py)
        orb = {id(e[1]) for e in getattr(self, "extras", []) if e[0] == "orbital"}
        subs = _label_subs
        for m in self.mols:
            for a in m.atoms:
                if a.hidden or not a.drawn or re.search(r"[_^<]", a.label): continue
                if not (m.nbrs(a) or a.lps or a.charge or a.radical): continue
                u = label_units(a.label)
                if len(u) < 2: continue
                u0 = re.sub(r"\d+'*$", "", u[0]); u0b = re.sub(r"^(?:tert|sec|iso|t|i|n|s|c)(?=[A-Z])", "", u0)
                het = [x for x in (re.sub(r"\d+'*$", "", y) for y in u[1:]) if x in HETMET]
                if a.label in ("OC", "ON", "SC") and any(re.sub(r"[^A-Za-z].*", "", n.label) in METALS for n in m.nbrs(a)):
                    issues.append(f"label '{a.label}' on {a} is anchored on its {a.label[0]}, but a carbonyl, nitrosyl or thiocarbonyl "
                                  f"binds the metal through {a.label[1]}: write '{a.label[::-1]}' (the engine flips it to read {a.label} on the left)")
                if (u0 == "H" or u0b in ABBR) and het and (m.nbrs(a) or a.lps or a.uid in react):   # (a spectator ion
                                                                    # with only its charge, HSO4-, reads as typed: no anchor in play)
                    issues.append(f"label '{a.label}' on {a} is anchored on '{u0}', so its bonds, charges and lone pairs attach "
                                  f"there and not to {het[0]}: write the {het[0]} first (the engine flips it to read correctly)")
        pz = {id(e[1]): 1 for e in getattr(self, "extras", []) if e[0] == "orbital" and e[2] == "p"}   # a p orbital drawn
        for m in self.mols:                                                     # on an atom is its pi bond (C=O as lobes)
            for a in m.atoms:
                if a.hidden or not a.label or getattr(a, "generic", False): continue
                u = label_units(a.label) if not re.search(r"[_^<]", a.label) else ["?"]
                el = re.sub(r"\d", "", u[0]); hs = 0
                if el not in val: continue
                if not m.nbrs(a) and not a.charge and len(u) > 1 and label_mol(_QSIGN.sub("", _lone_label(m, a)), 0, _label_q(a, a.label)) is not None:
                    continue                                   # (a lone species the reader fills: Bu4NF, NH4Cl are salts)
                bo = sum({"dative": 0, "dash": 0, "dot": 0}.get(b.style, 1.5 if b.style == "partial" else b.order)
                         for b in m.bonds if a in (b.a, b.b))   # a dashed bond is
                                                                       # a partial one (a transition state's), not a full bond
                if len(u) >= 2:
                    hs = subs(u, sum(b.order for b in m.bonds if a in (b.a, b.b)),
                              (a.charge or 0) > 0 or any(re.sub(r"[^A-Za-z].*", "", n.label) in METALS for n in m.nbrs(a)))
                    if hs is None: continue
                if any(re.sub(r"[^A-Za-z].*", "", n.label) in (METALS - {"B"}) | {"L"} for n in m.nbrs(a)): continue
                if re.fullmatch(r"[A-Z][a-z]?\d+", u[0]): continue   # N2Cl, N3: the anchor is several atoms (an ion pair)
                v = val[el] + (a.charge if el in ("N", "O", "S", "Se", "Te", "P", "As", "F", "Cl", "Br", "I") else -a.charge
                               if el in ("B", "Al") else -abs(a.charge)) - (1 if a.radical else 0)   # R2Cl+ two bonds, BH4- four
                if el in ("C", "Si", "Ge", "Sn"): v -= 2 * max(0, len(a.lps) + bool(getattr(a, "ambi", False)) - (1 if a.charge < 0 else 0))   # a
                                                                       # carbene's pair (:CH2, :CCl2, or its + -)
                xn = 2 * max(0, len(a.lps) - 1 + a.charge) if el in ("N", "P") else 0   # a nitrene's pair (R-N with two;
                if xn and bo + hs == v - xn: v -= xn                                   # a stray pair is the pair check's)
                plain = not any(b.style in ("dative", "dash", "dot", "partial") for b in m.bonds if a in (b.a, b.b)) and id(a) not in orb
                if a.drawn and a.lps and el != "H" and plain:   # the drawn pairs fit the electrons left by bonds and charge
                    room = _VE[el] - a.charge - (1 if a.radical else 0) - (bo + hs)
                    if 2 * len(a.lps) > room:
                        issues.append(f"{a} has {len(a.lps)} lone pair{'s' * (len(a.lps) > 1)} drawn, but its bonds and charge "
                                      f"leave room for {max(0, room) // 2}: one is on the wrong atom")
                if el == "C" and not a.drawn:
                    h0 = getattr(a, "_h0", None)             # its H count from the SMILES, while bonds and charge are as there
                    if bo > v:
                        issues.append(f"carbon {a} has {bo:g} bonds (max {v} with charge/radical)" if not a.lps else
                                      f"lone pair on {a}, which has {bo:g} bonds: no room for it (a carbanion needs its charge)")
                    elif h0 is not None and h0[1:] == (bo, a.charge) and (a.lps or a.radical) and bo + h0[0] > v and plain:
                        k = "lone pair" if a.lps else "radical"
                        issues.append(f"{k} on {a}: its bonds and its {h0[0]} H (from the SMILES) leave no room for it; it is on "
                                      f"the wrong atom, or write the {'carbanion or carbene' if a.lps else 'radical'} in the SMILES "
                                      f"({'[CH-], [C]' if a.lps else '[CH], [C]'})")
                elif bo + hs != v and not (el in ("S", "P", "Se", "Te", "As") and bo + hs > v) and bo + hs + pz.get(id(a), 0) != v and \
                        not (el in ("Si", "Ge", "Sn") and a.charge < 0 and bo + hs == val[el] - a.charge) and \
                        not (el in ("Ge", "Sn") and not a.charge and bo + hs == 2) and \
                        not (el in ("Cl", "Br", "I") and a.charge == 1 and bo + hs == 0) and \
                        not (el in ("Cl", "Br", "I") and bo + hs > v and (bo + hs - v) % 2 == 0) and \
                        all(abs(bo + hs + t * sum(1 for b in m.bonds if a in (b.a, b.b) and b.style in ("dash", "dot")) - v) > 1e-6
                            for t in (0.5, 1)):                # partial bonds: a transition state's halves (B in a four-centred
                                                               # TS, the H of O...H...A), or coordination either way (O...Li);
                                                               # a halogen by twos past one: I(III), I(V) (PhI(OAc)2, DMP,
                                                               # IBX), Cl(VII) (HClO4)
                    issues.append(f"valence: {a} uses {bo + hs:g}, expected {v} (charge {a.charge:+d})")
        for m in self.mols:                                # a charge or radical belongs right by its atom: one pushed
            for a in m.atoms:                              # out by crowding reads as floating free
                for nm, mk in (("charge", a._chg), ("radical", a._rad)):
                    if not mk or a.hidden: continue
                    c, r = np.asarray(mk[0], float), mk[1]
                    g, lim = self._mark_gap(a, c, r, mk[2], "chg" if nm == "charge" else "rad")   # as placement measures it
                    dots =[d for _, _, d1, d2 in getattr(a, "_lp", []) for d in (d1, d2)]   # set just outside its own lone
                    if dots and min(norm(d - c) for d in dots) - r - st.lp_r <= 1.6: g = 0.0    # pairs it is theirs (⊖:Ö–H),
                    if self._by_own_lobe(a, c, r): g = 0.0     # and beside its own orbital's lobe (C⊕ by its empty p orbital)
                    if g > lim:
                        issues.append(f"the {nm} on {a} sits {g:.1f} pt from it (at most {lim:.1f} pt): crowding pushed it out; give it "
                                      f"a clearer side ({nm}_at=deg) or more room round the atom")
        mi_, mw_ = self._mechanism(); issues += mi_
        if not quiet:
            print("check: OK" if not issues else "check:\n  " + "\n  ".join(dict.fromkeys(issues)))
            if notes: print("notes (deliberate near reacting centres? confirm):\n  " + "\n  ".join(dict.fromkeys(notes)))
            if mw_: print("chemistry notes (conventions vary; confirm):\n  " + "\n  ".join(dict.fromkeys(mw_)))
            if self._silenced: print(f"chemistry: {self._silenced} finding{'s' * (self._silenced > 1)} silenced by override()")
        return list(dict.fromkeys(issues))
    def partial(self, *steps):
        """Mark mechanism steps drawn partially on purpose (each a Mol or a list of Mols, as validate() takes a step):
        a by-product or counter-ion left out, a reagent written only over the arrow, a step that skips intermediates.
        check() then leaves out that step's comparisons with the steps either side of it (atom and charge balance,
        bonds, charges and radicals) and the octet count at the arrows' ends; the arrows' own sources and fishhook
        pairing are still checked. Returns the scene."""
        mk = self.__dict__.setdefault("_partial", [])
        for st_ in steps:
            for m in (st_ if isinstance(st_, (list, tuple)) else [st_]):
                if not isinstance(m, Mol): raise ValueError(f"partial(): {type(m).__name__}: give the step's Mol, or a list of them")
                if not any(m is x for x in mk): mk.append(m)
        return self
    def override(self, *steps):
        """The user's chemistry stands: check() reports none of its chemistry findings (the curly-arrow and balance
        checks of _mechanism) for these steps (each a Mol or a list of Mols, the step or its next one), or, with no
        steps, for the whole figure. A cycle or energy profile (what S.cycle() or S.profile() returned) silences its own
        findings, its stations drawn as text included. Drawing, layout and arrow-geometry checks are unchanged; check() says in one line how
        many findings were silenced. Returns the scene."""
        ov = self.__dict__.setdefault("_override", [])
        if not steps: self._override = []; self._override_all = True; return self
        for st_ in steps:
            for m in (st_ if isinstance(st_, (list, tuple)) else [st_]):
                if not isinstance(m, Mol) and not (isinstance(m, dict) and ("stations" in m or "pts" in m)):
                    raise ValueError(f"override(): {type(m).__name__}: give the step's Mol, or a list of them (or what cycle() or "
                                     "profile() returned)")
                if not any(m is x for x in ov): ov.append(m)
        return self
    findings = ()                                          # check()'s chemistry findings, as dicts (severity "issue" or
                                                           # "note", text, step, atoms, arrows): set by check()
    @staticmethod
    def _step_dox(name):
        """The sign of the change in a metal's oxidation state that a catalytic step's name implies: +1 (oxidative
        addition), -1 (reductive elimination), 0 (transmetalation, ligand exchange, insertion, beta-hydride elimination,
        coordination, dissociation), or None for any other name (a single-electron step, a photo-excitation, a name
        not recognised)."""
        n = name.lower()
        if re.fullmatch(r"(?:oxidative addition|oa)", n): return 1
        if re.fullmatch(r"(?:reductive elimination|re)", n): return -1
        if re.fullmatch(r"(?:transmetall?ation|tm|ligand (?:exchange|substitution)|(?:migratory |1,2-)?insertion|"
                        r"(?:β|beta)[- ]hydride elimination|(?:alkene |ligand )?(?:coordination|association|dissociation))", n): return 0
        return None
    def _oxstate(self, it, counted=False):
        """(metal, oxidation state) written on a cycle station (text or structure): Pd^0, Pd^{II}, Pd(II), Pd⁰; None
        unless exactly one metal and one state are written. counted=True: a structure with none written gives the
        state its drawn ligands make (as _metal_count counts it), where every ligand can be read."""
        if counted and isinstance(it, Mol) and self._oxstate(it) is None:
            v = self._metal_count(it); return None if v is None else (v[0], v[2])
        if isinstance(it, Mol): txt = " ".join(a.label for a in it.atoms if a.drawn and a.label)
        elif isinstance(it, Text): txt = " ".join(self._lines(it.s))
        else: return None
        rom = {"0": 0, "I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8, "⁰": 0}
        txt = re.sub(r"<[^>]*>", "", txt)
        got = {(m_.group(1), rom[next(g for g in m_.groups()[1:] if g)])
               for m_ in re.finditer(r"([A-Z][a-z]?)(?:\^\{([IVX0-8]+)\}|\^([IVX0-8]+)(?![A-Za-z])|\(([IVX0]+)\)|(⁰))", txt)
               if m_.group(1) in METALS - {"B", "Al", "Li", "Na", "K", "Cs", "Mg", "Ca", "Zn"} and
               next(g for g in m_.groups()[1:] if g) in rom}
        return next(iter(got)) if len(got) == 1 else None
    @staticmethod
    def _handed(a, order):
        """Handedness (+1 or -1) of tetrahedral atom a from its drawn wedges and hashes, its neighbours taken in the
        order of their uids `order` (an implicit fourth H behind them); 0 when not drawn as a stereocentre (no wedge or
        hash with its narrow end at a, a neighbour missing, or flat)."""
        m = a.mol; nb = {n.uid: n for n in m.nbrs(a)}
        if len(order) not in (3, 4) or any(u not in nb for u in order) or len(nb) != len(order): return 0
        if any(b.order != 1 or b.style in ("dash", "dot", "partial", "dative", "wavy") for b in m.bonds if a in (b.a, b.b)): return 0
        P = []
        for u in order:
            n = nb[u]; b = m.find(a, n)
            z = (1 if b.style == "wedge" else -1 if b.style == "hash" else 0) if b.a is a else 0
            P.append(np.array([*(np.asarray(n.xy, float) - np.asarray(a.xy, float)) / max(1e-9, norm(np.asarray(n.xy, float) - np.asarray(a.xy, float))), z]))
        if not any(p[2] for p in P): return 0
        d = np.linalg.det(np.array(P[:3])) if len(P) == 3 else np.linalg.det(np.array([P[1] - P[0], P[2] - P[0], P[3] - P[0]]))
        return 0 if abs(d) < 0.05 else (1 if d > 0 else -1)
    _REAGENT_EL = {"LDA": "LiNCH", "DBU": "CHN", "DBN": "CHN", "DMAP": "CHN", "NBS": "BrNOCH", "NIS": "INOCH", "mCPBA": "ClOCH",
                   "MCPBA": "ClOCH", "DIBAL": "AlCH", "DIBAL-H": "AlCH", "TBAF": "FNCH", "PCC": "CrClNOCH", "PDC": "CrNOCH",
                   "DMP": "IOCH", "DCC": "NCH", "EDC": "NCH", "HOBt": "NOCH", "DIAD": "NOCH", "DEAD": "NOCH", "TEMPO": "NOCH",
                   "AIBN": "NCH", "DDQ": "ClNOCH", "CSA": "SOCH", "PPTS": "SONCH", "TFA": "FOCH", "TFAA": "FOCH", "THF": "OCH",
                   "DMF": "NOCH", "DMSO": "SOCH", "DCM": "ClCH", "HMPA": "PNOCH", "TMEDA": "NCH", "KHMDS": "KNSiCH",
                   "NaHMDS": "NaNSiCH", "LiHMDS": "LiNSiCH", "LHMDS": "LiNSiCH", "BINAP": "PCH", "dppf": "PFeCH", "dppe": "PCH",
                   "dba": "OCH", "acac": "OCH", "cod": "CH", "COD": "CH", "NMO": "NOCH", "TPAP": "RuNOCH", "IBX": "IOCH",
                   "NCS": "ClNOCH", "TBHP": "OCH", "CDI": "NOCH", "DIC": "NCH", "CSI": "ClSNOC", "HATU": "NOPFCH",   # (these
                   "HBTU": "NOPFCH", "BOP": "NOPFCH", "TBAI": "INCH", "TBAB": "BrNCH", "NHS": "NOCH", "DHP": "OCH",
                   "T3P": "POCH", "HFIP": "FOCH", "TFE": "FOCH", "DIPEA": "NCH", "DABCO": "NCH", "DME": "OCH", "NMP": "NOCH",
                   "MTBE": "OCH", "DCE": "ClCH", "PyBOP": "NOPFCH", "DPPA": "NOPCH", "LiTMP": "LiNCH", "XPhos": "PCH",
                   "SPhos": "POCH", "RuPhos": "POCH", "Xantphos": "POCH", "dppp": "PCH", "DMPU": "NOCH"}  # read as
                                                       # element strings, T and D as hydrogen, so they must come first)
    _CONDITIONS = set("h hr hrs min s d rt RT r t reflux heat heating then and or aq sat conc dil dry cat equiv eq mol mmol atm "
                      "bar psi M mM N light hv uv UV mw MW sonication workup work up quench i n s t tert sec iso o m p".split())
    @staticmethod
    def _and(xs): return ", ".join(xs[:-1]) + " and " + xs[-1] if len(xs) > 1 else xs[0]
    def _supply(self, items, lenient=False):
        """The elements (symbols, H included) a list of structures and condition texts brings, or None when any part
        cannot be read: a generic group (R, Ar, X: anything), a name that is not a formula or a known reagent (base, Grubbs
        II, Swern), a label that does not parse whole, a bold compound label (<b>B</b>). lenient: what can be read, the
        rest left out (never None)."""
        syms = sorted(set(GROUPS) | ELEMENTS | {"D", "T"}, key=len, reverse=True)
        def whole(tok):                                    # every letter of tok is an element symbol or an abbreviation
            i = 0
            while i < len(tok):
                if tok[i] in "()0123456789": i += 1; continue
                hit = next((y for y in syms if tok.startswith(y, i) and not (len(y) == 1 and tok[i + 1:i + 2].islower()
                            and tok[i:i + 2] not in ELEMENTS and not any(tok.startswith(z, i) for z in syms if len(z) > 1))), None)
                if hit is None: return False
                i += len(hit)
            return True
        def els(c):
            if any(k in GENERIC for k in c) or any(k not in ELEMENTS and k not in ("D", "T") for k in c): return None
            return {("H" if k in ("D", "T") else k) for k, v in c.items() if v > 0}
        out = set()
        def one(it):                                       # the elements of one item, or None
            got = set()
            if isinstance(it, Mol):
                for a in it.atoms:
                    if a.hidden: continue
                    if not a.drawn: got.add("C"); continue
                    lab = re.sub(r"<[^>]*>|\^\{[^}]*\}|\^[^A-Z]*$|[_{}]", "", a.label)
                    if getattr(a, "generic", False) or (lab not in self._REAGENT_EL and not whole(lab)): return None
                    e = els(label_formula(a.label)) if lab not in self._REAGENT_EL else set(re.findall(r"[A-Z][a-z]?", self._REAGENT_EL[lab]))
                    if e is None: return None
                    got |= e
                return got
            raw = it.s if isinstance(it, Text) else it
            if not isinstance(raw, (str, list, tuple)): return None
            txt = " ".join(self._lines(raw))
            if "<b>" in txt: return None                   # (a compound named by its bold number or letter)
            t = re.sub(r"<[^>]*>|[_^{}]", "", txt).translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
            if re.search(r"\b(aq|conc)\b|\d\s*[MN]\b", t) and not re.search(r"\bin\s+[A-Za-z]", t):
                got |= {"H", "O"}                          # (aq. HCl, conc. HCl, 6 M HCl: a water solution)
            for w in re.findall(r"[A-Za-z][A-Za-z0-9()\-]*|\d+[A-Za-z][A-Za-z0-9()]*", t):
                w = re.sub(r"^\d+", "", w).strip("-")
                for x in ([w] if w in self._REAGENT_EL else [x for x in w.split("-") if x]):
                    if x in self._REAGENT_EL: got |= set(re.findall(r"[A-Z][a-z]?", self._REAGENT_EL[x])); continue
                    if x in self._CONDITIONS or re.fullmatch(r"[a-z]", x): continue
                    if not re.search(r"[A-Z]", x) or not whole(x):
                        if lenient: continue
                        return None
                    e = els(label_formula(x))
                    if e is None:
                        if lenient: continue
                        return None
                    got |= e
            return got
        for it in items:
            e = one(it)
            if e is None:
                if lenient: continue
                return None
            out |= e
        return out
    _GROUP_E = {"Sc": 3, "Y": 3, "La": 3, "Ti": 4, "Zr": 4, "Hf": 4, "V": 5, "Nb": 5, "Ta": 5, "Cr": 6, "Mo": 6, "W": 6, "Mn": 7,
                "Re": 7, "Fe": 8, "Ru": 8, "Os": 8, "Co": 9, "Rh": 9, "Ir": 9, "Ni": 10, "Pd": 10, "Pt": 10, "Cu": 11, "Ag": 11,
                "Au": 11}
    def _metal_count(self, m):
        """A cycle station drawn as a structure with one transition metal, every ligand drawn: (metal, valence electrons
        (covalent count: the group's electrons, 2 per neutral donor, 1 per X ligand, n per eta-n ligand, less the
        complex's charge), oxidation state the ligands give, oxidation state written on it or None); None when any part
        cannot be counted (a ligand written into the metal's label, L_n, a bridging or partial bond, a label not read)."""
        ms = [a for a in m.atoms if a.drawn and Mol._elem(a) in self._GROUP_E]
        if len(ms) != 1: return None
        M = ms[0]; el = Mol._elem(M)
        lab = re.sub(r"<[^>]*>|\^\{?(?:0|[IVX]+|\d*[+−-])\}?|\((?:0|[IVX]+)\)|[⁰*]", "", M.label)
        mm = re.fullmatch(r"(?:L_?\{?(\d)\}?)?%s(?:L_?\{?(\d)\}?)?" % el, lab)
        if not mm: return None
        ne = self._GROUP_E[el] + 2 * int(mm.group(1) or mm.group(2) or 0); ox = 0
        for b in [b for b in m.bonds if M in (b.a, b.b)]:
            n = b.b if b.a is M else b.a
            if b.style in ("dash", "dot", "partial", "wavy") or b.order != 1: return None
            if any(Mol._elem(z) in self._GROUP_E for z in m.nbrs(n) if z is not M): return None     # (bridging)
            if getattr(n, "_eta", None):
                k = len(n._eta); ne += k; ox += k % 2; continue
            if n.hidden: return None
            if b.style == "dative": ne += 2; continue
            if any(z is not M and M in m.nbrs(z) and m.find(n, z).order > 1 for z in m.nbrs(n)):
                ne += 1; continue                          # (eta-2 drawn as two lines to a C=C kept double: 2 e for the pair)
            t3 = [x.b if x.a is n else x.a for x in m.bonds if n in (x.a, x.b) and x.order == 3]
            if Mol._elem(n) == "C" and t3 and (Mol._elem(t3[0]) == "O" or Mol._elem(t3[0]) == "N" and len(m.nbrs(t3[0])) > 1):
                ne += 2; continue                          # (M-C≡O, M-C≡NR: a neutral donor; cyanide and alkynyl are X)
            if not n.drawn:
                if sum(x.order for x in m.bonds if n in (x.a, x.b) and x is not b) > 3: return None
                zs = [x for x in m.bonds if n in (x.a, x.b) and x is not b]
                if Mol._elem(n) == "C" and len(zs) == 2 and all(x.order == 1 for x in zs) and \
                        sorted(Mol._elem(x.b if x.a is n else x.a) for x in zs) in (["N", "N"], ["N", "S"]):
                    ne += 2; continue                      # (an NHC drawn with a plain bond, IPr-CuCl: a neutral donor)
                ne += 1; ox += 1; continue
            g0 = re.sub(r"<[^>]*>|[_{}]", "", n.label); g = re.sub(r"['′″\d]+$", "", g0)    # (L1, Ar': a numbered generic;
            if g == "L": ne += 2; continue                                                   # OH2, SMe2: counted, donors)
            if g in ("X", "Ar", "R", "Nu", "Hal") or g0 in GROUPS: ne += 1; ox += 1; continue   # (Ph, Me, Ac, Ts: one bond)
            if getattr(n, "generic", False) or g in GENERIC: return None
            e_ = Mol._elem(n); val = {"C": 4, "N": 3, "O": 2, "S": 2, "P": 3, "B": 3, "Si": 4, "H": 1, "F": 1, "Cl": 1,
                                       "Br": 1, "I": 1}.get(e_)
            if val is None: return None
            u = label_units(n.label); other = sum(x.order for x in m.bonds if n in (x.a, x.b) and x is not b)
            hs = _label_subs(u, other + 1, (n.charge or 0) > 0) if len(u) > 1 else 0
            if hs is None: return None
            q = n.charge or 0
            rem = val + (q if e_ in ("N", "O", "S", "P") else -abs(q)) - hs - other
            if e_ in ("N", "O", "S", "P") and any(x.order > 1 for x in m.bonds if n in (x.a, x.b)): rem = 0   # (C=N-M, O=C:
            if rem == 1: ne += 1; ox += 1                                                                 # a neutral donor)
            elif rem == 0: ne += 2
            else: return None
        Q = sum((a.charge or 0) for a in m.atoms)
        w = self._oxstate(m)
        return el, ne - Q, ox + Q, (w[1] if w and w[0] == el else None)
    def _e2_alkene(self, Ca, Cb, H, LG, A, where, add, arrows_):
        """The alkene an anti-periplanar E2 must give from a substrate whose two centres are drawn (wedges, or a Newman
        projection), against the next step's C=C: which substituents end cis. Chains only (a ring fixes the isomer)."""
        m = Ca.mol; b0 = m.find(Ca, Cb)
        if b0 is None or (not b0._endon and len(m.ring_of(b0) or ()) >= 3): return
        aat = {a.uid: a for x in A for a in x.atoms}; A1, B1 = aat.get(Ca.uid), aat.get(Cb.uid)
        if A1 is None or B1 is None or A1.mol is not B1.mol: return
        nb = A1.mol.find(A1, B1)
        if nb is None or nb.order != 2 or len(A1.mol.ring_of(nb) or ()) >= 3: return
        sa = [n for n in m.nbrs(Ca) if n is not Cb and n is not H]; sb = [n for n in m.nbrs(Cb) if n is not Ca and n is not LG]
        if not 1 <= len(sa) <= 2 or not 1 <= len(sb) <= 2: return
        if b0._endon:                                      # a Newman projection: the angles round the end-on bond as drawn
            c = np.asarray(Ca.xy, float); a0 = ang(np.asarray(H.xy, float) - c)
            az = lambda x: (ang(np.asarray(x.xy, float) - c) - a0) % 360
            za, zb = az(sa[0]), az(sb[0])
        else:                                              # wedges: each centre's handedness against an ideal tetrahedron
            t = math.radians(109.47)                       # with the C-C along x, H at azimuth 0 and the leaving group at 180
            d = lambda x0, a_: np.array([x0 * math.cos(t), math.sin(t) * math.cos(math.radians(a_)), math.sin(t) * math.sin(math.radians(a_))])
            def hd(P):
                return np.sign(np.linalg.det(np.array(P[:3])) if len(P) == 3 else np.linalg.det(np.array([P[1] - P[0], P[2] - P[0], P[3] - P[0]])))
            ha = self._handed(Ca, [Cb.uid, H.uid] + [x.uid for x in sa]); hb = self._handed(Cb, [Ca.uid, LG.uid] + [x.uid for x in sb])
            if not ha or not hb: return
            ia = hd([np.array([1.0, 0, 0]), d(1, 0)] + [d(1, a_) for a_ in (120, 240)[:len(sa)]])
            ib = hd([np.array([-1.0, 0, 0]), d(-1, 180)] + [d(-1, a_) for a_ in (60, 300)[:len(sb)]])
            za = 120 if ha == ia else 240; zb = 60 if hb == ib else 300
        sa1, sb1 = aat.get(sa[0].uid), aat.get(sb[0].uid)
        if sa1 is None or sb1 is None or sa1 not in A1.mol.nbrs(A1) or sb1 not in A1.mol.nbrs(B1): return
        if abs(math.sin(math.radians(za))) < 0.3 or abs(math.sin(math.radians(zb))) < 0.3: return
        want = math.sin(math.radians(za)) * math.sin(math.radians(zb)) > 0
        u = np.asarray(B1.xy, float) - A1.xy; cr = lambda v: u[0] * v[1] - u[1] * v[0]
        s1, s2 = cr(np.asarray(sa1.xy, float) - A1.xy), cr(np.asarray(sb1.xy, float) - B1.xy)
        if abs(s1) < 1e-6 or abs(s2) < 1e-6: return
        if (s1 * s2 > 0) != want:
            add("issue", f"{where}: E2 at {Ca}-{Cb}: through the anti-periplanar conformation this stereoisomer puts {sa[0]} and "
                         f"{sb[0]} {'cis' if want else 'trans'} on the new C=C, but the product has them "
                         f"{'trans' if want else 'cis'}: the alkene is the wrong isomer for this starting material",
                [sa1, sb1, A1, B1], arrows_)
    def _sn2(self, arrows, where, add):
        """A nucleophile from another molecule displacing a group in one step (SN2) where the carbon can't take it: on a C=C or
        an aromatic ring, or with three carbons on it. And hydroxide or an alkoxide leaving an sp3 carbon with only a
        nucleophile, or nothing, to drive it out (a strained ring's O, or one that picks up an H as it goes, may)."""
        for d in arrows:
            LG = d.dst
            if not (isinstance(d.src, (tuple, list)) and isinstance(LG, Atom) and LG in d.src): continue
            C = next(z for z in d.src if z is not LG); m = C.mol; b = m.find(C, LG)
            if Mol._elem(C) != "C" or b is None or b.order != 1 or m.ring_of(b): continue
            at = [c for c in arrows if c is not d and any(C in self._xatoms(x) for x in (c.src, c.dst))]
            nu = [self._xatoms(c.src)[0] for c in at if c.dst is C and isinstance(c.src, (LP, Atom))]
            if len(at) > 1 or len(nu) != len(at) or nu and nu[0].mol is m and nu[0].uid in {z.uid for z in m.frag(C)}: continue
            nb = [z for z in m.nbrs(C) if z is not LG]; pi = [z for z in nb if m.find(C, z).order != 1]
            say = lambda t: add("issue", f"{where}: {LG} leaves {C}{f' as {nu[0]} attacks it' if nu else ''}, but {t}", [C, LG], [d] + at)
            if nu and len(nb) < 3 and len(pi) == 1 and m.find(C, pi[0]).order == 2 and Mol._elem(pi[0]) == "C":
                say("SN2 doesn't happen at a C=C or aromatic carbon (an activated ring goes by addition, then elimination: two steps)")
            elif nu and len(nb) == 3 and not pi and all(Mol._elem(z) == "C" for z in nb):
                say("a carbon with three carbons on it is too crowded for SN2: let the leaving group go first (SN1), or show E2")
            elif not pi and Mol._elem(LG) == "O" and not LG.charge and not any(LG in self._xatoms(x) for c in at + [k for k in arrows if k is not d]
                    for x in (c.src, c.dst)) and all(Mol._elem(z) == "H" or Mol._elem(z) == "C" and len(m.nbrs(z)) and
                    all(m.find(z, w).order == 1 for w in m.nbrs(z)) for z in m.nbrs(LG) if z is not C) and LG.label in ("O", "OH", "HO", "OMe", "OEt", "MeO", "EtO"):
                say("hydroxide and alkoxides are too basic to leave like this: protonate the O first, or make it a tosylate")
    def _geometry(self, arrows, A, where, add):
        """Stereochemical geometry of a step's arrows: an E2 (a base takes an H, the C-H bond becomes the pi bond, the
        leaving group goes) needs the H and the leaving group anti-periplanar, read from a Newman projection, a chair
        (both axial) or wedges and hashes on both (cis on a ring cannot be); a concerted addition of one reagent across a
        C=C (both new bonds in one step) puts both groups on one face, so on a ring the product has them cis."""
        conn = lambda m, x, y: y.uid in {z.uid for z in m.frag(x)}
        self._sn2(arrows, where, add)
        for c3 in arrows:
            if not (isinstance(c3.src, (tuple, list)) and isinstance(c3.dst, Atom) and c3.dst in c3.src): continue
            LG = c3.dst; Cb = next(z for z in c3.src if z is not LG)
            if Mol._elem(Cb) != "C": continue
            m = Cb.mol
            for c2 in arrows:
                s2, d2 = c2.src, (c2.dst.a, c2.dst.b) if isinstance(c2.dst, Mid) else c2.dst
                if not (isinstance(s2, (tuple, list)) and isinstance(d2, (tuple, list)) and Cb in d2): continue
                Ca = next((z for z in d2 if z is not Cb), None)
                if Ca is None or Ca not in s2 or Mol._elem(Ca) != "C": continue
                H = next((z for z in s2 if z is not Ca), None)
                if H is None or H.label != "H" or m.find(Ca, Cb) is None: continue
                base = [c1 for c1 in arrows if c1.dst is H and isinstance(c1.src, (LP, Atom))]
                if not base: continue
                bz = base[0].src.atom if isinstance(base[0].src, LP) else base[0].src
                if bz.mol is m and conn(m, bz, Ca): continue           # (a base within the molecule: Ei, Cope; syn by design)
                b0 = m.find(Ca, Cb); bH, bL = m.find(Ca, H), m.find(Cb, LG)
                if bH is None or bL is None: continue
                vh, vl = np.asarray(H.xy, float) - Ca.xy, np.asarray(LG.xy, float) - Cb.xy
                ang_ = lambda u, v: math.degrees(math.acos(max(-1.0, min(1.0, float(u @ v) / (norm(u) * norm(v) + 1e-12)))))
                flag = []
                if b0._endon:
                    t = ang_(vh, vl)
                    if t < 150:
                        flag.append(1)
                        add("issue", f"{where}: E2 at {Ca}-{Cb}: the H and the leaving group {LG} are {t:.0f} deg apart in the Newman "
                                     "projection, but an E2 needs them anti-periplanar (180 deg): turn the back carbon", [H, LG], [c2, c3])
                elif getattr(Ca, "_tmpl", None) == "chair" and getattr(Cb, "_tmpl", None) == "chair":
                    flag.append(0)                             # (no alkene isomer read from a chair: the ring fixes it)
                    ax = lambda v, c: abs(float(v @ dirv(getattr(c, "_ax", 90.0)))) > 0.95 * norm(v)   # (along the chair's axial
                    eqs = [nm for nm, v, c in (("the H", vh, Ca), (f"the leaving group {LG}", vl, Cb)) if not ax(v, c)]   # direction,
                    if eqs:                                    # turned with the Mol)
                        which = " and ".join(eqs) + (" are" if len(eqs) > 1 else " is")
                        add("issue", f"{where}: E2 at {Ca}-{Cb} on a chair: {which} equatorial, but an E2 on a cyclohexane "
                                     "needs the H and the leaving group both axial (trans-diaxial): take an axial H or flip the "
                                     "chair", [H, LG], [c2, c3])
                else:
                    st = lambda bb, c0: (1 if bb.style == "wedge" else -1 if bb.style == "hash" else 0) if bb.a is c0 else 0
                    zh, zl = st(bH, Ca), st(bL, Cb)
                    ax_ = np.asarray(Cb.xy, float) - Ca.xy
                    side = lambda v: float(np.sign(ax_[0] * v[1] - ax_[1] * v[0]))
                    if zh and zl and side(vh) == side(vl) and zh == zl:
                        ring = len(m.ring_of(b0) or ()) >= 3; flag.append(1)
                        add("issue" if ring else "note",
                            f"{where}: E2 at {Ca}-{Cb}: the H and the leaving group {LG} are drawn syn ("
                            + ("cis on the ring, so they can never be anti-periplanar: this H cannot be lost by E2; take the "
                               "H trans to the leaving group)" if ring else "both wedged or both hashed on one side), but an E2 "
                               "goes through the anti-periplanar conformation: draw that one, one wedge and one hash"),
                            [H, LG], [c2, c3])
                if A and not flag: self._e2_alkene(Ca, Cb, H, LG, A, where, add, [c2, c3])
        if not A: return
        aat = {a.uid: a for mm_ in A for a in mm_.atoms}
        seen = set()
        for c in arrows:                                       # a concerted addition across a C=C
            s_ = c.src
            if not (isinstance(s_, (tuple, list)) and len(s_) == 2 and all(isinstance(z, Atom) for z in s_)): continue
            Ca, Cb = s_; m = Ca.mol; b = m.find(Ca, Cb)
            if b is None or b.order != 2 or Mol._elem(Ca) != "C" or Mol._elem(Cb) != "C" or id(b) in seen: continue
            seen.add(id(b))
            A1, A2 = aat.get(Ca.uid), aat.get(Cb.uid)
            if A1 is None or A2 is None or A1.mol is not A2.mol: continue
            n_ = A1.mol; nb_ = n_.find(A1, A2)
            if nb_ is None or nb_.order != 1: continue
            new = lambda X, C0: [z for z in n_.nbrs(X) if z.uid not in {w.uid for w in m.nbrs(C0)} and z.uid not in (Ca.uid, Cb.uid)]
            y1, y2 = new(A1, Ca), new(A2, Cb)                  # (an H that added may be left undrawn: BH3's)
            Y = [next((z for z in m.atoms if z.uid == y[0].uid), None) if len(y) == 1 else None for y in (y1, y2)]
            Y1, Y2 = Y
            if len(y1) > 1 or len(y2) > 1 or not (Y1 or Y2) or any(z is None for z, y in zip(Y, (y1, y2)) if y): continue
            if any(conn(m, z, Ca) for z in Y if z) or Y1 and Y2 and not conn(m, Y1, Y2): continue   # (one reagent, not the alkene's)
            into = lambda e: {z.uid for z in self._xatoms(e)}  # both bonds in this step: a pair comes back to the C=C's carbons
            if Y1 is not Y2 and not any(k is not c and into(k.dst) & {Ca.uid, Cb.uid} and into(k.src) - {Ca.uid, Cb.uid} for k in arrows): continue
            f1, f2 = self._face(Ca, Cb, A1, A2, y1), self._face(Cb, Ca, A2, A1, y2)
            if not f1 or not f2 or f1 == f2: continue
            if Y1 and Y2 and Y1 is not Y2 and len(n_.ring_of(nb_) or ()) >= 4 and len(n_.ring_of(n_.find(A1, y1[0])) or ()) < 3:
                add("issue", f"{where}: {Y1} and {Y2} add across {Ca}={Cb} in one step, so they go onto the same face (syn), but "
                             "the product has them trans on the ring: draw them cis (both wedged or both hashed), or add "
                             "them in two steps if the addition is anti", [A1, A2, y1[0], y2[0]], [c])
            else:
                add("issue", f"{where}: both new bonds to {Ca}={Cb} form in one step, so they go onto the same face (syn) and groups "
                             "cis on the C=C stay cis, but the product's wedges and hashes show the other diastereomer: swap the wedge "
                             "and hash on one of the two carbons, or add in two steps if the addition is anti", [A1, A2], [c])
    def _face(self, C0, D0, X, Z, y):
        """Which face (+1 or -1, 0 unknown) of the C=C C0=D0, as drawn, the new group y ([] for an undrawn H) sits on at C0's
        product atom X (Z: D0's), read from its wedges and hashes."""
        g = [z for z in C0.mol.nbrs(C0) if z is not D0]
        if not 1 <= len(g) <= 2 or len(g) + len(y) < 2: return 0
        p, q = np.asarray(D0.xy, float) - C0.xy, np.asarray(g[0].xy, float) - C0.xy
        t = float(p[0] * q[1] - p[1] * q[0]) / (norm(p) * norm(q) + 1e-12)
        if abs(t) < 0.3: return 0
        h = self._handed(X, [Z.uid] + [z.uid for z in g] + [z.uid for z in y])
        return int(np.sign(t)) * h * (1 if y else -1)   # (_handed counts an undrawn H the other way round)
    MECH_VE = {"C": 4, "N": 5, "O": 6, "F": 7, "B": 3, "H": 1, "S": 6, "P": 5, "Cl": 7, "Br": 7, "I": 7, "Se": 6, "Si": 4}
    def _electrons(self, a):
        """Electron count of atom a as drawn: (nonbonding electrons, bonds counted for its octet), or None where it
        cannot be read (a metal or partial bond on it, a delocalised ring, a label whose valence is not written out)."""
        m = a.mol; el = Mol._elem(a)
        if a.hidden or getattr(a, "generic", False) or el not in self.MECH_VE or re.search(r"[_^<]", a.label): return None
        if any(id(a) in {id(x) for x in d["atoms"]} for d in getattr(m, "_deloc", [])): return None
        bs = [b for b in m.bonds if a in (b.a, b.b)]
        if any(b.style in ("dash", "dot", "partial", "wavy") for b in bs): return None
        if any(re.sub(r"[^A-Za-z].*", "", n.label) in METALS | {"L", "M"} for n in m.nbrs(a) if n.drawn): return None
        cov = sum(b.order for b in bs if b.style != "dative"); dat = [b for b in bs if b.style == "dative"]
        if a.drawn:
            u = label_units(a.label)
            if re.fullmatch(r"[A-Z][a-z]?\d+", u[0]): return None          # N3, an ion pair: no single anchor atom
            if any(re.match(r"(?:F|Cl|Br|I|O(?:Ts|Ms|Tf|Ns|Bs))(?:\d|$)", x) for x in u[1:]): return None   # CH3Br: its
                                                                     # leaving group is in the label, with no arrow of its own
            hs = _label_subs(u, cov, a.charge > 0) if len(u) > 1 else 0
            if hs is None: return None
            nb = self.MECH_VE[el] - a.charge - (cov + hs) - 2 * sum(1 for b in dat if b.a is a)
            return (nb, cov + hs + len(dat)) if nb >= 0 else None
        nb = (2 if a.charge < 0 else 0) + (1 if a.radical else 0) + (2 * len(a.lps) if a.charge == 0 and a.lps and not a.radical else 0)
        h = max(0, 4 - cov - abs(a.charge) - (1 if a.radical else 0) - (2 if nb == 2 and a.charge == 0 else 0))
        return nb, cov + h + len(dat)
    def _mechanism(self):
        """check()'s chemistry of the curly arrows, step by step: (issues, warnings). A step is the structures its
        arrows join; the next step holds, for each of their atoms, the first later structure with that atom (uid, as
        copy() keeps it). Per arrow: a source with electrons (a lone pair, a bond, an anion or a radical); per step: no
        atom over its octet (duet for H) once the arrows have moved, no bond losing more electrons than it has,
        fishhooks in pairs; against the next step (unless partial()): bonds, charges and radicals as the arrows give
        them, and the atoms and charge balanced, or the difference written on a reaction arrow (a warning)."""
        issues, warns, found, cur = [], [], [], {"step": []}
        def add(sev, text, atoms=(), arrows=()):          # a finding: its text in check()'s list, and a record with the
            (issues if sev == "issue" else warns).append(text)   # step, atoms and arrows it is about (S.findings)
            if not atoms:                                 # (atoms named in the text, where the name is unique in the step)
                pool = [z for m in cur["step"] for z in m.atoms]
                atoms = [z for z in pool if repr(z) in text
                         and len({w.uid for w in pool if repr(w) == repr(z)}) == 1]   # (one atom, in one or both steps)
            found.append({"severity": sev, "text": text, "step": list(cur["step"]), "atoms": list(atoms), "arrows": list(arrows),
                          "_of": cur.get("of")})                # (the cycle or profile it is about: override(c))
        def metal(a):                                        # a metal or a metal placeholder ([M], ML_n): organometallic arrows
            el = re.match(r"[A-Z][a-z]?", a.label) if a.drawn else None   # (oxidative addition, insertion, SET: a step
            return a.label.startswith("[") or (el is not None and el.group(0) in (METALS - {"B", "Al"}) | {"M"})   # with one
                                                                                                     # is not counted here)
        def ok(c):                                           # (free ends: check() reports them; dashed: a path not taken)
            return not c.dashed and all(self._xatoms(x) and (not isinstance(x, (tuple, list)) or all(isinstance(y, Atom) for y in x))
                                        for x in (c.src, c.dst))
        cs = [c for c in self.curlies if ok(c)]
        self.findings, self._silenced = [], 0
        mols = self.mols; pos = {id(m): k for k, m in enumerate(mols)}
        on_arrow = {id(m) for it in self.items if isinstance(it, RArrow) for m in it._mols}
        tsb = {id(m) for e in getattr(self, "extras", []) if e[0] == "brackets" and e[2] == "‡" for m in e[1]}   # drawn TSs
        par = {}
        def root(k):
            while par.get(k, k) != k: k = par[k]
            return k
        for c in cs:
            ks = [pos[id(a.mol)] for x in (c.src, c.dst) for a in self._xatoms(x) if id(a.mol) in pos]
            for k in ks[1:]: par[root(k)] = root(ks[0])
        stages = {}
        for c in cs:
            ks = [pos[id(a.mol)] for a in self._xatoms(c.src) if id(a.mol) in pos]
            if ks: stages.setdefault(root(ks[0]), []).append(c)
        part = [id(m) for m in getattr(self, "_partial", [])]
        arrow_text = [str(t) for it in self.items if isinstance(it, RArrow) for side in (it.above, it.below)
                      for t in (side if isinstance(side, (list, tuple)) else [side]) if t is not None and not isinstance(t, Mol)]
        name = lambda ks: "+".join(f"mol{k}" for k in sorted(ks))
        for r, arrows in sorted(stages.items()):
            ks = sorted(k for k in range(len(mols)) if root(k) == r); B = [mols[k] for k in ks]
            if any(metal(a) for c in arrows for x in (c.src, c.dst) for a in self._xatoms(x)): continue
            batoms = {a.uid: a for m in B for a in m.atoms}; where = name(ks); n0_ = len(issues); cur["step"] = B; cur["of"] = None
            kf = len(found)
            into = lambda *zs: [c for c in arrows if {id(z) for z in zs} <= {id(w) for x in (c.src, c.dst) for w in self._xatoms(x)}]
            for c in arrows:                                  # sources: electrons to move
                s = c.src
                if isinstance(s, Atom) and s.label == "H" and not s.radical and (s.charge or 0) >= 0 and not (s.charge and not s.mol.nbrs(s)):
                    issues.append(None)  ; continue             # (the arrow checks report an arrow from an H atom)
                if isinstance(s, (LP, Atom)):
                    a = s.atom if isinstance(s, LP) else s; E = self._electrons(a)
                    if E is None: continue
                    need = 2 if c.kind == "full" else 1
                    if a.charge < 0 or E[0] >= need: continue
                    if E[0] >= 1 and c.kind == "full" and a.radical: continue     # (validate's: use fish())
                    what = "positive charge" if a.charge > 0 else "radical" if a.radical else "atom"
                    hplus = Mol._elem(a) == "H" and a.charge > 0 and not a.mol.nbrs(a)
                    add("issue", f"{where}: the arrow starts at H⁺, which has no electrons to give: curly arrows run from "
                                 "electrons, so draw it the other way, from the lone pair or pi bond that takes the proton to the H⁺"
                        if hplus else f"{where}: an arrow starts at {a!r}, which has no lone pair, negative charge or radical to "
                                      f"give (a {what}): an electron-poor atom accepts electrons; start the arrow at the lone pair "
                                      "or bond that gives them", [a], [c])
            # the next step, as the figure reads: in each row or flow holding this step, the reaction arrow beside it that
            # points away from it (an equilibrium or resonance arrow if none does) and the structures past that arrow, up
            # to the next one. A step placed by hand, in no row: the structures added after it, first come first, none
            # holding an atom twice.
            cands = []; inseq = False
            for sq in getattr(self, "_seqs", []):
                gi = [i for i, it in enumerate(sq) if isinstance(it, Group) and any(m is x for m in it.mols for x in B)]
                if not gi: continue
                inseq = True
                for d in (1, -1):
                    i = gi[-1] if d > 0 else gi[0]; i += d
                    while 0 <= i < len(sq) and not isinstance(sq[i], RArrow): i += d
                    if not 0 <= i < len(sq): continue
                    it = sq[i]; way = {"->": 1, "<-": -1, "<=>": 0, "<->": 0, "<=>>": 0, "<<=>": 0}.get(it.kind)   # (not ->>,
                                                                     # several steps; -/->, none; =>, a retrosynthesis)
                    if way is None or way == -d or (way == 0 and d < 0): continue    # (an equilibrium reads left to right)
                    while True:                    # (a transition state in brackets with ‡ between: the arrows lead
                        seg = []; i += d           # through it, to the structures past the next arrow the same way)
                        while 0 <= i < len(sq) and not isinstance(sq[i], RArrow):
                            if isinstance(sq[i], Group): seg += [m for m in sq[i].mols if m.atoms]
                            i += d
                        if not (seg and all(id(m) in tsb for m in seg) and 0 <= i < len(sq) and sq[i].kind == it.kind): break
                    X = [m for m in mols if any(m is x for x in seg)]
                    if any(a.uid in batoms for m in X for a in m.atoms): cands.append((2 if way else 1, X))
            if not inseq:
                X, got = [], set()
                for m in mols[ks[-1] + 1:]:
                    if id(m) in on_arrow or id(m) in tsb or any(m is x for x in B): continue
                    us = {a.uid for a in m.atoms}
                    if us & set(batoms) and not us & got: X.append(m); got |= us
                if X: cands.append((2, X))
            if cands:
                top_ = max(c_[0] for c_ in cands); cands = [c_[1] for c_ in cands if c_[0] == top_]
                cost = [len([x for x in self.validate(B, X, quiet=True, _arrows=arrows) if x.startswith(("bond ", "charge on", "radical on"))])
                        for X in cands]
                A = cands[cost.index(min(cost))]
            else: A = []
            after = {a.uid: k for k, m in enumerate(mols) if any(m is x for x in A) for a in m.atoms}
            partial_ = any(i in part for i in map(id, B + A)); cur["step"] = B + A   # (either side marked: a by-product
                                                                    # left out of the next step is that step's partial()
            for f in found[kf:]: f["step"] = list(B + A)       # (override(next step) silences the sources' findings too)
            pre = []; dN, dE = self._replay(arrows, {a.uid: a for m in A for a in m.atoms}, pre)   # (the next step says which
                                                                    # end of a pi bond an attack bonds, not distance)
            for x in pre:
                if "fishhook from a lone pair" in x: add("note", f"{where}: {x} (unless one electron moves, an electron transfer)")
                elif "two-electron arrow" in x or "no bond is drawn" in x: add("issue", f"{where}: {x}")
            seen = set()
            for k_, v in dE.items():                           # bonds: no more electrons out than in, fishhooks paired
                x, y = (batoms.get(u) for u in sorted(k_))
                if x is None or y is None: continue
                b = x.mol.find(x, y) if x.mol is y.mol else None
                o = 0 if b is None else b.order if b.style in ("plain", "wedge", "hash", "bold", "wavy") else None
                if v % 2:
                    add("issue", f"{where}: an odd number of electrons ({abs(v)}) moves {'into' if v > 0 else 'out of'} {x}-{y}: "
                                  "fishhooks come in pairs (a bond made or broken by single electrons needs one from each side)", [x, y], into(x, y))
                elif o is not None and o + v / 2 < -1e-6:
                    add("issue", f"{where}: the arrows take {-v // 2} pairs out of {x}-{y}, which has {o:g}", [x, y], into(x, y))
                seen.update(k_)
            for u in sorted(set(dN) | seen, key=lambda u: list(batoms).index(u) if u in batoms else 0) if len(issues) == n0_ and not partial_ else ():
                a = batoms.get(u)
                if a is None: continue
                E = self._electrons(a)
                if E is None: continue
                nb, nbd = E; el = Mol._elem(a)
                if el not in ("C", "N", "O", "F", "B", "H"): continue      # (third-row atoms expand their octets)
                db = sum(v for k_, v in dE.items() if u in k_) / 2
                n0 = nb + 2 * nbd; n1 = nb + dN.get(u, 0) + 2 * (nbd + db); cap = 2 if el == "H" else 8
                if n1 > max(cap, n0) + 1e-6 and not A:    # no next step drawn: one arrow may show where an attack goes,
                    m_ = a.mol                            # the pi bond or leaving group's arrow left implied; only an atom with
                    out = el == "H" or any(b.order > 1 or b.style == "dative" for b in m_.bonds if a in (b.a, b.b)) or a.charge > 0 or \
                        any(Mol._elem(n) not in ("C", "H") or n.charge > 0 for n in m_.nbrs(a)) or \
                        any(len(m_.ring_of(b, 3) or ()) == 3 for b in m_.bonds if a in (b.a, b.b))   # nothing to give up
                    if not out:                           # cannot take the pair at all (a methyl's or an ether O's)
                        add("issue", f"{where}: an arrow ends at {a}, which has a full {'shell' if el == 'H' else 'octet'} and "
                                      "no pi bond or leaving group to give up, so it cannot take the electrons: end the arrow at "
                                      "an atom or bond that can accept them", [a], into(a))
                elif n1 > max(cap, n0) + 1e-6:
                    add("issue", f"{where}: after the arrows {a} would have {n1:g} electrons round it ({nbd + db:g} bonds), "
                                  f"more than {'the duet of H' if el == 'H' else 'an octet'}: an arrow into it needs another "
                                  "that takes a pair away in the same step (the bond to a leaving group, or a pi bond onto its other atom)", [a], into(a))
            if len(issues) == n0_: self._geometry(arrows, A, f"{where}" + (f" -> {name(set(after.values()))}" if A else ""), add)
            if len(issues) > n0_ or partial_ or not A: continue   # (a fault above: comparing only repeats it)
            aat = {a.uid: a for m in A for a in m.atoms}
            if set(aat) == set(batoms) and all(x.charge == aat[u].charge and bool(x.radical) == bool(aat[u].radical) for u, x in batoms.items()) \
                    and all((lambda f: f is not None and f.order == b.order)(aat[b.a.uid].mol.find(aat[b.a.uid], aat[b.b.uid]))
                            for m in B for b in m.bonds) and sum(len(m.bonds) for m in A) == sum(len(m.bonds) for m in B):
                continue                                     # (the same structure drawn again, not the step's product)
            n1_ = len(issues); aat = {a.uid: a for m in A for a in m.atoms}
            for c in arrows:                               # SN2 at a stereocentre drawn in both steps: the nucleophile comes in
                C = c.dst                                  # opposite the leaving group, so the centre inverts
                if not isinstance(C, Atom) or Mol._elem(C) != "C" or C.uid not in aat: continue
                s_ = (c.src.a, c.src.b) if isinstance(c.src, Mid) else c.src     # (from a pi bond, an enolate's C=C: the
                if isinstance(s_, (LP, Atom)): nus = [(s_.atom if isinstance(s_, LP) else s_).uid]   # end that bonds to C)
                elif isinstance(s_, (tuple, list)) and C not in s_: nus = [z.uid for z in s_]
                else: continue
                lg = [x for d in arrows if isinstance(d.src, (tuple, list)) and C in d.src and isinstance(d.dst, Atom)
                      and d.dst in d.src and d.dst is not C for x in [d.dst.uid]]
                C2 = aat[C.uid]; nb = [n.uid for n in C.mol.nbrs(C)]; nb2 = [n.uid for n in C2.mol.nbrs(C2)]
                nus = [u for u in nus if u not in nb and u in nb2 and u != C.uid]
                if len(lg) != 1 or len(nus) != 1: continue
                nu = nus[0]
                if lg[0] not in nb or lg[0] in nb2: continue
                order = nb; order2 = [nu if u == lg[0] else u for u in nb]
                if sorted(order2) != sorted(nb2): continue
                h1, h2 = self._handed(C, order), self._handed(C2, order2)
                if h1 and h2 and h1 == h2:
                    add("issue", f"{where} -> {name(set(after.values()))}: SN2 at {C}: the nucleophile comes in opposite the "
                        "leaving group, so the centre inverts, but the next step shows it retained (swap the wedge and hash, "
                        "or draw the new group where the leaving group's opposite side was)", [C, C2], [c])
                elif h1 and not any(b.style in ("wedge", "hash", "wavy") for b in C2.mol.bonds if C2 in (b.a, b.b)):
                    add("note", f"{where} -> {name(set(after.values()))}: SN2 at {C}: drawn as a stereocentre, but the next "
                        "step draws it with no wedge or hash, so the inversion is lost (release() then join() gives the "
                        "nucleophile the leaving group's place on the other face; unbond() does not)", [C, C2], [c])
            hq = {}; fold = {}; mq = {}                    # protons on or off an atom with no arrow (H+ shorthand): the H
            for u, x in batoms.items():                    # folded into its label or implied on carbon, or an explicit H that
                X = aat.get(u)                             # tidy() folded in or unfold() drew out (not in the other step)
                if X is None or Mol._elem(x) == "H": continue
                fh = formula(X.mol, only={u})[0].get("H", 0) - formula(x.mol, only={u})[0].get("H", 0); fold[u] = fh
                dh = fh + sum(1 for n in X.mol.nbrs(X) if n.label == "H" and n.uid not in batoms) - \
                    sum(1 for n in x.mol.nbrs(x) if n.label == "H" and n.uid not in aat)
                if dh: hq[u] = dh
                mc = lambda z: sum(v for k_, v in label_formula(z.label).items() if k_ in ("Li", "Na", "K", "Cs", "Mg", "Zn")) if z.drawn else 0
                if mc(X) != mc(x): mq[u] = mc(X) - mc(x)     # a counter-ion written into the label (O-Li+ as OLi): an ion pair
            vb = lambda q: [x for x in self.validate(B, A, quiet=True, _arrows=arrows, _hq=q) if x.startswith(("bond ", "charge on", "radical on"))]
            bad = vb(None)
            if mq and bad: bad = min(bad, vb(mq), key=len)
            if hq and bad:
                bad2 = vb({u: hq.get(u, 0) + mq.get(u, 0) for u in set(hq) | set(mq)})
                if len(bad2) < len(bad):
                    if not any(re.search(r"H(?:_?3O)?\^?\{?\s*[+⁺⊕]", t) or re.search(r"\b(?:H2O|HF|HCl|HBr|HI|HCN|H2SO4|HNO3|"
                               r"H3PO4|TsOH|AcOH|HOAc|TFA|CSA|PPTS|NH4Cl)\b|(?i:acid|work-?up)", re.sub(r"[_{}$]", "", t))
                               for t in arrow_text):     # (an acid named on the arrow gives the proton: HCN, aq. HCl)
                        ws = [repr(batoms[u]) for u in hq]
                        add("note", f"{where} -> {name(set(after.values()))}: {', '.join(ws)} {'gains' if sum(hq.values()) > 0 else 'loses'} "
                                     "a proton that no arrow moves and no reaction arrow names: draw the proton transfer, write "
                                     "H⁺ on the arrow, or mark the step S.partial()")
                    bad = bad2
            near_m = {repr(z) for m in B + A for z in m.atoms if metal(z) or any(metal(n) for n in m.nbrs(z))}
            for x in bad:                                  # (bonds to a metal and ion pairs drawn as bonds, O-Li: not counted)
                if not any(r_ + ":" in x or r_ + "-" in x or x.endswith(r_) for r_ in near_m):
                    add("issue", f"{where} -> {name(set(after.values()))}: {x}")
            # atoms that come or go with no arrow to account for them: one that is gone although the arrows leave its bond
            # to a remaining atom in place, or one that is new and bonded to an atom of this step with no arrow making
            # that bond, unless a reaction arrow names it (-H2O, H3O+). A by-product an arrow released and left undrawn,
            # a spectator dropped, or a partner drawn alongside for the next step (a second aldehyde) is the drawing's
            # choice, not a fault.
            aat = {a.uid: a for m in A for a in m.atoms}
            written = [f for it in self.items if isinstance(it, RArrow) for side in (it.above, it.below)
                       for t in (side if isinstance(side, (list, tuple)) else [side]) if t is not None
                       for f in ([formula(t)[0]] if isinstance(t, Mol) else formulas_in(t) if t else [])]
            said = lambda c: any(all(f.get(k, 0) >= v for k, v in c.items()) for f in written)
            def frag(m, x, keep):                          # the atoms of x's fragment in m that pass keep
                seen_, todo = {x.uid}, [x]
                while todo:
                    y = todo.pop()
                    for z in m.nbrs(y):
                        if z.uid not in seen_ and keep(z): seen_.add(z.uid); todo.append(z)
                return seen_
            nm = f"{where} -> {name(set(after.values()))}"; done_ = set()
            for u, a in batoms.items():                    # gone, its bond to a kept atom still whole after the arrows
                if u in aat or u in done_: continue
                kept = [n for n in a.mol.nbrs(a) if n.uid in aat and (lambda b: b.style in ("plain", "wedge", "hash", "bold", "wavy")
                        and b.order + dE.get(frozenset((u, n.uid)), 0) / 2 > 1e-6)(a.mol.find(a, n))]
                if not kept: continue
                fr = frag(a.mol, a, lambda z: z.uid not in aat); done_ |= fr
                if a.label == "H" and len(fr) == 1 and fold.get(kept[0].uid, 0) > 0: continue    # (folded by tidy())
                f, q = formula(a.mol, only=fr)
                if not said(f):
                    add("note", f"{nm}: {hill(f)}{'+' * q if q > 0 else '-' * -q} on {kept[0]} is gone from the next step, but no "
                                 f"arrow breaks its bond to {kept[0]} and no reaction arrow names it: add the arrow, write it on the "
                                 "reaction arrow, or mark the step S.partial()", [z for z in a.mol.atoms if z.uid in fr] + [kept[0]])
            made = {frozenset(map(lambda z: z.uid, self._xatoms(c.dst) + self._xatoms(c.src))) for c in arrows}
            for u, a in aat.items():                       # new, bonded to an atom of this step with no arrow making the bond
                if u in batoms or u in done_: continue
                to = [n for n in a.mol.nbrs(a) if n.uid in batoms and not any(n.uid in k and len(k) > 1 for k in made)]
                if not to: continue
                fr = frag(a.mol, a, lambda z: z.uid not in batoms); done_ |= fr
                if a.label == "H" and len(fr) == 1 and fold.get(to[0].uid, 0) < 0: continue      # (drawn out by unfold())
                f, q = formula(a.mol, only=fr)
                if not said(f):
                    add("note", f"{nm}: {hill(f)}{'+' * q if q > 0 else '-' * -q} on {to[0]} is new in the next step, but no arrow "
                                 "brings it and no reaction arrow names it: draw the reagent with its arrow, write it on the "
                                 "reaction arrow, or mark the step S.partial()", [z for z in a.mol.atoms if z.uid in fr] + [to[0]])
            if len(issues) == n1_ and not hq and set(aat) == set(batoms) and formula(B)[0] == formula(A)[0] and formula(B)[1] != formula(A)[1]:
                add("issue", f"{nm}: the total charge goes from {formula(B)[1]:+d} to {formula(A)[1]:+d} with no atom gained or lost")
        for e in getattr(self, "extras", []):          # catalytic cycles: each named step against the oxidation states
            if e[0] != "cycle": continue               # written on its two stations
            cyc = e[1]; st_ = cyc["stations"]; n = len(st_); cur["of"] = cyc
            cur["step"] = [it for it, _ in st_ if isinstance(it, Mol)]
            for i, lab, _, _ in cyc.get("steps", []):
                if isinstance(lab, Mol): continue
                nm_ = re.sub(r"\s+", " ", re.sub(r"<[^>]*>", "", " ".join(self._lines(lab)))).strip()
                want = self._step_dox(nm_); o1, o2 = self._oxstate(st_[i][0], counted=True), self._oxstate(st_[(i + 1) % n][0], counted=True)
                if want is None or o1 is None or o2 is None or o1[0] != o2[0]: continue
                d = o2[1] - o1[1]
                if (want > 0 and d > 0) or (want < 0 and d < 0) or (want == 0 and d == 0): continue
                rn = lambda k: "0" if k == 0 else ["I", "II", "III", "IV", "V", "VI", "VII", "VIII"][k - 1]
                add("issue", f"cycle: the step '{nm_}' goes from {o1[0]}({rn(o1[1])}) to {o1[0]}({rn(o2[1])}), but "
                    + ("an oxidative addition raises the metal's oxidation state (by two; by one for a radical one)" if want > 0 else
                       "a reductive elimination lowers the metal's oxidation state by two" if want < 0 else
                       "this step leaves the metal's oxidation state unchanged")
                    + ": the step's name or a station's oxidation state is wrong")
        for e in getattr(self, "extras", []):          # catalytic cycles: each station's metal (drawn as a structure) at
            if e[0] != "cycle": continue               # most 18 electrons and its written oxidation state the one its
            cyc = e[1]; cur["of"] = cyc                # ligands give; nothing coming out that no input brings in
            for k, (it, _) in enumerate(cyc["stations"]):
                if not isinstance(it, Mol): continue
                cur["step"] = [it]; v = self._metal_count(it)
                if v is None: continue
                M, ne, ox, wr = v; rn = lambda k_: "0" if k_ == 0 else ["I", "II", "III", "IV", "V", "VI", "VII", "VIII"][k_ - 1] if 0 < k_ <= 8 else str(k_)
                if ne > 18:
                    add("issue", f"cycle: station {k} has {ne} electrons round {M} (its group's electrons, 2 per neutral "
                                 "donor, 1 per X ligand, n per eta-n ligand, less the charge): more than 18, so a ligand must "
                                 "leave first or one is drawn too many", [a for a in it.atoms if a.drawn and Mol._elem(a) == M])
                elif wr is not None and ox > wr:      # (fewer X drawn than the state needs: ligands left out, as usual)
                    add("issue", f"cycle: station {k} is written {M}({rn(wr)}), but its ligands make it {M}({rn(ox)}) (one "
                                 "per X ligand such as Ar, halide or H, none per neutral donor, plus the charge): a ligand or "
                                 "the oxidation state is wrong", [a for a in it.atoms if a.drawn and Mol._elem(a) == M])
            cur["step"] = [it for it, _ in cyc["stations"] if isinstance(it, Mol)]
            ins = [br[1] for br in cyc["branches"] if br[2] == "in"] + [f[1] for f in cyc.get("feeds", [])]
            outs = [br[1] for br in cyc["branches"] if br[2] == "out"]
            si, so = self._supply(ins), self._supply(outs)
            if si is not None:                         # (what the stations show came in too: a reagent drawn only there)
                si = si | self._supply([it for it, _ in cyc["stations"]], lenient=True)
            if ins and outs and si is not None and so is not None:
                miss = sorted(x for x in so if x not in si and x != "H")
                if miss:
                    add("note", f"cycle: {self._and(miss)} come{'s' if len(miss) == 1 else ''} out of the cycle (in {', '.join(self._lines(o)[0] if not isinstance(o, Mol) else hill(formula(o)[0]) for o in outs)}) "
                                "but no reagent going in brings it: a reagent is missing or a product is wrong")
        for e in getattr(self, "extras", []):          # energy profiles entered by hand: a point given as a transition state
            if e[0] != "profile" or "calc" in e[1]: continue   # lies above both neighbours (profile_calc checks its own)
            pf = e[1]; cur["step"] = []; cur["of"] = pf
            for pts, labs, nm2, sk in ((pf["pts"], pf["labs"], "", None), (pf["pts2"], pf["labs2"], " of the second pathway", pf.get("skip2"))):
                G = [q[1] if q else pf["pts"][k][1] for k, q in enumerate(pts)]
                L = [x if q else pf["labs"][k] for k, (x, q) in enumerate(zip(labs, pts))]   # (a shared point: the main one's)
                nm = lambda k: f"point {k}" + (f" ({L[k].s})" if isinstance(L[k], Text) and L[k].s.strip() else "")
                on = [k for k in range(len(pts)) if not (sk and sk[k])]      # (its neighbours across a point it skips)
                for i_, k in enumerate(on):
                    q = pts[k]
                    if not q or q[2] != "ts": continue
                    j = next((j for j in (on[i_ - 1] if i_ else -1, on[i_ + 1] if i_ + 1 < len(on) else -1) if j >= 0 and G[j] > G[k]), None)
                    if j is not None:
                        add("issue", f"energy profile{nm2}: {nm(k)} is a transition state but lies below {nm(j)}: a transition "
                                     "state is the highest point between its two neighbours (a submerged barrier hides a minimum "
                                     "between them: add it), or the energy or kind is wrong")
        mech = {id(a.mol) for c in self.curlies for x in (c.src, c.dst) for a in self._xatoms(x)}
        for sq in getattr(self, "_seqs", []):          # schemes: an element in a product that neither its starting material
            for i, it in enumerate(sq):                # nor the reagents written on the arrow bring (steps with curly arrows
                if not isinstance(it, RArrow) or it.kind not in ("->", "<-", "->>"): continue   # are the mechanism's)
                d = 1 if it.kind != "<-" else -1
                def seg(j, dd, text=False):
                    out = []
                    while 0 <= j < len(sq) and not isinstance(sq[j], RArrow):
                        if isinstance(sq[j], Group): out += [m for m in sq[j].mols if m.atoms]
                        elif isinstance(sq[j], Mol): out.append(sq[j])
                        elif text and isinstance(sq[j], Text) and not getattr(sq[j], "_made", False): out.append(sq[j])
                        j += dd
                    return out
                L, R = seg(i - d, -d, True), seg(i + d, d)[:1]   # (the product: the structure next to the arrow; what
                                                                 # follows a + may be the next step's reagent)
                txt = [t for side in (it.above, it.below) for t in (side if isinstance(side, (list, tuple)) else [side]) if t is not None]
                txt += [br[0] for br in getattr(it, "branches", []) if br[1] == "in"]
                if not txt or not [m for m in L if isinstance(m, Mol)] or not R or any(id(m) in mech for m in L + R): continue   # (no
                                                                 # reagent written: the arrow claims nothing about what is used)
                sl, sr = self._supply(L + txt), self._supply(R)
                if sl is None or sr is None or not self._supply(txt): continue   # (conditions alone, heat or hv, name
                                                                 # no reagent: as good as a bare arrow)
                miss = sorted(x for x in sr if x not in sl and x != "H")
                if miss:
                    cur["step"] = L + R; cur["of"] = None
                    add("note", f"scheme: {self._and(miss)} {'is' if len(miss) == 1 else 'are'} in the product ({', '.join(hill(formula(m)[0]) for m in R)}) but "
                                "neither the starting material nor the reagents on its arrow bring it: write the reagent on the "
                                "arrow, or check the product", [a for m in R for a in m.atoms if a.drawn and Mol._elem(a) in miss])
        ov = getattr(self, "_override", None)         # override(): the user's call stands; nothing is reported for it
        hide = lambda f: getattr(self, "_override_all", False) or any(m is x for m in f["step"] + [f["_of"]] for x in ov or ())
        self.findings = [{k: v for k, v in f.items() if k != "_of"} for f in found if not hide(f)]
        self._silenced = len(found) - len(self.findings)
        keep = {f["text"] for f in self.findings}
        return [x for x in issues if x is not None and x in keep], [x for x in warns if x in keep]
    def balance(self, before, after, quiet=False):
        """Mass balance between two steps (each a Mol or list of Mols): the atoms gained and lost as Hill formulas, and
        the net charge before and after. A loss or gain that no arrow text in the scene mentions is flagged, so a
        by-product dropped from the drawing (-H2O, -HBr) never vanishes silently. Returns {'lost', 'gained', 'charge'}."""
        fb, qb = formula(_step("balance", before)); fa, qa = formula(_step("balance", after))
        lost, gained = fb - fa, fa - fb
        texts = [t for it in self.items if isinstance(it, RArrow) for side in (it.above, it.below, [b[0] for b in it.branches])
                 for t in (side if isinstance(side, (list, tuple)) else [side]) if t is not None]
        texts += [b[1] for kind, cy in self.extras if kind == "cycle" for b in cy["branches"] if b[2] != "step"]
        written = [f for t in texts for f in ([formula(t)[0]] if isinstance(t, Mol) else formulas_in(t) if t else [])]
        net = {k: fa[k] - fb[k] for k in set(fa) | set(fb) if fa[k] != fb[k]}
        said = lambda c: not c or any(+f == +c for f in written) or self._sums_to(net, written)
        lines = []
        if lost: lines.append(f"lost {hill(lost)}" + ("" if said(lost) else " (no arrow mentions it)"))
        if gained: lines.append(f"gained {hill(gained)}" + ("" if said(gained) else " (no arrow mentions it)"))
        if qb != qa: lines.append(f"charge {qb:+d} before, {qa:+d} after")
        if not quiet: print("balance: " + ("; ".join(lines) if lines else "OK"))
        return {"lost": hill(lost), "gained": hill(gained), "charge": (qb, qa)}
    @staticmethod
    def _sums_to(net, written, most=10):
        """Whether some of the written formulas, each taken in (+1) or given off (-1) at most once, add up to the net
        change net ({element: count}): MeOH in and H2O out make an ester's CH2."""
        fs = list({tuple(sorted((+f).items())) for f in written if +f})
        if not net or len(fs) > most: return False
        goal = tuple(sorted(net.items())); reach = {()}
        for f in fs:
            new = set()
            for r in reach:
                d = dict(r)
                for sg in (1, -1):
                    e = dict(d)
                    for k, v in f: e[k] = e.get(k, 0) + sg * v
                    new.add(tuple(sorted((k, v) for k, v in e.items() if v)))
            reach |= new
            if goal in reach: return True
        return False
    def validate(self, before, after, quiet=False, _arrows=None, _hq=None):
        """Replay the curly arrows drawn on `before` (Mol or list of Mols) and compare the predicted bonds,
        formal charges and radicals with `after`, atom by atom (atoms matched by uid via Mol.copy). (_arrows: check()'s
        own selection of the step's arrows; its free ends are check()'s to report. _hq: charge to add per atom uid, for
        protons the next step shows gained or lost with no arrow, as H+ written on the reaction arrow.)"""
        B, A = _step("validate", before), _step("validate", after)
        batoms = {a.uid: a for m in B for a in m.atoms}; aatoms = {a.uid: a for m in A for a in m.atoms}
        def inb(x):
            if isinstance(x, LP): return x.atom.uid in batoms and batoms[x.atom.uid] is x.atom
            if isinstance(x, Atom): return x.uid in batoms and batoms[x.uid] is x
            if isinstance(x, Mid): return inb(x.a) and inb(x.b)
            if isinstance(x, (tuple, list)): return all(inb(y) for y in x)
            return False
        arrows = [c for c in self.curlies if inb(c.src) and inb(c.dst)] if _arrows is None else _arrows
        issues = []
        free = lambda x: not (isinstance(x, (LP, Atom, Mid)) or isinstance(x, (tuple, list)) and any(isinstance(y, Atom) for y in x))
        end = lambda x: f"({float(x[0]):g}, {float(x[1]):g})" if free(x) else repr(x)
        for c in self.curlies if _arrows is None else ():   # an arrow with a free end (a point) moves no electrons: unchecked
            if (free(c.src) and inb(c.dst)) or (inb(c.src) and free(c.dst)):
                issues.append(f"arrow {end(c.src)} -> {end(c.dst)} has a free end (a point): it moves no electrons, so it was not checked")
        dN, dE = self._replay(arrows, aatoms, issues)
        bo = lambda m, x, y: (lambda b: 0 if b is None or b.style in ("dot",) else (0.5 if b.style == "dash" else b.order))(m.find(x, y))
        common = [u for u in batoms if u in aatoms]
        used = {a.uid: a for c in arrows for x in (c.src, c.dst) for a in self._xatoms(x)}
        gone = [a for u, a in used.items() if u not in aatoms]          # (a by-product left out is balance()'s to weigh)
        fq = lambda m: (sorted(formula(m)[0].items()), formula(m)[1])
        spare = [fq(b) for b in B if b.atoms and not any(a.uid in aatoms for a in b.atoms)]   # (a spectator made afresh in
        fresh = []                                                                            # both steps is not the
        for m in A:                                                                           # by-product: one for one)
            if not m.atoms or any(a.uid in batoms for a in m.atoms): continue
            if fq(m) in spare: spare.remove(fq(m))
            else: fresh.append(m)
        if not common:
            same = sorted(formula(B)[0].items()) == sorted(formula(A)[0].items()) and formula(B)[1] == formula(A)[1]
            issues.append("the steps share no atoms (the next one is not built from this one with copy()): nothing was compared"
                          + ("; they have the same atoms: make the next one with copy() of this one and change "
                             "its bonds and charges" if same else ""))
        elif used and len(gone) == len(used):
            issues.append("no atom the arrows use is in the next step (build it with copy(), and split() a by-product off): "
                          "the arrows were not checked")
        elif gone and fresh and all(formula(fresh)[0].get(Mol._elem(a), 0) for a in gone):   # a by-product drawn afresh
            fq = [formula(m) for m in fresh]
            issues.append(f"{', '.join(map(repr, gone))} of the arrows {'is' if len(gone) == 1 else 'are'} not in the next step, "
                          f"whose {', '.join(hill(f) + ('+' * q if q > 0 else '-' * -q) for f, q in fq)} "
                          f"{'is' if len(fq) == 1 else 'are'} made afresh: split() "
                          "the by-product off a copy() so it is compared (or leave it out: balance() weighs it)")
        for u, v in itertools.combinations(common, 2):
            x, y = batoms[u], batoms[v]
            if x.mol is not y.mol and (x.mol.find(x, y) is None): before_o = 0
            else: before_o = bo(x.mol, x, y)
            e = dE.get(frozenset((u, v)), 0)
            if e % 2: issues.append(f"odd number of electrons moved into {x}-{y} (a fishhook is missing its partner)")
            pred = before_o + e / 2; X, Y = aatoms[u], aatoms[v]
            after_o = bo(X.mol, X, Y) if X.mol is Y.mol else 0
            if abs(pred - after_o) > 1e-6 and not (before_o % 1 or after_o % 1):
                issues.append(f"bond {x}-{y}: arrows give order {pred:g}, next step shows {after_o:g}")
        def share(u, k, v):           # u's share of the v electrons arrows moved into bond k: half, but a dative bond's
            w = next(iter(k - {u}), u)    # (in either step) are all its donor's, so lp -> acceptor drawn as a dative bond
            def part(x, y, e):            # changes no charge (join(donor, acceptor, style="dative"): Et3N->BF3)
                b = x.mol.find(x, y) if y is not None and x.mol is y.mol else None
                return e / 2 if b is None or b.style != "dative" else (e if b.a is x else 0)
            x, y, X, Y = batoms[u], batoms.get(w), aatoms[u], aatoms.get(w)
            e0 = 2 * bo(x.mol, x, y) if y is not None and x.mol is y.mol else 0
            return part(X, Y, e0 + v) - part(x, y, e0)
        for u in common:
            x, X = batoms[u], aatoms[u]
            eb = sum(share(u, k, v) for k, v in dE.items() if u in k)
            dfc = -dN.get(u, 0) - eb + (_hq or {}).get(u, 0)
            if abs(x.charge + dfc - X.charge) > 1e-6:
                issues.append(f"charge on {x}: arrows give {x.charge + dfc:+g}, next step shows {X.charge:+d}")
            rad = bool(x.radical) ^ bool(dN.get(u, 0) % 2)
            if rad != bool(X.radical): issues.append(f"radical on {x}: arrows give {'a radical' if rad else 'none'}, next step shows {'a radical' if X.radical else 'none'}")
        if not quiet: print("validate: OK" if not issues else "validate:\n  " + "\n  ".join(dict.fromkeys(issues)))
        return list(dict.fromkeys(issues))
    def _replay(self, arrows, aatoms, issues):
        """The electrons the arrows move: (dN, dE), lone electrons gained per atom uid and electrons gained per bond
        (frozenset of two uids). aatoms: the next step's atoms by uid, which tell where a pi bond's electrons go (empty
        when there is none). Faults in the arrows themselves go into issues."""
        dN, dE = {}, {}
        key = lambda x, y: frozenset((x.uid, y.uid))
        def addN(a, v): dN[a.uid] = dN.get(a.uid, 0) + v
        def addE(x, y, v): dE[key(x, y)] = dE.get(key(x, y), 0) + v
        hit = {}                                   # atoms each arrow attacks (its target atom, or the ends of a forming bond)
        for c in arrows: hit[id(c)] = {y.uid for y in self._hit(c)}
        for c in arrows:
            n = 2 if c.kind == "full" else 1; s, d = c.src, c.dst; srcatoms = []
            if isinstance(s, Mid): s = (s.a, s.b)              # a bond's electrons, the arrow drawn from its middle
            if isinstance(s, LP):
                if c.kind == "fish": issues.append(f"fishhook from a lone pair on {s.atom}: use a full arrow")
                addN(s.atom, -n); srcatoms = [s.atom]
            elif isinstance(s, Atom):
                if c.kind == "full" and s.radical and s.charge >= 0: issues.append(f"two-electron arrow from radical {s}: use fish()")
                addN(s, -n); srcatoms = [s]
            elif isinstance(s, (tuple, list)):
                if s[0].mol.find(*s) is None: issues.append(f"arrow tail on {s[0]}-{s[1]} but no bond is drawn there")
                addE(s[0], s[1], -n); srcatoms = list(s)
            else: issues.append("arrow tail must be a lone pair, atom or bond"); continue
            if isinstance(d, Atom):
                if isinstance(s, (tuple, list)) and d in s: addN(d, n)
                elif isinstance(s, (tuple, list)):
                    # a bond's electrons onto an atom bonded to one of its ends: a 1,2-shift, the group at the other end moving
                    # with them (C2-R onto C1+ makes R-C1); if another arrow takes that group (a base removing the H), they
                    # stay behind and make the double bond instead (E1). Otherwise the end the next step bonds to d (a pi
                    # bond attacking an electrophile), or if that does not tell, the nearer one (distances mean nothing
                    # across items, and can mislead inside one: the Breslow C2=Ca onto PhCHO).
                    others = set().union(*[hit[id(x)] for x in arrows if x is not c])
                    e = self._shift_end(s, d); w = getattr(c, "near", None) or self._migrant(s, d, others) or (e[0] if e else None)
                    if w is None:
                        X = [z for z in s if z.uid in aatoms and d.uid in aatoms and aatoms[z.uid].mol is aatoms[d.uid].mol
                             and aatoms[z.uid].mol.find(aatoms[z.uid], aatoms[d.uid]) is not None]
                        w = X[0] if len(X) == 1 else None
                    if w is None and s[0].mol.find(*s) is not None and s[0].mol.find(*s).order == 1 and \
                            [z.label for z in s].count("H") == 1:   # a sigma bond's H goes over (a hydride shift)
                        w = next(z for z in s if z.label == "H")
                    w = w or min(s, key=lambda z: norm(z.xy - d.xy)); addE(w, d, n)
                else: addE(srcatoms[0], d, n)
            elif isinstance(d, Mid): addE(d.a, d.b, n)
            elif isinstance(d, (tuple, list)): addE(d[0], d[1], n)
        return dN, dE
    @staticmethod
    def continuity(*steps, tol=0.25, quiet=False):
        """Atoms that persist between consecutive steps (same uid via Mol.copy) but move relative to the
        rest of the molecule. Each step is a Mol or a list of Mols. Returns a list of messages. Deliberate moves are
        not reported: atoms laid out by join(), swung by swing() or placed by dock()-style helpers (deprotonate,
        protonate, attack) in either of the two steps."""
        out = []
        def mols(s): return _step("continuity", s)
        def atoms(s): return {a.uid: a for m in mols(s) for a in m.atoms}
        for i in range(len(steps) - 1):
            A, B = atoms(steps[i]), atoms(steps[i + 1]); common = [u for u in A if u in B]
            if not common: out.append(f"step {i + 1}->{i + 2}: the steps share no atoms (build each step from the last with copy())")
            if len(common) < 2: continue
            by = {}; moved = set().union(*[getattr(m, "_moved", set()) for m in mols(steps[i]) + mols(steps[i + 1])])
            for u in common:
                if u not in moved: by.setdefault((id(A[u].mol), id(B[u].mol)), []).append(u)
            for grp in by.values():
                d = np.array([B[u].xy - A[u].xy for u in grp]); shift = np.median(d, axis=0)
                for u, dv in zip(grp, d):
                    mv = norm(dv - shift)
                    if mv > tol: out.append(f"step {i + 1}->{i + 2}: {A[u]!r} moved {mv:.2f} BU")
        if not quiet: print("continuity: OK" if not out else "continuity:\n  " + "\n  ".join(out))
        return out
    def review(self, out="review.png", dpi=900):
        """Close-up sheet of every molecule and every curly arrow, for the mandatory visual check."""
        return self.zoom(out, dpi, mols=True)
    def zoom(self, out="zoom.png", dpi=900, pad=10.0, mols=False):
        """Contact sheet of close-ups of every curly arrow (and with mols=True every molecule) for visual QA; the whole
        figure, saved beside it as <name>_full.png, is the sheet when there is nothing to zoom into. Returns out."""
        from PIL import Image, ImageDraw
        root, ext = os.path.splitext(out); tmp = root + "_full.png"; self.save(tmp, dpi=dpi); _, _, X0, Y1 = self._last
        im = Image.open(tmp).convert("RGBA"); s = dpi / 72; tiles = []    # (a close-up reaching past the figure's edge:
                                                                          # transparent there, so the sheet stays white)
        if mols:
            for mi, m in enumerate(self.mols):
                x0, y0, x1, y1 = self._mol_box(m, curlies=False, prep=False); x0 -= pad; y0 -= pad; x1 += pad; y1 += pad
                t = im.crop((int((x0 - X0) * s), int((Y1 - y1) * s), int((x1 - X0) * s), int((Y1 - y0) * s)))
                t.thumbnail((520, 520)); tiles.append((f"mol {mi}", t))
        for i, c in enumerate(self.curlies):
            P = np.vstack([c._pts, c._head, c._ctrl]); x0, y0 = P.min(0) - pad; x1, y1 = P.max(0) + pad
            t = im.crop((int((x0 - X0) * s), int((Y1 - y1) * s), int((x1 - X0) * s), int((Y1 - y0) * s)))
            t.thumbnail((520, 520)); tiles.append((f"#{i}", t))
        if not tiles: sheet = Image.new("RGB", im.size, "white"); sheet.paste(im, (0, 0), im)
        else:
            W = 540; cols = 3; rows = (len(tiles) + cols - 1) // cols
            sheet = Image.new("RGB", (W * cols, 560 * rows), "white"); d = ImageDraw.Draw(sheet)
            for k, (lab, t) in enumerate(tiles):
                x, y = (k % cols) * W + 10, (k // cols) * 560 + 30; sheet.paste(t, (x, y), t); d.text((x, y - 22), lab, fill="blue")
        sheet.save(out, None if ext else "PNG"); return out


def layout_hits(layout, left, top):
    """The elements of a layout map (save(layout=...): a path or the loaded dict) whose boxes overlap a region given as
    percentages from the image's left and top edges, as a figure comment gives it: left=(40, 53), top=(69, 92). Returns
    the elements, each with "inside" (the share of its box within the region), most inside first."""
    d = json.load(open(layout)) if isinstance(layout, (str, os.PathLike)) else layout
    (l0, l1), (t0, t1) = sorted(v / 100.0 for v in left), sorted(v / 100.0 for v in top); hits = []
    for k, e in enumerate(d["elements"]):
        w = max(0.0, min(l1, e["left"][1]) - max(l0, e["left"][0])); h = max(0.0, min(t1, e["top"][1]) - max(t0, e["top"][0]))
        if w > 0 and h > 0:
            a = max(1e-9, (e["left"][1] - e["left"][0]) * (e["top"][1] - e["top"][0]))
            hits.append((-round(min(1.0, w * h / a), 3), k, dict(e, inside=round(min(1.0, w * h / a), 3))))
    return [x[2] for x in sorted(hits, key=lambda x: (x[0], x[1]))]


def side_by_side(original, drawn, out="compare.png", crop=None, height=1000, gap=40):
    """The original (sketch, photo, slide) and the redrawn figure side by side at one height, as a PNG, to compare them
    element by element. crop=(x0, y0, x1, y1), fractions of the original, zooms into one part of it. Returns out."""
    from PIL import Image
    def load(p):
        im = Image.open(p)
        if im.mode in ("RGBA", "LA", "P"):
            im = im.convert("RGBA"); bg = Image.new("RGBA", im.size, "white"); bg.alpha_composite(im); im = bg
        return im.convert("RGB")
    a, b = load(original), load(drawn)
    if crop:
        w, h = a.size; a = a.crop((int(crop[0] * w), int(crop[1] * h), int(crop[2] * w), int(crop[3] * h)))
    a, b = (im.resize((max(1, round(im.size[0] * height / im.size[1])), height), Image.LANCZOS) for im in (a, b))
    c = Image.new("RGB", (a.size[0] + gap + b.size[0], height), "white"); c.paste(a, (0, 0)); c.paste(b, (a.size[0] + gap, 0))
    c.save(out); return out
