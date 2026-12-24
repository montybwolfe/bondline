"""bondline engine: Scene methods for reaction energy profiles, a Scene mixin: S.profile(), its layout (_pf_fit,
_pf_deltas), its drawing (_profile_prims, from _build_) and check()'s _profile_issues(). The house convention is in
the class comment."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
from ._core import *  # noqa: F401,F403


class _SceneProfile:
    # House convention (after Clayden): free energy up, reaction coordinate across, both axes
    # with arrowheads; a short level bar at every stationary point; transition states labelled above their bar (a drawn
    # TS in brackets with ‡), minima below theirs; ΔG‡ and ΔG° as double-headed vertical arrows whose heads touch dashed
    # guides run out from the two levels, the symbol (and value) beside the arrow.
    PF_DX = {"curve": 3.2, "levels": 2.8}   # BU: starting centre-to-centre spacing of the points (grows to fit)
    PF_BAR = {"curve": 0.6, "levels": 1.6}  # BU: a point's level bar (in the curve, its flat top or bottom)
    PF_GAP = 0.35                            # BU: white kept between the parts of a profile
    PF_LAB = 0.4                             # BU: a label's distance from its bar
    PF_HANDLE = 0.42                         # the curve's handles, as a fraction of the spacing (round wells and peaks)
    PF_GREY = "#8C8C8C"                      # the second pathway
    PF_DASH = (2.5, 2.0)                     # pt (x bond/14.4): links and guides, fitted to start and end on a whole dash

    def profile(self, points, style="curve", deltas=None, height=6.0, unit="kJ mol^{−1}", ylabel=None,
                xlabel="reaction coordinate", path2=None, deltas2=(), scale=None, quantity="G", numbers=True):
        """Reaction energy profile. points: [(label, G), ...] in order along the reaction, or (label, G, kind) with
        kind "ts" or "min"; a point higher than both neighbours is a transition state unless kind says otherwise.
        label: text, a structure (Mol; a transition state's is bracketed with ‡) or None. style="curve": the textbook
        smooth curve with a short flat at each level; style="levels": the computational diagram, bold bars joined by
        dashed lines, each G printed by its bar. deltas: [(i, j)] or (i, j, text): a double-headed arrow between the
        levels of points i and j with dashed guides, labelled ΔG‡ (when either point is a transition state) or ΔG°, with
        the difference. height: BU between the lowest and highest level. path2: a second pathway on the same axes
        (catalysed vs uncatalysed, kinetic vs thermodynamic), drawn in grey: one entry per point, None where it runs
        through the main path's point, "skip" where it has no point (it runs on to its next one: SN2 against SN1,
        concerted against stepwise; not at either end), else (label, G) or (label, G, kind); deltas2 index it the
        same way. scale: a
        numbered energy axis, True (a round step) or the step in `unit`. quantity: "G", "H" or "E", the symbol on the axis
        and the arrows (ΔH‡, ΔE...). The unit goes on the axis when it has one (the
        levels style, or scale), else after each ΔG value. No energies known: leave G out of every point ("R", (label,
        "ts") or (label, "min"); with no kinds given they alternate, minimum first) for the textbook sketch, its first
        barrier the highest and downhill overall. numbers=False: the G values set the heights and are not printed. Both
        draw ΔG‡ (up to the highest transition state) and ΔG° without values unless deltas= says otherwise ([]: none).
        Returns the profile."""
        if quantity not in ("G", "H", "E"): raise ValueError(f"profile(): quantity {quantity!r}: use 'G', 'H' or 'E'")
        if style not in self.PF_DX: raise ValueError(f"profile(): style {style!r}: use 'curve' or 'levels'")
        if not isinstance(points, (list, tuple)) or len(points) < 2:
            raise ValueError("profile(): give at least two points, [(label, G), ...]")
        num = lambda p: isinstance(p, (list, tuple)) and len(p) > 1 and isinstance(p[1], (int, float, np.number))
        if not any(num(p) for p in list(points) + list(path2 or [])): points, path2 = self._pf_sketch(points, path2); numbers = False
        pts = [self._pf_point(p, f"point {k}") for k, p in enumerate(points)]; n = len(pts)
        if path2 is not None:
            sk = lambda p: isinstance(p, str) and p == "skip"
            if not isinstance(path2, (list, tuple)) or len(path2) != n or all(p is None or sk(p) for p in path2):
                raise ValueError(f"profile(): path2: give one entry per point ({n}), None where it runs through the main "
                                 "path's point, \"skip\" where it has none, and at least one point of its own")
            if sk(path2[0]) or sk(path2[-1]):
                raise ValueError("profile(): path2: \"skip\" is for a point between the ends: the second pathway starts and "
                                 "ends at a point (None: the main path's)")
            skip2 = [sk(p) for p in path2]
            pts2 = [None if p is None or sk(p) else self._pf_point(p, f"path2 point {k}") for k, p in enumerate(path2)]
        else: pts2 = [None] * n; skip2 = [False] * n
        if not (isinstance(height, (int, float)) and height > 0): raise ValueError(f"profile(): height {height!r}: give BU > 0")
        if not (scale is None or scale is True or (isinstance(scale, (int, float)) and not isinstance(scale, bool) and scale > 0)):
            raise ValueError(f"profile(): scale {scale!r}: give True or the step between numbers, > 0")
        Gs = [p[1] for p in pts]; Ga = Gs + [p[1] for p in pts2 if p]
        if max(Ga) - min(Ga) <= 0: raise ValueError("profile(): the points all have one energy: nothing to draw")
        for path, sk_ in ((pts, [False] * n), (pts2, skip2)):
            eff = [q[1] if q else Gs[k] for k, q in enumerate(path)]
            on = [k for k in range(n) if not sk_[k]]        # (the stations the path passes: its neighbours across a skip)
            for i_, k in enumerate(on):
                p = path[k]
                if p and p[2] is None:
                    p[2] = "ts" if 0 < i_ < len(on) - 1 and eff[k] > eff[on[i_ - 1]] and eff[k] > eff[on[i_ + 1]] else "min"
        dec = max(self._pf_dec(p) for p in list(points) + [q for q, k in zip(path2 or [], skip2) if q is not None and not k])
        if not numbers and scale is not None: raise ValueError("profile(): scale: a numbered axis needs energies to number")
        on_axis = numbers and (style == "levels" or scale is not None)
        if deltas is None:                               # (no values to print: the two arrows that say what the heights mean)
            top = max((k for k in range(n) if pts[k][2] == "ts"), key=lambda k: pts[k][1], default=0)
            deltas = () if numbers else ([(min(range(top), key=lambda k: pts[k][1]), top)] if top else []) + ([] if pts2[-1] else [(0, n - 1)])
            deltas = [d for d in deltas if pts[d[0]][1] != pts[d[1]][1]]
        def labels(path):
            out = []
            for p in path:
                lab = p[0] if p else None
                if isinstance(lab, Mol):
                    self.add(lab)
                    if p[2] == "ts": self.brackets(lab, charge="‡")
                    out.append(lab)
                else: out.append(self._pf_text(lab) if lab else None)
            return out
        labs, labs2 = labels(pts), labels(pts2)
        val = lambda path: [self._pf_text(self._pf_num(p[1], dec)) if p and style == "levels" and numbers else None for p in path]
        vals2 = val(pts2)
        for t in labs2 + vals2:                          # (the second pathway's text in its grey)
            if isinstance(t, Text): t.color = self.PF_GREY
        dl = []
        for path, ds, nm in ((0, deltas, "delta"), (1, deltas2, "deltas2 entry")):
            for d in ds:
                if not isinstance(d, (list, tuple)) or len(d) not in (2, 3) or not all(
                        isinstance(i, int) and not isinstance(i, bool) and -n <= i < n for i in d[:2]) or d[0] % n == d[1] % n:
                    raise ValueError(f"profile(): {nm} {d!r}: give (i, j) or (i, j, text), two different point indices")
                if path and any(skip2[k % n] for k in d[:2]):
                    raise ValueError(f"profile(): {nm} {d!r}: the second pathway has no point at {[k for k in d[:2] if skip2[k % n]][0]}")
                lv = [(k, 1) if path and pts2[k] else (k, 0) for k in (d[0] % n, d[1] % n)]
                pi, pj = [(pts2 if p else pts)[k] for k, p in lv]
                if len(d) == 3: alts = [d[2]]
                else:                                    # (on two lines where one has no room)
                    two = pi[2] == pj[2] == "ts"                 # (two TSs: the difference of barriers, ΔΔG‡)
                    sym = f"{'ΔΔ' if two else 'Δ'}<i>{quantity}</i>" + ("^‡" if "ts" in (pi[2], pj[2]) else "" if quantity == "E" else "°")
                    dv = pi[1] - pj[1] if pi[2] == "ts" and not two else pj[1] - pi[1]   # (a barrier is G(TS) − G(min),
                    v = self._pf_num(dv, dec) + ("" if on_axis else f" {unit}")          # whichever end is given first)
                    alts = [f"{sym} = {v}", f"{sym} =\n{v}"] if numbers else [sym]
                dl.append({"i": lv[0][0], "j": lv[1][0], "lv": lv, "path": path, "text": self._pf_text(alts[0]), "alts": alts})
                if path: dl[-1]["text"].color = self.PF_GREY
        pf = {"pts": pts, "pts2": pts2, "skip2": skip2, "style": style, "labs": labs, "labs2": labs2, "vals": val(pts), "vals2": vals2,
              "deltas": dl, "height": float(height), "scale": scale, "dec": dec,
              "ylabel": self._pf_text(ylabel if ylabel is not None else
                                      (f"{'Δ' if style == 'levels' else ''}<i>{quantity}</i>\n({unit})" if on_axis else f"<i>{quantity}</i>")),
              "xlabel": self._pf_text(xlabel) if xlabel else None}
        self._pf_fit(pf); self.extras.append(("profile", pf)); return pf

    @staticmethod
    def _pf_sketch(points, path2):
        """Heights for a profile given without energies: reactants 0, the first transition state 100, later ones 75,
        intermediates 45, products -45. The second pathway runs lower (a catalyst), or, with a product of its own,
        over a higher barrier to a lower product (thermodynamic against kinetic)."""
        def ent(p, k, n):
            lab, kind = p if isinstance(p, (list, tuple)) and len(p) == 2 else (p, None)
            if kind is None:
                if n % 2 == 0: raise ValueError('profile(): an even number of points with no energies: say which are transition '
                                                'states, (label, "ts"), and which minima, (label, "min")')
                kind = "ts" if k % 2 else "min"
            return lab, kind
        n = len(points); es = [ent(p, k, n) for k, p in enumerate(points)]; ts = [k for k, e in enumerate(es) if e[1] == "ts"]
        G = lambda k, kind: (100 if k == ts[0] else 75) if kind == "ts" else 0 if k == 0 else -45 if k == n - 1 else 45
        out = [(lab, G(k, kind), kind) for k, (lab, kind) in enumerate(es)]
        if path2 is None or len(path2) != n: return out, path2
        own = path2[-1] is not None; q = []
        for k, p in enumerate(path2):
            if p is None or (isinstance(p, str) and p == "skip"): q.append(p); continue
            lab, kind = ent(p, k, n); q.append((lab, (130 if own else 60) if kind == "ts" else -95 if k == n - 1 else 30, kind))
        return out, q
    def _pf_point(self, p, nm):
        if not isinstance(p, (list, tuple)) or len(p) not in (2, 3):
            raise ValueError(f"profile(): {nm} is {p!r}: give (label, G) or (label, G, kind)")
        lab, G = p[0], p[1]; kind = p[2] if len(p) == 3 else None
        if isinstance(G, bool) or not isinstance(G, (int, float, np.number)) or not math.isfinite(G):
            raise ValueError(f"profile(): {nm}'s energy {G!r} is not a number")
        if kind not in (None, "ts", "min"): raise ValueError(f"profile(): {nm}'s kind {kind!r}: use 'ts' or 'min'")
        if not (lab is None or isinstance(lab, (str, Mol))):
            raise ValueError(f"profile(): {nm}'s label: give text, a structure (Mol) or None")
        return [lab, float(G), kind]

    @staticmethod
    def _pf_dec(p):
        """Decimal places a point's energy was given with (at most 2): 95 -> 0, 95.3 -> 1, 0.0 -> 1."""
        G = p[1]
        if isinstance(G, (int, np.integer)): return 0
        r = repr(float(G)); return min(2, len(r.split(".")[1])) if "." in r and "e" not in r else 2
    @staticmethod
    def _pf_num(v, dec):
        s = f"{abs(v):.{dec}f}"; return ("−" if float(s) and v < 0 else "") + s
    def _pf_text(self, s):
        t = Text(s); self.items.append(t); t._pf = True; return t

    # ---------- layout (pt)
    def _pf_box(self, lab):
        if not isinstance(lab, Text): return self._ibox(Group(lab))
        key = (lab.s, lab.ha, lab.va, lab.size); memo = self.__dict__.setdefault("_pf_memo", {})   # (text boxes move with
        if key not in memo: memo[key] = np.array(self._item_geo(Text(lab.s, 0.0, 0.0, lab.size, lab.ha, lab.va))["box"])   # their
        return tuple(memo[key] + (lab.x, lab.y, lab.x, lab.y))                                                       # text)
    @staticmethod
    def _pf_gaps(a, Bx):
        """White (pt) between box a (or an axis-aligned segment as a flat box) and each of the boxes Bx."""
        Bx = np.asarray(Bx, float).reshape(-1, 4)
        dx = np.maximum(Bx[:, 0] - a[2], a[0] - Bx[:, 2]); dy = np.maximum(Bx[:, 1] - a[3], a[1] - Bx[:, 3])
        return np.where((dx < 0) & (dy < 0), np.maximum(dx, dy), np.hypot(np.maximum(dx, 0), np.maximum(dy, 0)))
    @classmethod
    def _pf_gap(cls, a, Bx):
        """Least white (pt) between box a (or an axis-aligned segment as a flat box) and the boxes Bx; inf for none."""
        g = cls._pf_gaps(a, Bx); return float(g.min()) if len(g) else math.inf
    @staticmethod
    def _pf_pdist(P, b):
        """Least distance (pt) from the points P to box b (0 inside)."""
        dx = np.maximum(np.maximum(b[0] - P[:, 0], P[:, 0] - b[2]), 0); dy = np.maximum(np.maximum(b[1] - P[:, 1], P[:, 1] - b[3]), 0)
        return float(np.hypot(dx, dy).min()) if len(P) else math.inf
    def _pf_put(self, lab, cx, y, up):
        """Set a label centred on cx with its near edge at y (above the point: its bottom; below: its top)."""
        if isinstance(lab, Text):
            lab.x, lab.y, lab.ha, lab.va = cx, y, "center", "bottom" if up else "top"
            b = self._pf_box(lab)                        # (the ink's edge at y, whatever the line's descent)
            lab.y += (y - b[1]) if up else (y - b[3])
        else:
            b = self._pf_box(lab); lab.move((cx - (b[0] + b[2]) / 2) / self.st.bond, (y - (b[1] if up else b[3])) / self.st.bond)
        return self._pf_box(lab)
    def _pf_lines(self, pf, xs, ys, ys2):
        """The profile's own lines (pt): [(points, segment index or -1, kind)], kind 'curve', 'bar' or 'link' (+ '2' for
        the second pathway). In the curve style the bars are the curve's flat tops and bottoms, the main path listed in
        path order (one stroke, no bar over the curve); in the levels style dashed links join the bar ends. The second
        pathway has only its own pieces: a bar at each of its own points, and a curve or link wherever one end is its,
        or where it runs past a point it skips (from the point before to the one after)."""
        B = self.st.bond; n = len(xs); out = []; bw = self.PF_BAR[pf["style"]] * B / 2; lv = pf["style"] == "levels"
        span = max(ys + [y for y in ys2 if y is not None]) - min(ys + [y for y in ys2 if y is not None])
        dx0 = self.PF_DX["curve"] * B; a = self.PF_HANDLE
        def seg(p, q, m=40):
            d = q[0] - p[0]
            return bezier([np.array(p), np.array([p[0] + a * d, p[1]]), np.array([q[0] - a * d, q[1]]), np.array(q)], m)
        def run(end, k, y, kind):                        # a short run in and out: down into a well, up to a peak
            s_ = 1 if kind == "min" else -1; o = (-1 if end == 0 else 1); e = xs[k] + o * bw
            P = seg((e, y), (e + o * (dx0 - 2 * bw), y + s_ * 0.6 * span), 60); P = P[np.abs(P[:, 0] - xs[k]) <= 0.45 * dx0]
            return P[::-1] if end == 0 else P
        for path, Y, sfx in ((pf["pts"], ys, ""), (pf["pts2"], ys2, "2")):
            own = [bool(p) for p in path] if sfx else [True] * n
            if not any(own): continue
            Y = [Y[k] if own[k] else ys[k] for k in range(n)]
            on = [k for k in range(n) if not (sfx and pf["skip2"][k])]
            both = [bool(pf["pts2"][k]) for k in (0, n - 1)]   # (an end where both paths have a point gets no run)
            if not lv and own[0] and not both[0]: out.append((run(0, 0, Y[0], path[0][2]), -1, "curve" + sfx))
            for i_, k in enumerate(on):
                if own[k]: out.append((np.array([[xs[k] - bw, Y[k]], [xs[k] + bw, Y[k]]]), k, "bar" + sfx))
                k2 = on[i_ + 1] if i_ + 1 < len(on) else None
                if k2 is not None and (own[k] or own[k2] or k2 > k + 1):
                    p, q = (xs[k] + bw, Y[k]), (xs[k2] - bw, Y[k2])
                    out.append((np.array([p, q]), k, "link" + sfx) if lv else (seg(p, q), k, "curve" + sfx))
            if not lv and own[n - 1] and not both[1]: out.append((run(1, n - 1, Y[n - 1], path[n - 1][2]), -1, "curve" + sfx))
        return out
    @staticmethod
    def _pf_dense(P, step=1.0):
        """Points every `step` pt along a polyline."""
        P = np.asarray(P, float); out = [P[:1]]
        for p, q in zip(P[:-1], P[1:]):
            L = norm(q - p); m = max(1, int(L / step)); out.append(p + (q - p) * (np.arange(1, m + 1)[:, None] / m))
        return np.vstack(out)
    def _pf_fit(self, pf):
        """Place the points, their labels and the ΔG arrows: the spacing between two points grows (0.25 BU at a time)
        while a label there runs into the profile's lines or another label, or a ΔG arrow between them finds no clean
        place; then the axes go round it all."""
        st = self.st; B = st.bond; pts = pf["pts"]; n = len(pts); c = self.PF_GAP * B; lg = self.PF_LAB * B
        Ga = [p[1] for p in pts] + [p[1] for p in pf["pts2"] if p]; G0 = min(Ga); s = pf["height"] * B / (max(Ga) - G0)
        ys = [(p[1] - G0) * s for p in pts]; ys2 = [(p[1] - G0) * s if p else None for p in pf["pts2"]]
        gaps = [self.PF_DX[pf["style"]] * B] * (n - 1)
        ndg = 0; cur = snap = None; skip = []          # (an arrow that room can't make clean gives the room back)
        for _ in range(200):
            xs = [0.0] + list(np.cumsum(gaps)); boxes = []          # (box, station, path)
            for k in range(n):                   # (where both paths have a point: in the curve the labels go
                ent = [(pi, Y[k], path[k][2], (vals[k], labs[k]) if pf["style"] == "levels" else (labs[k],))   # apart; in
                       for path, Y, labs, vals, pi in ((pts, ys, pf["labs"], pf["vals"], 0),                 # the levels
                                                       (pf["pts2"], ys2, pf["labs2"], pf["vals2"], 1)) if path[k]]   # style
                if len(ent) == 2 and ent[0][2] != ent[1][2]:          # (a TS of one path over a well of the other:
                    run_ = [(e, e[2] == "ts") for e in ent]           # each labelled on its own side, as alone)
                elif len(ent) == 2 and ent[0][1] != ent[1][1]:        # both stack on the main point's side, past the
                    hi_ = max(ent, key=lambda e: e[1])                # outer bar, its own text nearest)
                    if pf["style"] == "curve": run_ = [(e, e is hi_) for e in ent]
                    else:
                        up = ent[0][2] == "ts"; out_ = hi_ if up else min(ent, key=lambda e: e[1])
                        run_ = [(out_, up), (ent[1] if out_ is ent[0] else ent[0], up)]
                else: run_ = [(e, e[2] == "ts") for e in ent]
                y = None
                for (pi, yk, _, labl), up in run_:
                    if y is None or pf["style"] == "curve" or ent[0][2] != ent[-1][2]: y = yk + (lg if up else -lg)
                    for lab in labl:
                        if lab is None: continue
                        b = self._pf_put(lab, xs[k], y, up); boxes.append((b, k, pi))
                        y = (b[3] if up else b[1]) + (0.4 * B if up else -0.4 * B)
            lines = self._pf_lines(pf, xs, ys, ys2)
            grow = self._pf_clash(lines, boxes, c); dgeo = bad = None
            if grow is None:
                dgeo, bad = self._pf_deltas(pf, xs, ys, ys2, lines, boxes, skip)
                if bad is not None:
                    grow = range(min(bad["i"], bad["j"]), max(bad["i"], bad["j"]))
                    if bad is not cur: cur, snap = bad, (list(gaps), ndg)
            if grow is None or not len(grow) or ndg > 40 or max(gaps[k] for k in grow) > 4 * self.PF_DX[pf["style"]] * B:
                if bad is not None and snap[0] != gaps:  # (ΔG arrows get at most 10 BU more room, a gap at most 4x its start)
                    (gaps, ndg), cur = snap, None; skip.append(bad); continue
                break
            if dgeo is not None: ndg += 1
            for k in grow: gaps[k] += 0.25 * B
        pf["dgeo"] = dgeo if dgeo is not None else self._pf_deltas(pf, xs, ys, ys2, lines, boxes, skip)[0]
        pf["crowded"] = self._pf_clash(lines, boxes, c) is not None
        pf["xs"], pf["ys"], pf["ys2"], pf["lines"] = xs, ys, ys2, lines
        ink = [P for P, _, _ in lines] + [np.array([b[:2], b[2:]]) for b, _, _ in boxes]
        for g in pf["dgeo"]: ink += [np.array([[g["x"] - st.head_w, g["a0"]], [g["x"] + st.head_w, g["a1"]]]), np.array([g["box"][:2], g["box"][2:]])]
        A = np.vstack(ink); x0, y0 = A.min(0) - 0.8 * B; x1, y1 = A.max(0) + 0.8 * B
        pf["axes"] = (x0, y0, x1, y1); left = x0
        pf["ticks"] = []
        if pf["scale"] is not None:                      # a numbered axis: ticks out to the left, numbers beside them
            step = pf["scale"] if pf["scale"] is not True else self._pf_step(max(Ga) - G0)
            dec = 0 if abs(step - round(step)) < 1e-9 else min(2, len(repr(float(step)).split(".")[1]))
            lo_, hi_ = max(G0 + y0 / s, math.floor(G0 / step) * step), min(G0 + (y1 - st.head_len - 0.3 * B) / s, math.ceil(max(Ga) / step) * step)
            for m in range(math.ceil(lo_ / step - 1e-9), math.floor(hi_ / step + 1e-9) + 1):   # (the levels' range, rounded out)
                y = (m * step - G0) * s; t = self._pf_text(self._pf_num(m * step, dec))
                t.x, t.y, t.ha, t.va = x0 - 0.45 * B, y, "right", "center"; pf["ticks"].append((y, t))
                left = min(left, self._pf_box(t)[0])
        yl, xl = pf["ylabel"], pf["xlabel"]
        yl.x, yl.y, yl.ha, yl.va = left - 0.35 * B, (y0 + y1) / 2, "right", "center"
        if xl is not None: xl.x, xl.y, xl.ha, xl.va = (x0 + x1) / 2, y0 - 0.35 * B, "center", "top"
    @staticmethod
    def _pf_step(r):
        """A round step giving four to seven numbers over the range r."""
        e = 10.0 ** math.floor(math.log10(r)); return next(m * e for m in (0.1, 0.2, 0.25, 0.5, 1, 2, 2.5, 5, 10) if r / (m * e) <= 6)
    def _pf_clash(self, lines, boxes, c):
        """The gaps to widen for the first clash among the labels (with the lines, or with each other), else None."""
        for b, k, pi in boxes:
            for P, sgi, kind in lines:
                if kind == ("bar2" if pi else "bar") and sgi == k: continue
                D = self._pf_dense(P)
                if self._pf_pdist(D, b) < c:
                    if kind.startswith("bar"): return range(min(k, sgi), max(k, sgi))
                    return [sgi] if sgi >= 0 else []
        for (b1, k1, p1), (b2, k2, p2) in itertools.combinations(boxes, 2):
            if (k1, p1) != (k2, p2) and box_gap(b1, b2) < c: return range(min(k1, k2), max(k1, k2))
        return None
    def _pf_deltas(self, pf, xs, ys, ys2, lines, boxes, skip=()):
        """Each ΔG arrow at the best clean x: (geometry list, the first delta with no clean place or None). An arrow
        stays clear of the lines and labels, its label too; a guide may cross the curve (as in textbooks) at a cost, never
        a label. Cheapest: few crossings, short guides, the far side of i from j avoided, the label right of the arrow."""
        st = self.st; B = st.bond; c = self.PF_GAP * B; bw = self.PF_BAR[pf["style"]] * B / 2
        dense = [(self._pf_dense(P), kind) for P, _, kind in lines]
        allp = np.vstack([D[::2] for D, _ in dense]); Y = lambda k, p: ys2[k] if p else ys[k]
        obst = [b for b, _, _ in boxes]; out = []; first_bad = None
        W = st.margin; lwg = 0.6 * st.lw; stp = 0.25; XL, XR = min(xs) - 3 * B, max(xs) + 4 * B
        lwk = {"bar": st.bold if pf["style"] == "levels" else st.lw, "link": 0.8 * st.lw, "curve": st.lw}
        lwk.update({kd + "2": w for kd, w in lwk.items()})
        fine = [(self._pf_dense(P, stp), sgi, kind) for P, sgi, kind in lines]
        gm = {}; lim = [XL, XR]                          # (lim: the guides' x range, wider for a column arrow)
        def gmask(k, p, dr):                             # a guide from level k (of path p) towards dr (+1 right): the x
            if (k, p, dr, *lim) not in gm:               # grid and where it is drawn: W of white, measured along it,
                y = Y(k, p); e = xs[k] + dr * bw; Q, R = [], []   # from every line it meets (the curve or link leaving its
                for D, sgi, kind in fine:                # level, its own bar's end, any line it crosses), so its start
                    if kind == ("bar2" if p else "bar") and sgi == k: continue   # and its breaks look the same
                    D = D[np.abs(D[:, 1] - y) < B]; Q.append(D); R.append(np.full(len(D), (lwk[kind] + lwg) / 2))
                Q = np.vstack(Q); R = np.concatenate(R)
                X = e + dr * np.arange(0, max(0.0, dr * ((lim[1] if dr > 0 else lim[0]) - e)) + stp, stp)
                dmin = np.full(len(X), np.inf)
                if len(Q):
                    for c0 in range(0, len(X), 512):
                        dmin[c0:c0 + 512] = np.min(np.hypot(X[c0:c0 + 512, None] - Q[None, :, 0], y - Q[None, :, 1]) - R, axis=1)
                bad = dmin < 0                           # (where its ink would touch a line)
                bad[np.abs(X - e) < 1e-9] = True         # (its own bar's end counts as a line it meets)
                nW = int(round(W / stp)); ok = np.convolve(bad.astype(int), np.ones(2 * nW + 1, int), "same") == 0
                gm[(k, p, dr, *lim)] = (X, ok)
            return gm[(k, p, dr, *lim)]
        def runs(k, p, xa):                              # the drawn pieces of the guide from level k to the arrow at xa
            dr = 1 if xa > xs[k] else -1; X, ok = gmask(k, p, dr); m = dr * (xa - X) >= -1e-9; Xm = X[m]
            d = np.diff(np.r_[False, ok[m], False].astype(int)); s0 = np.flatnonzero(d == 1); s1 = np.flatnonzero(d == -1) - 1
            rr = [[Xm[a], Xm[b]] for a, b in zip(s0, s1)]
            if rr and s1[-1] == len(Xm) - 1: rr[-1][1] = xa
            return [(a, b, Y(k, p)) for a, b in rr if abs(b - a) >= 1.5 or b == xa]
        HARD = 100.0                                     # (a candidate breaking a rule costs this per rule: the best
        order = sorted(range(len(pf["deltas"])), key=lambda k: (abs(pf["deltas"][k]["i"] - pf["deltas"][k]["j"]), k))
        h = st.head_len; hw = st.head_w                  # of a crowded lot is still drawn, and check() names it); the
        def place(dt, prev, cands, gmin=1.5):                      # nearest pairs first
            (i, pi), (j, pj) = dt["lv"]; lo, hi = sorted((Y(i, pi), Y(j, pj)))
            ox = (h + 0.5 * B) if hi - lo < 2.4 * h else 0.0      # too short for heads inside: they point in from outside
            a0, a1 = lo - ox, hi + ox                               # (a dimension line's convention)
            best = None
            for xa in cands:
                xa = float(xa); cost = 0.0                # (right under a level too: the head touching its bar, as
                P = allp
                if not ox:                                # (the bar of the level it touches, and the curve along it)
                    for k, p in dt["lv"]:
                        if abs(xa - xs[k]) < bw: P = P[~((np.abs(P[:, 0] - xs[k]) < bw - 0.5) & (np.hypot(P[:, 0] - xa, P[:, 1] - Y(k, p)) < h))]
                if len(P) and np.min(_segs_dist(P, np.array([[xa, a0, xa, a1]]))) < c + hw: cost += HARD   # in textbooks)
                if self._pf_gap((xa, a0, xa, a1), obst + [g["box"] for g in prev]) < c: cost += HARD
                if any(abs(xa - g["x"]) < B + 2 * hw and g["a0"] <= a1 + 1e-6 and a0 <= g["a1"] + 1e-6 for g in prev): cost += HARD   # (heads on one level too)
                guides, gruns = [], []                    # (a guide: its whole run, start to arrow, and the pieces drawn)
                for k, p in dt["lv"]:
                    if abs(xa - xs[k]) <= bw: continue
                    rr = runs(k, p, xa)
                    if not rr or rr[-1][1] != xa: cost += HARD; continue   # (its tip off the guide)
                    guides.append((rr[0][0], xa, Y(k, p))); gruns += rr; cost += 3 * (len(rr) - 1)
                ob_ = obst + [g["box"] for g in prev]     # (and per label one runs through: the least bad of a hopeless lot
                gg = np.concatenate([self._pf_gaps((min(g0, g1), y, max(g0, g1), y), ob_) for g0, g1, y in guides] + [[]])   # crosses
                cost += HARD * max(int((gg < gmin).any()), int((gg <= 0).sum()))                                            # fewest)
                cost += sum(0.3 * abs(g1 - g0) / B for g0, g1, y in guides)
                cost += sum(HARD for g0, g1, y in guides for P, sgi, kind in lines if kind.startswith("bar") and abs(P[0][1] - y) > 1e-6
                            and (sgi, int(kind == "bar2")) not in dt["lv"]      # (never close past another point's bar,
                            and abs(P[0][1] - y) < 0.3 * B and min(g0, g1) < P[1][0] and P[0][0] < max(g0, g1))   # between it
                                                                                                # and its label)
                cost += sum(4 for g in prev for g0, g1, y in g["guides"] if lo < y < hi and min(g0, g1) < xa < max(g0, g1))
                cost += sum(4 for g in prev for g0, g1, y in guides if g["lo"] < y < g["hi"] and min(g0, g1) < g["x"] < max(g0, g1))
                if (xa - xs[i]) * (xs[j] - xs[i]) < 0: cost += 1.0
                if best is not None and cost >= best[0]: continue
                t = dt["text"]; mid = (lo + hi) / 2; opts = []
                for na, alt in enumerate(dt["alts"]):
                    t.s = alt; th = (lambda b: b[3] - b[1])(self._pf_box(t)); room = max(0.0, (hi - lo - th) / 2 - c)
                    opts += [(na, alt, sd, y_) for y_ in [mid] + [mid + sg * d for d in np.arange(0.25 * B, room + 1e-6, 0.25 * B)
                                                                   for sg in (-1, 1)] for sd in (1, -1)]
                for na, alt, side, yy in opts:            # beside the middle, else slid along the arrow, else on two lines
                    t.s, t.ha, t.va = alt, ("left" if side > 0 else "right"), "center"
                    t.x, t.y = xa + side * (hw + 0.2 * B), yy
                    k_ = cost + (0 if side > 0 else 0.2) + 0.15 * abs(yy - mid) / B + 1.5 * na
                    if best is not None and k_ >= best[0]: continue
                    tb = self._pf_box(t)
                    segs = [(min(g0, g1), y, max(g0, g1), y) for g in prev for g0, g1, y in g["guides"]] + \
                           [(g["x"], g["a0"], g["x"], g["a1"]) for g in prev] + [(min(g0, g1), y, max(g0, g1), y) for g0, g1, y in guides]
                    if self._pf_pdist(allp, tb) < c or self._pf_gap(tb, segs) < c: k_ += HARD
                    k_ += HARD * int((self._pf_gaps(tb, ob_) < c).sum())      # (per label it would run into)
                    if best is None or k_ < best[0] - 1e-9: best = (k_, xa, side, guides, tb, yy, alt, gruns)
            k_, xa, side, guides, tb, yy, alt, gruns = best
            return k_, (side, yy, alt), {"x": xa, "lo": lo, "hi": hi, "a0": a0, "a1": a1, "guides": guides, "runs": gruns,
                                         "box": tb, "clean": k_ < HARD, "i": i, "j": j, "lv": dt["lv"], "path": dt["path"]}
        def put(dt, side, yy, alt, g):                   # (its text where the chosen candidate put it)
            t = dt["text"]; t.s, t.ha, t.va = alt, ("left" if side > 0 else "right"), "center"
            t.x, t.y = g["x"] + side * (hw + 0.2 * B), yy
        dts = []
        for dt in (pf["deltas"][k] for k in order):
            (i, _), (j, _) = dt["lv"]; xl, xr = min(xs[i], xs[j]) - 3 * B, max(xs) + 4 * B
            k_, tx, g = place(dt, list(out), sorted(set(np.round(np.arange(xl, xr + 1e-6, 0.25 * B), 6)) | {round(xs[i], 6), round(xs[j], 6)}))
            if k_ >= HARD and first_bad is None and not any(dt is d for d in skip): first_bad = dt
            put(dt, *tx, g); out.append(g); dts.append((dt, tx))
        for n_, (dt, tx) in enumerate(dts):              # an arrow room could not make clean (growth gave up on it): in its
            if out[n_]["clean"] or not any(dt is d for d in skip): continue   # own column past another arrow and its label,
            prev = out[:n_] + out[n_ + 1:]               # outside or inside (the arrows placed clean stay where they are)
            cs = set()
            for g in prev:
                r0, l0 = max(g["x"] + hw, g["box"][2]) + c + hw, min(g["x"] - hw, g["box"][0]) - c - hw
                cs |= {round(r0 + m * 0.25 * B, 6) for m in range(13)} | {round(l0 - m * 0.25 * B, 6) for m in range(13)}
            if not cs: continue
            lim[:] = [min(XL, min(cs) - B), max(XR, max(cs) + B)]
            k_, tx2, g = place(dt, prev, sorted(cs), c); lim[:] = [XL, XR]   # (its long guides pass labels by c)
            if k_ < HARD: out[n_] = g; tx = tx2
            put(dt, *tx, out[n_])
        return out, first_bad

    # ---------- drawing
    def _pf_dashed(self, p, q, lw, out, col=None):
        """A dashed straight line p -> q that starts and ends on a whole dash (the pattern stretched or shrunk to fit)."""
        k = self.st.bond / 14.4; d, g = self.PF_DASH[0] * k, self.PF_DASH[1] * k; L = norm(q - p)
        m = max(1, int(round((L + g) / (d + g)))); f = L / (m * d + (m - 1) * g)
        out.append(("line", [p, q], lw, col or self.st.ink, (d * f, g * f) if m > 1 else None, "butt"))
    def _profile_prims(self, pf):
        st = self.st; B = st.bond; out = []; lines = pf["lines"]; hl = 0.4 * st.lw
        main = np.vstack([self._pf_dense(P, 0.25) for P, _, kind in lines if not kind.endswith("2")])
        def apart(P, w):                                  # a dashed link of the second pathway where it has left the
            D = self._pf_dense(P, 0.25); ok = np.ones(len(D), bool)   # main one's (no two dash patterns on top of each other)
            for c0 in range(0, len(D), 512):
                Dc = D[c0:c0 + 512]; ok[c0:c0 + 512] = np.min(np.hypot(Dc[:, None, 0] - main[None, :, 0], Dc[:, None, 1] - main[None, :, 1]), axis=1) >= w
            if not ok.any(): return []                    # (only its ends: where it crosses the main line it runs on
            w_ = np.flatnonzero(ok); return [D[w_[0]:w_[-1] + 1]] if w_[-1] - w_[0] > 6 else []   # underneath, unbroken,
                                                          # so the two sides don't look offset)
        for sfx, col in (("2", self.PF_GREY), ("", st.ink)):   # (the second pathway first, under the main one)
            if pf["style"] == "curve":
                if sfx:                                   # (its own pieces whole, from the shared point: drawn under the
                    out += [("line", list(P), st.lw, col, None, "round")   # main line, it peels out of it smoothly)
                            for P, _, kind in lines if kind in ("curve2", "bar2")]
                else:                                     # one stroke: run-in, flat bottoms and tops, run-out
                    P = np.vstack([L for L, _, kind in lines if kind in ("curve", "bar")])
                    out.append(("line", list(P[np.r_[True, np.hypot(*np.diff(P, axis=0).T) > 1e-6]]), st.lw, col, None, "round"))
                continue
            for P, _, kind in lines:                      # a link leaves its bar's corner: its square end tucked under
                if kind != "link" + sfx: continue         # the bar (drawn after it), none of it past the bar's end
                p, q = np.array(P[0], float), np.array(P[1], float); u = (q - p) / norm(q - p); t = hl * abs(u[1])
                if not sfx: self._pf_dashed(p - [t, 0], q + [t, 0], 0.8 * st.lw, out, col); continue
                for Q in apart(np.array([p, q]), 0.4 * st.lw):
                    a_, b_ = Q[0], Q[-1]
                    if norm(a_ - p) < 1e-6: a_ = p - [t, 0]
                    if norm(b_ - q) < 1e-6: b_ = q + [t, 0]
                    self._pf_dashed(a_, b_, 0.8 * st.lw, out, col)
            out += [("line", list(P), st.bold, col, None, "butt") for P, _, kind in lines if kind == "bar" + sfx]
        runs = {}                                         # guides on one level that overlap are drawn as one
        for g in pf["dgeo"]:
            for g0, g1, y in g.get("runs", []): runs.setdefault((round(y, 6), g["path"]), []).append(sorted((g0, g1)))
        gap = self.PF_DASH[1] * B / 14.4
        for (y, pth), R in sorted(runs.items(), key=lambda kv: kv[0][1]):
            R.sort(); M = [R[0]]
            for a, b in R[1:]:
                if a <= M[-1][1] + 1e-6: M[-1][1] = max(M[-1][1], b)
                else: M.append([a, b])
            if pth:                                       # (a grey guide along a black one on a shared level: only the
                for a0, b0 in runs.get((y, 0), []):       # part past it, a dash gap on, not two patterns on one line)
                    M = [s for a, b in M for s in ([[a, b]] if b <= a0 or a >= b0 else
                                                   [s for s in ([a, a0 - gap], [b0 + gap, b]) if s[1] - s[0] >= 1.5])]
                if not M: continue
            for g in pf["dgeo"]:                          # a guide crossing another ΔG arrow is broken there, keeping
                x = g["x"]                                # the margin it keeps from the profile's own lines
                ink = [(g["lo"], g["hi"])] if g["a0"] >= g["lo"] else [(g["a0"], g["lo"]), (g["hi"], g["a1"])]
                if not any(u + 1e-6 < y < v - 1e-6 for u, v in ink): continue
                near = min(abs(y - t) for t in (g["lo"], g["hi"])) < st.head_len   # (beside a head: its full width)
                w = (st.head_w if near else st.lw / 2) + st.margin + 0.3 * st.lw
                M = [s for a, b in M for s in ([[a, b]] if b <= x - w or a >= x + w else
                                               [s for s in ([a, x - w], [x + w, b]) if s[1] - s[0] >= 1.5])]
            for a, b in M: self._pf_dashed(np.array([a, y]), np.array([b, y]), 0.6 * st.lw, out, self.PF_GREY if pth else None)
        for g in pf["dgeo"]:
            h = st.head_len; x = g["x"]; col = self.PF_GREY if g["path"] else st.ink; n0 = len(out)
            if g["a0"] < g["lo"]:                         # too short for heads inside: two short arrows pointing in
                out.append(("line", [np.array([x, g["a1"]]), np.array([x, g["hi"] + 0.8 * h])], st.lw, st.ink, None, "butt"))
                out.append(("line", [np.array([x, g["a0"]]), np.array([x, g["lo"] - 0.8 * h])], st.lw, st.ink, None, "butt"))
                out += [self._head(np.array([x, g["hi"]]), np.array([0, -1.0])), self._head(np.array([x, g["lo"]]), np.array([0, 1.0]))]
            else:
                out.append(("line", [np.array([x, g["lo"] + 0.8 * h]), np.array([x, g["hi"] - 0.8 * h])], st.lw, st.ink, None, "butt"))
                out += [self._head(np.array([x, g["hi"]]), np.array([0, 1.0])), self._head(np.array([x, g["lo"]]), np.array([0, -1.0]))]
            out[n0:] = [(p[0], p[1], col) if p[0] == "poly" else p[:3] + (col,) + p[4:] for p in out[n0:]]
        x0, y0, x1, y1 = pf["axes"]; h = st.head_len
        out.append(("line", [np.array([x0, y1 - 0.8 * h]), np.array([x0, y0]), np.array([x1 - 0.8 * h, y0])], st.lw, st.ink, None, "butt"))
        out += [self._head(np.array([x0, y1]), np.array([0, 1.0])), self._head(np.array([x1, y0]), np.array([1.0, 0]))]
        out += [("line", [np.array([x0, y]), np.array([x0 - 0.25 * B, y])], st.lw, st.ink, None, "butt") for y, _ in pf["ticks"]]
        return out
    def _profile_issues(self):
        """check(): what the layout could not make clean."""
        st = self.st; issues = []
        for ex in self.extras:
            if ex[0] != "profile": continue
            pf = ex[1]
            if pf["crowded"]: issues.append("a label of the energy profile runs into its lines or another label: give it more height=")
            issues += pf.get("calc_issues", [])
            Q = []                                       # its lines, arrows and axes keep clear of every structure (one
            for pr in self._profile_prims(pf):           # set beside it by hand: the profile stands at x = 0, y = 0)
                P = np.asarray(pr[1], float)
                if pr[0] == "poly": P = np.vstack([P, P[:1]])
                if pr[0] in ("line", "poly") and len(P) > 1:
                    seg = np.diff(P, axis=0)
                    Q += [P[k] + seg[k] * t for k in range(len(seg)) for t in np.linspace(0, 1, max(2, int(np.hypot(*seg[k]) / 0.4) + 1))]
            Q = np.array(Q).reshape(-1, 2)
            for m in self.mols if len(Q) else ():
                E = np.array([(*q[i], *q[i + 1]) for b in m.bonds for pr in (b._prims or ()) if pr[0] == "line"
                              for q in [np.asarray(pr[1], float)] for i in range(len(q) - 1)]).reshape(-1, 4)
                H = [h for a in m.atoms if a._g and not a.hidden for g in a._g for h in g["hulls"]]
                if H: E = np.vstack([E] + [np.hstack([h, np.roll(h, -1, axis=0)]) for h in H])
                if not len(E): continue
                lo_, hi_ = E.reshape(-1, 2).min(0) - 3, E.reshape(-1, 2).max(0) + 3
                Qm = Q[((Q >= lo_) & (Q <= hi_)).all(1)]
                if len(Qm) and float(_segs_dist(Qm, E).min()) < st.lw + 1.0 * st.bond / 14.4:
                    issues.append(f"the energy profile runs into a structure ({m.atoms[0]}...): place it clear of the profile "
                                  "(row(y=) or place(); the profile stands with its first point at x = 0, its lowest level at y = 0)")
            for g in pf["dgeo"]:
                nm = f"the arrow between points {g['i']} and {g['j']}" + (" of the second pathway" if g["path"] else "")
                if not g["clean"]: issues.append(f"{nm} finds no place clear of the profile and its labels: give the profile more height= or fewer deltas")
                if g["hi"] - g["lo"] < 0.1 * st.bond:
                    issues.append(f"{nm} measures nothing: the two levels are {g['hi'] - g['lo']:.1f} pt apart")
        return issues
