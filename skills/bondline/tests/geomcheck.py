"""Geometry check of what the engine actually drew: the Scene's primitives after layout (the lines, polygons and label
glyphs save() renders), read only. It finds the small drawing faults an eye misses at review zoom.

check(S, smiles=None) -> findings, one dict per fault: {"rule", "where" (atom ids as the debug overlay names them,
mol.name-or-index), "xy" (BU), "msg"}. Rules (lw is the bond line width, BU the bond length):

  empty vertex     an unlabelled atom that no drawn stroke reaches (every bond there ends more than 0.3 lw short of it,
                   none of them meeting other ink there): a bridge of two hashes trimmed at their wide ends
  short end        one bond's stroke ends short of its unlabelled atom (> 0.3 lw) without meeting another stroke there
                   (hashes are left to "empty vertex": their bars stop short of a vertex by design)
  stub             a wedge or hash whose narrow end is an atom with no other drawn bond and no label
  butt shows       at a vertex where 2+ strokes meet, a butt end of a line shows: what lies just beyond it (0.05 lw) is white
                   for more than 0.3 lw of its width (a notch where no join fills the corner, a step where two ends do not
                   meet, a nub where an end runs past the other line's edge). Inner lines of double bonds and the side
                   lines of triple bonds end in the open by design and are not looked at, nor ends at an angle under 40 deg
                   (bevelled).
  collinear wedge  the one wedge or hash at a centre with four drawn bonds within 15 deg of 180 deg from another bond, the
                   other two at least 75 deg from it, the cross within 15 deg of level and upright: it reads as a Fischer
                   projection (ergotamine's C2'). The same cross turned further (a 17-ethynyl steroid's C17) is left alone.
  ambiguous wedge  a wedge or hash between two stereocentres whose wide-end centre has no stereobond of its own, so it can
                   be read as that centre's (not where either centre is a bridgehead: the cage fixes it, and a
                   wedge from a bridgehead, as in an endo norbornene adduct drawn in perspective, is read as the other's)
  label on bond    a bond line or wedge running into an atom label's glyphs (another atom's: a bond stops at its own label)
  label overlap    two atom labels' glyphs overlapping
  crossing         two bonds crossing with neither broken where they cross (a floating substituent's bond is meant to:
                   one from a hidden anchor, or one whose bare end lies within 0.5 BU past the middle of the bond it crosses)
  close atoms      two atoms that show (a label, or a bond drawn to them) closer than 0.5 BU (not a Newman projection's
                   front and back atom)
  pixel step       a join as the renderer draws it (S._draw, at DPI, twice, half a pixel apart) differs from the
                   coverage its outline gives (its strokes and fills as one path, 6 x 6 samples a pixel) by more than STEP
                   of full ink in some pixel: a piece snapped to the pixel grid beside lines that are not (a step at a
                   square ring's corner), or two pieces anti-aliased on their own (a pale seam). Pixels within reach of
                   any other ink (dots, wavy and round-ended lines, orbitals, arrows) are not looked at.
  upright species  a lone species of two atoms, or three in a line, every atom labelled, no metal (a complex keeps its
                   ligands' geometry), no curly arrow on it, and carried over from another structure in the figure (its
                   atoms' uids: a by-product or a piece left behind, laid out by split() or release(): H-B, HO-Me), whose
                   ends lie more than TILT from level: it is written left to right. A reagent an arrow starts or ends on is
                   drawn at the angle its arrows need, a bent triatomic has its own shape, and a species built on its own
                   (N#O+ standing alone) is the script's layout: all are left alone.
  template         from_smiles molecules only: the TEMPLATES entry the skeleton matches, and whether the drawing uses it
                   (reported as info, never a fault, unless expect= names another outcome)

template_use(m, smiles=None) -> (name or None, used: bool) for a from_smiles molecule.

CLI:  python3 bondline/tests/geomcheck.py [--engine DIR] SCRIPT [SCRIPT ...]
      runs each figure script (as tools/boot.py does: in its own process, its own temporary folder) and checks every
      Scene it saves into that folder (a trial render saved elsewhere, as /tmp/_x.png to judge a spot, is not a figure);
      prints the findings per saved figure, or OK. --templates also prints which template each from_smiles molecule
      used; --keep DIR leaves the renders in DIR/<script>/; --json OUT writes the results, each figure's with "frame"
      (the image's top-left corner and width in pt, pt per BU) to find a finding's xy in its PNG. Exit status 1 if
      anything was found.
"""
import sys, os, re, math, json, subprocess, tempfile

DPI = 300            # the join test renders at this resolution (a step is up to a pixel at any)
PHASES = (0.0, 0.5)  # the figure drawn twice, half a pixel apart (an edge snapped to the grid moves 1/4 px or more in one)
STEP = 0.25          # a rendered pixel this far from the outline's own coverage (a fraction of full ink) is a step
TOL = 0.3            # gaps and exposures below TOL * lw are invisible at print size
COLLINEAR = 15.0     # deg from 180
CLOSE = 0.5          # BU
BEVEL = 40.0         # deg: below this the engine bevels a join (its mitre would run past 3 half-widths)
CROSS = 75.0         # deg: a stereobond in line with one bond and this far from both others stands in a cross
TILT = 30.0          # deg: a lone by-product's ends steeper than a zigzag bond read as stood on end
AXIS = 15.0          # deg: a cross this near level and upright reads as a Fischer projection (one turned further, as every
                     # gem-disubstituted five-ring centre is drawn, 168/84/84 deg, e.g. a 17-ethynyl steroid's C17, reads as an X)


def _np():
    import numpy as np
    return np


class _Ink:
    """Point-in-ink tests over a list of primitives (as _build returns them), with a bounding-box prefilter."""
    def __init__(self, prims, st):
        np = _np(); from matplotlib.path import Path
        self.items = []
        for pr in prims:
            k = pr[0]
            if k == "line":
                P = np.asarray(pr[1], float)
                if len(P) < 2: continue
                w = pr[2] / 2; cap = pr[5] if len(pr) > 5 else "round"; d = pr[4]
                lo, hi = P.min(0) - w, P.max(0) + w
                self.items.append((lo, hi, ("line", P, w, cap, d), pr))
            elif k in ("poly", "orb"):
                P = np.asarray(pr[1], float)
                if len(P) < 3: continue
                self.items.append((P.min(0), P.max(0), ("poly", Path(np.vstack([P, P[:1]]), closed=True)), pr))
            elif k == "circle":
                c = np.asarray(pr[1], float); r = pr[2]; w = (pr[5] if len(pr) > 5 else 0.8 * st.lw) / 2
                self.items.append((c - r - w, c + r + w, ("ring", c, r, w, bool(pr[4])), pr))
            elif k == "dot":
                c = np.asarray(pr[1], float); r = pr[2]
                self.items.append((c - r, c + r, ("ring", c, r / 2, r / 2, True), pr))
        self.lo = np.array([i[0] for i in self.items]) if self.items else np.zeros((0, 2))
        self.hi = np.array([i[1] for i in self.items]) if self.items else np.zeros((0, 2))

    @staticmethod
    def _line(X, P, w, cap, d):
        np = _np(); out = np.zeros(len(X), bool); s0 = 0.0
        for A, B in zip(P[:-1], P[1:]):
            v = B - A; L = float(np.hypot(*v))
            if L < 1e-9:
                if cap == "round": out |= np.hypot(*(X - A).T) <= w
                continue
            u = v / L; Y = X - A; t = Y @ u; s = Y @ np.array([-u[1], u[0]])
            if cap == "round":
                tc = np.clip(t, 0, L); inn = np.hypot(t - tc, s) <= w
            else:
                e = w if cap == "projecting" else 0.0
                inn = (t >= -e) & (t <= L + e) & (np.abs(s) <= w)
            if d:                                                  # dashes from the line's start, in data units
                on, off = d[0], d[1]
                if on > 0.2:
                    ph = np.mod(s0 + np.clip(t, 0, L), on + off); inn &= ph <= on
                else:                                              # dots: round caps round each dot
                    per = on + off; k = np.round((s0 + t) / per); c = k * per - s0
                    inn = (np.hypot(t - c, s) <= w) & (c >= -1e-6) & (c <= L + 1e-6)
            out |= inn; s0 += L
        return out

    def hit(self, X, skip=()):
        """bool per point of X (N x 2): inside some primitive's ink (those in skip, by identity, left out)."""
        np = _np(); X = np.atleast_2d(np.asarray(X, float)); out = np.zeros(len(X), bool)
        if not self.items: return out
        lo, hi = X.min(0), X.max(0)
        near = np.nonzero((self.lo[:, 0] <= hi[0]) & (self.hi[:, 0] >= lo[0]) & (self.lo[:, 1] <= hi[1]) & (self.hi[:, 1] >= lo[1]))[0]
        sk = {id(p) for p in skip}
        for i in near:
            _, _, g, pr = self.items[i]
            if id(pr) in sk: continue
            if g[0] == "line": out |= self._line(X, *g[1:])
            elif g[0] == "poly": out |= g[1].contains_points(X)
            else:
                d = np.hypot(*(X - g[1]).T); out |= (np.abs(d - g[2]) <= g[3]) | ((d <= g[2]) & g[4])
        return out


def _near_poly(X, H, r):
    """bool per point of X: inside the closed Path H or within r of its outline."""
    np = _np(); P = H.vertices; inside = H.contains_points(X)
    A, B = P[:-1], P[1:]; v = B - A; L2 = np.maximum((v * v).sum(1), 1e-12)
    t = np.clip(((X[:, None, :] - A[None]) * v[None]).sum(2) / L2[None], 0, 1)
    d = np.hypot(*(X[:, None, :] - (A[None] + t[..., None] * v[None])).transpose(2, 0, 1)).min(1)
    return inside | (d <= r)


def _render(S, prims, x0, y1, W, H, s):
    """prims drawn as S._draw draws them (as save() does, text left out), W x H pixels of s px per pt from (x0, y1), the
    top-left corner: the RGB array (H x W x 3, 0-255)."""
    np = _np(); import matplotlib
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from bondline._scene_finish import _RC
    with matplotlib.rc_context(_RC):
        fig = Figure(figsize=((W + 1e-6) / s / 72, (H + 1e-6) / s / 72), dpi=72 * s); FigureCanvasAgg(fig)
        ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(x0, x0 + W / s); ax.set_ylim(y1 - H / s, y1); ax.axis("off")
        S._draw(ax, list(prims), [])
        fig.canvas.draw(); return np.asarray(fig.canvas.buffer_rgba())[..., :3].astype(float)


def _steps(S, prims, ink, cand):
    """For each candidate join (atom, V, its strokes and fills, their colour): the largest difference between the pixels
    the renderer draws round V and the coverage of the outline itself (6 x 6 samples a pixel), as a fraction of full
    ink, and how many pixels differ by more than STEP. Drawn twice, half a pixel apart, so an edge snapped to the grid
    moves by a quarter of a pixel or more in one of them. Pixels within a pixel of any other ink are not looked at."""
    np = _np(); s = DPI / 72.0; k = 6; o = (np.arange(k) + 0.5) / k
    P = np.vstack([np.asarray(pr[1], float) for pr in prims if pr[0] in ("line", "poly", "orb")] +
                  [np.asarray(pr[1], float)[None] for pr in prims if pr[0] in ("circle", "dot")])
    lo, hi = P.min(0) - 4, P.max(0) + 4; out = {}
    for ph in PHASES:
        x0, y1 = lo[0] - ph / s, hi[1] + ph / s
        W, H = int(math.ceil((hi[0] - x0) * s)), int(math.ceil((y1 - lo[1]) * s))
        img = _render(S, prims, x0, y1, W, H, s)
        for key, (a, V, loc, col) in cand.items():
            R = 1.5 * S.st.lw + 1 / s
            j0, j1 = int((V[0] - R - x0) * s), int(math.ceil((V[0] + R - x0) * s))
            i0, i1 = int((y1 - V[1] - R) * s), int(math.ceil((y1 - V[1] + R) * s))
            jj, ii = np.arange(j0, j1), np.arange(i0, i1)
            X = x0 + (jj[:, None] + o[None]).ravel() / s; Y = y1 - (ii[:, None] + o[None]).ravel() / s
            G = np.stack(np.meshgrid(X, Y), -1).reshape(-1, 2)       # rows of samples: (row, sub-row) x (col, sub-col)
            sh = (len(ii), k, len(jj), k); lo_, hi_ = G.min(0), G.max(0); cov = 0.0
            for pr in loc:                                # the coverage a clean render gives: one path, whose pieces'
                Q = np.asarray(pr[1], float); w_ = pr[2] / 2 if pr[0] == "line" else 0.0   # coverages add (Agg's
                if (Q.max(0) + w_ < lo_).any() or (Q.min(0) - w_ > hi_).any(): continue   # nonzero fill)
                cov = cov + _Ink([pr], S.st).hit(G).reshape(sh).mean((1, 3))
            cov = np.minimum(cov, 1)
            oth = ink.hit(G, skip=loc).reshape(sh).any((1, 3))
            for _ in range(int(math.ceil(S.st.lw * s / 2)) + 1):   # (and an outline's stroke round it)
                oth = np.pad(oth, 1); oth = oth[:-2, 1:-1] | oth[2:, 1:-1] | oth[1:-1, :-2] | oth[1:-1, 2:] | oth[1:-1, 1:-1]
            c = int(np.argmax(1 - col)); drawn = (255 - img[i0:i1, j0:j1, c]) / (255 * (1 - col[c]))
            d = np.where(oth, 0.0, np.abs(drawn - cov))
            m, n = out.get(key, (0.0, 0))
            out[key] = (max(m, float(d.max(initial=0))), max(n, int((d > STEP).sum())))
    return out


def _aid(S):
    out = {}
    for mi, m in enumerate(S.mols):
        for i, a in enumerate(m.atoms): out[id(a)] = f"{mi}.{a.name if a.name is not None else i}"
    return out


def _stereocentres(m):
    """(uids of the stereocentres RDKit sees in the drawn molecule, assigned or not; uids of the bridgeheads among them,
    atoms of two rings that share three atoms or more, whose configuration the cage fixes). Empty if it cannot be read."""
    try:
        from rdkit import Chem
        from bondline._chem import to_rdkit
        rd, idx = to_rdkit(m); inv = {v: k for k, v in idx.items()}
        cs = Chem.FindMolChiralCenters(rd, includeUnassigned=True, useLegacyImplementation=False)
        rings = [set(r) for r in Chem.GetSymmSSSR(rd)]
        br = {i for k, r in enumerate(rings) for r2 in rings[k + 1:] if len(r & r2) >= 3 for i in r & r2}
        return {inv[i] for i, _ in cs if i in inv}, {inv[i] for i in br if i in inv}
    except Exception:
        return set(), set()


def template_use(m, smiles=None):
    """(TEMPLATES name the skeleton matches or None, True if the drawing has the template's atoms where it puts them, up to
    a turn, a mirror and a shift). smiles: the string m was made from (its atom names are its RDKit indices); without it the
    molecule is read back with to_rdkit."""
    np = _np()
    from rdkit import Chem
    from bondline._smiles import _template_map
    if smiles is not None:
        rd = Chem.MolFromSmiles(smiles); at = {a.name: a for a in m.atoms if a.name is not None}
    else:
        from bondline._chem import to_rdkit
        rd, idx = to_rdkit(m); byuid = {a.uid: a for a in m.atoms}; at = {v: byuid[k] for k, v in idx.items()}
    t = _template_map(rd) if rd is not None else None
    if not t: return None, False
    ok = True
    for h in t[3]:                                       # each copy (a 2:1 salt has two) fitted on its own
        ks = [k for k in h if k in at and k in t[0]]
        if len(ks) < 3: return t[2], False
        T = np.array([t[0][k] for k in ks], float); D = np.array([at[k].xy for k in ks], float)
        tc, dc = T.mean(0), D.mean(0); best = None
        for f in (1, -1):
            Tf = (T - tc) * (1, f); U, _, Vt = np.linalg.svd(Tf.T @ (D - dc)); R = U @ Vt
            if np.linalg.det(R) < 0: continue
            dev = np.hypot(*(Tf @ R + dc - D).T)
            if best is None or np.median(dev) < np.median(best): best = dev
        ok &= best is not None and float(np.mean(best < 0.12)) >= 0.9   # (one atom of a cage may be set off it: an
    return t[2], bool(ok)                                               # oxetane's, a perspective methyl's)


_METAL = re.compile(r"(?<![a-z])(Sc|Ti|V|Cr|Mn|Fe|Co|Ni|Cu|Zn|Y|Zr|Nb|Mo|Ru|Rh|Pd|Ag|Cd|Hf|Ta|W|Re|Os|Ir|Pt|Au|Hg|Sn|Pb|Bi|La|Ce|Sm|Yb|M)(?![a-z])|\[")


def upright(S):
    """Rule "upright species" alone (see the module docstring): findings for lone by-products stood on end. split() keeping
    a proton transfer's angle drew H-B upright in 1.2.1's first build."""
    np = _np(); aid = _aid(S); out = []; hit_ = set()
    nm = lambda a: f"{aid[id(a)]} ({a.label if a.drawn else 'C'})"
    def touch(o):
        if isinstance(o, (tuple, list)):
            for x in o: touch(x)
        elif hasattr(o, "atom"): hit_.add(id(o.atom))
        elif hasattr(o, "a") and hasattr(o, "b"): hit_.add(id(o.a)); hit_.add(id(o.b))
        else: hit_.add(id(o))
    for c in S.curlies: touch(c.src); touch(c.dst)
    for m in S.mols:
        A = [a for a in m.atoms if not a.hidden]
        if not 2 <= len(A) <= 3 or len(A) != len(m.atoms) or any(id(a) in hit_ for a in A): continue
        if not any(a.uid in {x.uid for m2 in S.mols if m2 is not m for x in m2.atoms} for a in A): continue
                                                              # (carried over from a structure before it, as split() and
                                                              # release() leave it: one drawn alone is the script's layout)
        if not all(a.drawn for a in A) or any(_METAL.search(a.label) for a in A): continue
        if len(m.bonds) < len(A) - 1 or len(m.frag(A[0])) != len(A): continue
        X = np.array([S.P(a) for a in A]); i, j = max(((i, j) for i in range(len(A)) for j in range(i + 1, len(A))),
                                                     key=lambda k: float(np.hypot(*(X[k[0]] - X[k[1]]))))
        if len(A) == 3:                                       # a bent triatomic (water, a carbene) has its own shape
            k = 3 - i - j; u, w = X[i] - X[k], X[j] - X[k]
            if float(u @ w) / float(np.hypot(*u) * np.hypot(*w)) > math.cos(math.radians(170)): continue
        v = X[j] - X[i]; t = math.degrees(math.atan2(abs(v[1]), abs(v[0])))
        if t > TILT + 0.5:
            out.append({"rule": "upright species", "where": aid[id(A[0])], "xy": [round(float(x), 2) for x in A[0].xy],
                        "msg": f"{'-'.join(nm(a) for a in A)}: a lone {len(A)}-atom species with no arrow on it, its ends "
                               f"{t:.0f} deg from level: a by-product is written left to right"})
    return out


def check(S, smiles=None, templates=False):
    """Findings for the figure Scene S draws now (see the module docstring). smiles: {mol index: SMILES} for template_use;
    templates=True also reports the template each from_smiles molecule matched (rule "template", info)."""
    np = _np()
    from bondline._core import unit, perp, cross
    st = S.st; lw = st.lw; tol = TOL * lw
    prims, texts = S._build()
    ink = _Ink(prims, st); aid = _aid(S); out = []
    def add(rule, where, xy, msg):
        if any(f["rule"] == rule and f["where"] == where and f["msg"] == msg for f in out): return
        out.append({"rule": rule, "where": where, "xy": [round(float(v), 2) for v in xy], "msg": msg})
    nm = lambda a: f"{aid[id(a)]} ({a.label if a.drawn else 'C'})"
    from matplotlib.colors import to_rgba
    cand = {}                                     # joins to render: aid -> (atom, V, its strokes and fills, colour)
    drawn = {id(pr) for pr in prims}
    bprims = {}                                   # id(prim) -> bond
    for m in S.mols:
        for b in m.bonds:
            for pr in getattr(b, "_prims", None) or []: bprims[id(pr)] = b
    for mi, m in enumerate(S.mols):
        live = [b for b in m.bonds if getattr(b, "_prims", None)]
        nb = {}
        for b in live: nb.setdefault(id(b.a), []).append(b); nb.setdefault(id(b.b), []).append(b)
        for a in m.atoms:
            if a.hidden or a.drawn or a.clear is not None or id(a) not in nb: continue
            V = S.P(a); bs = nb[id(a)]
            reach = []                                 # (bond, axial gap of its ink from V, its end prims)
            for b in bs:
                o = b.b if b.a is a else b.a; w = unit(S.P(o) - V); n = perp(w); best = None
                for pr in b._prims:
                    P = np.asarray(pr[1], float)
                    if pr[0] == "line":
                        h = pr[2] / 2; cap = pr[5] if len(pr) > 5 else "round"
                        if cap == "round" or len(P) > 2: ax_ = (P - V) @ w - h
                        else:
                            t_ = unit(P[1] - P[0]); nn = perp(t_) * h; C = np.vstack([P + nn, P - nn])
                            ax_ = (C - V) @ w
                    else: ax_ = (P - V) @ w
                    lat = np.abs((P - V) @ n)
                    k = int(np.argmin(ax_))
                    if lat.min() > st.dbl + lw: continue
                    if best is None or ax_[k] < best: best = float(ax_[k])
                if best is not None: reach.append((b, best, w))
            if not reach: continue
            def meets(b, w, g):                        # the end of b's ink touches other ink at V
                X = V + w * (g - 0.3 * lw) + np.outer(np.linspace(-1, 1, 5), perp(w)) * (st.dbl / 2 + lw)
                return bool(ink.hit(X, skip=b._prims).any())
            short = [(b, g, w) for b, g, w in reach if g > tol and not meets(b, w, g)]
            if len(short) == len(reach) and len(reach) >= 2 and not ink.hit([V]).any():
                add("empty vertex", aid[id(a)], a.xy, f"{nm(a)}: no stroke reaches it (" + ", ".join(
                    f"{b.style} to {aid[id(b.b if b.a is a else b.a)]} ends {g / lw:.1f} lw short" for b, g, w in short) + ")")
                continue
            for b, g, w in short:
                if b.style in ("hash", "dot", "wavy"): continue
                if len(reach) == 1 and b.style == "wedge" and b.a is a:
                    continue
                add("short end", aid[id(a)], a.xy, f"{nm(a)}: the {b.style} bond to {aid[id(b.b if b.a is a else b.a)]} ends {g / lw:.1f} lw short of it")
            if len(reach) == 1:
                b = reach[0][0]
                if b.style in ("wedge", "hash") and b.a is a:
                    add("stub", aid[id(a)], a.xy, f"{nm(a)}: a {b.style}'s narrow end with no other bond or label there")
                continue
            loc = [pr for b in bs for pr in b._prims] + [pr for pr in getattr(m, "_jprims", []) if id(pr) in drawn]
            loc = [pr for pr in loc if (pr[0] == "line" and len(pr[1]) == 2 and pr[5:6] == ("butt",)) or (pr[0] == "poly" and len(pr) == 3)]
                                                       # (butt strokes and plain fills: what _draw fills as one path)
            cols = {tuple(to_rgba(pr[3] if pr[0] == "line" else pr[2])[:3]) for pr in loc if pr[0] in ("line", "poly")}
            if len(cols) == 1 and not any(pr[0] == "poly" and len(pr) > 3 and isinstance(pr[3], dict) for pr in loc):
                cand[aid[id(a)]] = (a, V, loc, np.array(next(iter(cols))))   # (one colour: the pixels can be read)
            # butt ends showing at a join (of two or more strokes that reach the vertex: a line beside hashes ends alone)
            if sum(g <= tol for b, g, w in reach if b.style not in ("hash", "dot", "wavy")) < 2: continue
            for b, g, w in reach:
                if b.style in ("hash", "dot", "wavy"): continue
                if min(math.degrees(math.acos(max(-1.0, min(1.0, float(w @ w2))))) for b2, g2, w2 in reach if b2 is not b) < BEVEL:
                    continue                                   # (a sharp angle is bevelled: its butt ends meet the bevel)
                axis_n = perp(w); groups = {}
                for pr in b._prims:
                    if pr[0] != "line" or (pr[5] if len(pr) > 5 else "round") != "butt" or len(pr[1]) != 2: continue
                    if pr[4] and pr[4][0] <= 0.2: continue
                    P = np.asarray(pr[1], float); off = float(((P[0] + P[1]) / 2 - V) @ axis_n)
                    if abs(off) > 0.75 * st.dbl: continue          # an inner or side line: ends in the open by design
                    e = 0 if np.hypot(*(P[0] - V)) <= np.hypot(*(P[1] - V)) else 1
                    k = round(off, 1)
                    if k not in groups or np.hypot(*(P[e] - V)) < groups[k][0]: groups[k] = (float(np.hypot(*(P[e] - V))), pr, e)
                for dist, pr, e in groups.values():
                    P = np.asarray(pr[1], float); E = P[e]; F = P[1 - e]
                    if (E - V) @ w > st.dbl + lw: continue          # (a gap's edge, or far off: not at this vertex)
                    t_ = unit(F - E); nn = perp(t_); h = pr[2] / 2
                    s = np.linspace(-h + 0.05 * lw, h - 0.05 * lw, 21)
                    X = E - t_ * (0.05 * lw) + np.outer(s, nn)   # (just beyond the end: past a sharp angle's bevel is white)
                    white = ~ink.hit(X, skip=[pr])
                    if white.sum() * (s[1] - s[0]) > tol:
                        side = "both sides" if white[0] and white[-1] else "one side"
                        add("butt shows", aid[id(a)], a.xy, f"{nm(a)}: the butt end of the {b.style} "
                            f"{'line' if b.order == 1 else 'bond line'} to {aid[id(b.b if b.a is a else b.a)]} shows "
                            f"({white.sum() * (s[1] - s[0]) / lw:.2f} lw of its {2 * h / lw:.1f} lw, {side})")
        # stereo
        cen = None
        deg = {}
        for b in live: deg[id(b.a)] = deg.get(id(b.a), 0) + 1; deg[id(b.b)] = deg.get(id(b.b), 0) + 1
        for b in live:
            if b.style not in ("wedge", "hash"): continue
            c, o = b.a, b.b
            if deg.get(id(c), 0) == 4 and not getattr(c, "_tmpl", None):
                u = unit(S.P(o) - S.P(c)); an = []
                for b2 in live:
                    if b2 is b or c not in (b2.a, b2.b): continue
                    o2 = b2.b if b2.a is c else b2.a; v = unit(S.P(o2) - S.P(c))
                    an.append((math.degrees(math.acos(max(-1.0, min(1.0, float(u @ v))))), o2))
                an.sort(key=lambda t: -t[0])
                ns = sum(b2.style in ("wedge", "hash") and b2.a is c for b2 in live if c in (b2.a, b2.b))
                if len(an) == 3 and an[0][0] > 180 - COLLINEAR and an[2][0] >= CROSS and ns == 1:   # (a wedge and a hash
                                                                                                # both drawn: no doubt)
                    d, o2 = an[0]
                    tilt = math.degrees(math.atan2(*u[::-1])) % 90; tilt = min(tilt, 90 - tilt)
                    if tilt <= AXIS:
                        add("collinear wedge", aid[id(c)], c.xy, f"{nm(c)}: the {b.style} to {aid[id(o)]} is {d:.0f} deg from the bond to "
                            f"{aid[id(o2)]}, the other two {an[1][0]:.0f} and {an[2][0]:.0f} deg from it, {tilt:.0f} deg off level or upright: four bonds in a cross, read as a Fischer projection")
            if cen is None: cen, cage = _stereocentres(m)
            if c.uid in cen and o.uid in cen and o.uid not in cage and c.uid not in cage and not any(b2.style in ("wedge", "hash") and b2.a is o for b2 in live):
                add("ambiguous wedge", aid[id(c)], c.xy, f"{nm(c)}: the {b.style} to {aid[id(o)]} joins two stereocentres and "
                    f"{aid[id(o)]} has no stereobond of its own: it can be read as {aid[id(o)]}'s")
        # close atoms
        A = [a for a in m.atoms if not a.hidden and (a.drawn and a._g or id(a) in nb)]   # (atoms that show: a label, or
                                                                                         # a bond drawn to them)
        for i, x in enumerate(A):
            for y in A[i + 1:]:
                if getattr(x, "_newman_pair", None) is y or getattr(y, "_newman_pair", None) is x: continue
                d = float(np.hypot(*(x.xy - y.xy)))
                if d < CLOSE - 0.005: add("close atoms", aid[id(x)], x.xy, f"{nm(x)} and {nm(y)} are {d:.2f} BU apart")
        if templates or smiles:
            if any(getattr(b, "_smiles", False) for b in m.bonds):
                try: name, used = template_use(m, (smiles or {}).get(mi))
                except Exception as e: name, used = f"error {e!r}", False
                if name: add("template", f"{mi}", (0, 0), f"structure {mi}: template {name} {'used' if used else 'matched, NOT used (fallback)'}")
                elif templates: add("template", f"{mi}", (0, 0), f"structure {mi}: no template")
    for f in upright(S): add(f["rule"], f["where"], f["xy"], f["msg"])
    # labels on bonds, labels on labels
    from matplotlib.path import Path
    labs = []                                     # (atom, [hull Paths], box)
    for m in S.mols:
        for a in m.atoms:
            if a.hidden or not a._g: continue
            hs = [np.asarray(H, float) for g in a._g for H in g.get("hulls", [])]
            if not hs: continue
            Q = np.vstack(hs); labs.append((a, [Path(np.vstack([H, H[:1]]), closed=True) for H in hs], Q.min(0), Q.max(0)))
    for a, hp, lo, hi in labs:
        for m in S.mols:
            for b in m.bonds:
                if a in (b.a, b.b) or not getattr(b, "_prims", None): continue
                for pr in b._prims:
                    if pr[0] == "poly" and len(pr[1]) >= 3:          # a wedge (or a hash's merged bars)
                        P = np.asarray(pr[1], float)
                        if (P.max(0) < lo).any() or (P.min(0) > hi).any(): continue
                        W_ = Path(np.vstack([P, P[:1]]), closed=True)
                        if any(H.intersects_path(W_, filled=True) for H in hp):
                            add("label on bond", aid[id(a)], a.xy, f"{nm(a)}: its label touches the {b.style} {aid[id(b.a)]}-{aid[id(b.b)]}"); break
                        continue
                    if pr[0] != "line": continue
                    P = np.asarray(pr[1], float)
                    if (P.max(0) < lo - pr[2]).any() or (P.min(0) > hi + pr[2]).any(): continue
                    X = np.vstack([np.linspace(p, q, max(2, int(np.hypot(*(q - p)) / (0.25 * lw)))) for p, q in zip(P[:-1], P[1:])])
                    X = X[ink._line(X, P, pr[2] / 2, pr[5] if len(pr) > 5 else "round", pr[4])] if pr[4] else X
                    if any(_near_poly(X, H, pr[2] / 2).any() for H in hp):
                        add("label on bond", aid[id(a)], a.xy, f"{nm(a)}: its label touches the bond {aid[id(b.a)]}-{aid[id(b.b)]}"); break
    for i, (a, hp, lo, hi) in enumerate(labs):
        for a2, hp2, lo2, hi2 in labs[i + 1:]:
            if (hi < lo2).any() or (hi2 < lo).any(): continue
            hit = any(H.intersects_path(H2, filled=True) for H in hp for H2 in hp2)
            if hit: add("label overlap", aid[id(a)], a.xy, f"{nm(a)}'s label overlaps {nm(a2)}'s")
    # joins as the renderer draws them: a pixel far from the outline's own coverage is a step (a piece snapped to the
    # pixel grid beside lines that are not) or a seam (two pieces' edges meeting, each anti-aliased on its own)
    if cand:
        for key, (d, n) in _steps(S, prims, ink, cand).items():
            if d > STEP:
                a = cand[key][0]
                add("pixel step", key, a.xy, f"{nm(a)}: drawn at {DPI} dpi, {n} pixel(s) of the join differ from its outline's "
                    f"coverage by up to {d:.0%} of full ink: a step or seam where the strokes meet")
    # crossings without a break
    segs = []
    for m in S.mols:
        for b in m.bonds:
            if getattr(b, "_prims", None) and b.order > 0 and not (b.a.hidden or b.b.hidden):
                segs.append((b, S.P(b.a), S.P(b.b)))     # (a floating substituent's bond, from a hidden anchor, crosses its
                                                         # ring edge by design)
    for i, (b, A_, B_) in enumerate(segs):
        for b2, C, D in segs[i + 1:]:
            if {id(b.a), id(b.b)} & {id(b2.a), id(b2.b)}: continue
            den = cross(B_ - A_, D - C)
            if abs(den) < 1e-9: continue
            t = cross(C - A_, D - C) / den; s_ = cross(C - A_, B_ - A_) / den
            if not (0.05 < t < 0.95 and 0.05 < s_ < 0.95): continue
            X = A_ + (B_ - A_) * t
            def floats(bb, tt, other_t):                 # bb ends in an unlabelled atom with no other bond just past the
                ends = [(bb.a, tt), (bb.b, 1 - tt)]      # crossing, which is near the other bond's middle: a floating
                return 0.3 < other_t < 0.7 and any(      # substituent built by hand (as ChemDraw draws R1 through a ring)
                    not e.drawn and len([x for x in segs if e in (x[0].a, x[0].b)]) == 1 and f * float(np.hypot(*(bb.b.xy - bb.a.xy))) < 0.5
                    for e, f in ends)
            if floats(b, t, s_) or floats(b2, s_, t): continue
            def solid(bb, P, Q):
                u = unit(Q - P); pts = X + np.outer(np.array([-1.5, -1.0, 1.0, 1.5]) * lw, u)
                sub = _Ink(bb._prims, st); return bool(sub.hit(pts).all())
            if solid(b, A_, B_) and solid(b2, C, D):
                add("crossing", f"{aid[id(b.a)]}-{aid[id(b.b)]}", X / st.bond, f"bonds {aid[id(b.a)]}-{aid[id(b.b)]} and "
                    f"{aid[id(b2.a)]}-{aid[id(b2.b)]} cross with neither broken")
    return out


def report(findings, faults_only=False):
    fs = [f for f in findings if not (faults_only and f["rule"] == "template")]
    return "\n".join(f"  {f['rule']:16s} {f['where']:10s} ({f['xy'][0]:.2f}, {f['xy'][1]:.2f})  {f['msg']}" for f in fs)


def hook(outfile, templates=False):
    """Check every Scene saved in this process (once per drawing), appending {"file", "findings"} lines to outfile."""
    from bondline import Scene
    save = Scene.save; seen = set()
    def wrapped(self, fname, *a, **k):
        r = save(self, fname, *a, **k)
        key = (id(self), repr(self._state_sig()))
        trial = not os.path.abspath(str(fname)).startswith(os.getcwd() + os.sep)   # (a trial render a script saves
        if key not in seen and not trial:                                          # elsewhere, /tmp, to judge a spot)
            seen.add(key)
            try:
                rec = {"file": os.path.basename(str(fname)), "findings": check(self, templates=templates)}
                (x0, y0, x1, y1), _, _ = self.bbox(); pad = k.get("pad", a[1] if len(a) > 1 else 4.0)
                rec["frame"] = [x0 - pad, y1 + pad, x1 - x0 + 2 * pad, self.st.bond]   # (the image's top-left in pt, its
                                                                                       # width in pt, pt per BU: to find a
                                                                                       # finding's xy in the image)
            except Exception as e: rec = {"file": os.path.basename(str(fname)), "error": repr(e)}
            with open(outfile, "a") as f: f.write(json.dumps(rec) + "\n")
        return r
    Scene.save = wrapped


_BOOT = r"""
import sys, os, runpy
engine, script, outdir, rec, tpl, here = sys.argv[1:7]
sys.path.insert(0, os.path.dirname(os.path.abspath(script))); sys.path.insert(0, engine); sys.path.insert(0, here)
os.chdir(outdir)
import matplotlib; matplotlib.use("Agg")
import geomcheck; geomcheck.hook(rec, templates=tpl == "1")
sys.argv = [script]
runpy.run_path(script, run_name="__main__")
"""


def run_script(script, engine=None, templates=False, timeout=600, keep=None):
    """Run one figure script in its own process and folder; returns [{"file", "findings"}] and the process's return code.
    keep: a folder to leave the script's renders in (a subfolder per script)."""
    here = os.path.dirname(os.path.abspath(__file__))
    engine = os.path.abspath(engine or os.path.join(here, "..", "scripts"))
    with tempfile.TemporaryDirectory() as d:
        rec = os.path.join(d, "geomcheck.jsonl")
        od = os.path.join(keep, os.path.splitext(os.path.basename(script))[0]) if keep else os.path.join(d, "out"); os.makedirs(od, exist_ok=True)
        env = dict(os.environ, PYTHONHASHSEED="0", MPLBACKEND="Agg")
        p = subprocess.run([sys.executable, "-c", _BOOT, engine, os.path.abspath(script), od, rec, "1" if templates else "0", here],
                           capture_output=True, text=True, env=env, timeout=timeout)
        res = [json.loads(l) for l in open(rec)] if os.path.exists(rec) else []
    return res, p.returncode, p.stderr[-2000:]


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="Geometry check of the figures a script saves")
    ap.add_argument("scripts", nargs="+"); ap.add_argument("--engine"); ap.add_argument("--templates", action="store_true")
    ap.add_argument("--json", help="also write all results here")
    ap.add_argument("--keep", help="leave each script's renders in a subfolder of this folder")
    a = ap.parse_args(); bad = 0; allres = {}
    for sc in a.scripts:
        res, rc, err = run_script(sc, a.engine, a.templates, keep=a.keep); allres[sc] = res
        print(f"== {os.path.basename(sc)}" + (f"  (exit {rc}: {err.strip().splitlines()[-1] if err.strip() else ''})" if rc else ""))
        for r in res:
            fs = r.get("findings", [])
            faults = [f for f in fs if f["rule"] != "template"]
            if "error" in r: print(f" {r['file']}: ERROR {r['error']}"); bad = 1; continue
            print(f" {r['file']}: " + ("OK" if not faults else f"{len(faults)} finding(s)"))
            if fs: print(report(fs))
            bad |= bool(faults)
    if a.json: json.dump(allres, open(a.json, "w"), indent=1, sort_keys=True)
    sys.exit(bad)
