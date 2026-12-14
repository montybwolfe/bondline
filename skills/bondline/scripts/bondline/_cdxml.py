"""bondline engine: ChemDraw export, a Scene mixin. Scene.save("fig.cdxml") (save_cdxml) writes the figure as a ChemDraw document (CDXML):
structures as real ChemDraw fragments, curly and reaction arrows as ChemDraw arrows, text as text, the rest as
drawn shapes, laid out exactly as the PNG."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
from ._core import *  # noqa: F401,F403
from xml.sax.saxutils import escape as _xesc, quoteattr as _xattr

_CDX_FONTS = {"Liberation Sans": "Arial", "DejaVu Sans": "Arial", "Liberation Serif": "Times New Roman",
              "DejaVu Serif": "Times New Roman", "Nimbus Sans": "Helvetica", "Nimbus Roman": "Times New Roman"}
_CDX_MARGIN = 36.0               # pt of page round the figure (half an inch)
_CDX_SYMBOLS = True              # charges, radicals and lone pairs as ChemDraw symbols tied to their atoms


def _f(v):
    """A coordinate as CDXML writes it: 2 decimals, never -0.00."""
    s = f"{float(v):.2f}"
    return "0.00" if s == "-0.00" else s


def _bez_pts(P):
    """ChemDraw's CurvePoints for a smooth curve through the points P (n, 2): Catmull-Rom tangents turned into cubic
    Bézier controls, written as ChemDraw does (each anchor with the control before and after it)."""
    P = np.asarray(P, float)
    n = len(P); out = []
    for i in range(n):
        a, b = P[max(i - 1, 0)], P[min(i + 1, n - 1)]
        t = (b - a) / 6.0
        out += [P[i] - t, P[i], P[i] + t]
    return out


def _poly_pts(P, closed=False):
    """CurvePoints for straight segments through P: each anchor's controls on itself."""
    P = [np.asarray(p, float) for p in P] + ([np.asarray(P[0], float)] if closed else [])
    return [q for p in P for q in (p, p, p)]


def _circle_pts(c, r):
    k = 0.5522847498 * r; c = np.asarray(c, float); out = []
    for d in ((1, 0), (0, 1), (-1, 0), (0, -1), (1, 0)):
        d = np.array(d, float); t = perp(d)
        out += [c + d * r - t * k, c + d * r, c + d * r + t * k]
    return out


def _fit_pts(P, tol=0.1):
    """CurvePoints for a smooth polyline of many points (an energy profile, an S-shaped curly arrow): a few of its
    points as anchors, each with the polyline's own tangent there and handles a third of the way to its neighbours,
    as many anchors as keep the curve within tol pt of every point of P."""
    P = np.asarray(P, float); n = len(P)
    if n <= 8: return _bez_pts(P)
    Tg = np.vstack([P[1] - P[0], P[2:] - P[:-2], P[-1] - P[-2]]); Tg = Tg / np.maximum(np.hypot(*Tg.T), 1e-12)[:, None]
    def ctrl(idx):
        out = []
        for k, i in enumerate(idx):
            lb = norm(P[i] - P[idx[k - 1]]) / 3 if k else 0.0; la = norm(P[idx[k + 1]] - P[i]) / 3 if k < len(idx) - 1 else 0.0
            out += [P[i] - Tg[i] * lb, P[i], P[i] + Tg[i] * la]
        return out
    keep = {0, n - 1}; t = np.linspace(0, 1, 48)[:, None]
    def gap(Q, p):                                                         # p's distance from the sampled curve Q
        A, D = Q[:-1], Q[1:] - Q[:-1]; u = np.clip(((p - A) * D).sum(1) / np.maximum((D * D).sum(1), 1e-12), 0, 1)
        return float(np.min(np.hypot(*(A + D * u[:, None] - p).T)))
    for _ in range(40):                                                    # split each piece that strays at its worst point
        idx = sorted(keep); B = ctrl(idx); add = []
        for s in range(len(idx) - 1):
            i, j = idx[s], idx[s + 1]
            if j - i < 2: continue
            c0, c1, c2, c3 = B[3 * s + 1], B[3 * s + 2], B[3 * s + 3], B[3 * s + 4]
            Q = (1 - t) ** 3 * c0 + 3 * (1 - t) ** 2 * t * c1 + 3 * (1 - t) * t ** 2 * c2 + t ** 3 * c3
            d = [gap(Q, p) for p in P[i + 1:j]]
            if max(d) > tol: add.append(i + 1 + int(np.argmax(d)))
        if not add: break
        keep.update(add)
    return ctrl(sorted(keep))


class _SceneCDXML:
    def save_cdxml(self, path=None, pad=4.0):
        """The figure as a ChemDraw document (CDXML text; written to path if given). Same as save('fig.cdxml')."""
        txt, w, h = self._cdxml(pad)
        if path is not None:
            with open(path, "w", encoding="utf-8", newline="\n") as fh: fh.write(txt)
        return txt

    # ------------------------------------------------------------------ the document
    def _cdxml(self, pad=4.0):
        from matplotlib.colors import to_rgb
        st = self.st
        (x0, y0, x1, y1), prims, texts = self.bbox()
        x0 -= pad; y0 -= pad; x1 += pad; y1 += pad; M = _CDX_MARGIN
        T = lambda p: (float(p[0]) - x0 + M, y1 - float(p[1]) + M)          # bondline pt (y up) -> CDXML pt (y down)
        def xy(p): q = T(p); return f"{_f(q[0])} {_f(q[1])}"
        def xyz(p): return xy(p) + " 0"
        ids = itertools.count(10)                                          # object ids above the font ids (3, 4)
        cols = [(1.0, 1.0, 1.0), (0.0, 0.0, 0.0)]                         # colour indexes 2 (background) and 3 (ink)
        def ci(c):
            if c is None: c = st.ink
            rgb = tuple(round(v, 4) for v in to_rgb(c))
            if rgb not in cols: cols.append(rgb)
            return cols.index(rgb) + 2
        fam = lambda f: _CDX_FONTS.get(f, f)
        main_font = fam(self.F.family); greek_font = fam(self.F.gfamily) if self.F.gfamily else main_font
        fonts = [main_font] + ([greek_font] if greek_font != main_font else [])
        fid = lambda name: 3 + fonts.index(name)
        out = []                                                            # page children, in drawing order
        z = itertools.count(1)

        # ---- text
        def segs(s, face, size, color):
            """<s> elements for one run, Greek letters in the serif face."""
            if isinstance(s, list):                                       # several runs: neighbours alike merged
                parts = []
                for t, fc, c in s:
                    if parts and parts[-1][1] == fc and parts[-1][2] == (c or color): parts[-1][0] += str(t)
                    else: parts.append([str(t), fc, c or color])
                return "".join(segs(t, fc, size, c) for t, fc, c in parts)
            r = []
            for part, gk in self.F._gsplit(str(s).translate(LOOKALIKE)):
                if part: r.append(f'<s font="{fid(greek_font if gk else main_font)}" size="{_f(size)}" color="{ci(color)}"'
                                  f'{f" face={chr(34)}{face}{chr(34)}" if face else ""}>{_xesc(part)}</s>')
            return "".join(r)
        def lines_of(runs):
            """Runs grouped into lines: [(baseline y, x start, size, [(text, face, colour)])]; a sub- or superscript
            joins the line of the full-size text beside it."""
            runs = [r for r in runs if str(r[0])]
            if not runs: return []
            S = max(r[3] for r in runs); main = [r for r in runs if r[3] > 0.95 * S]
            bases = sorted({round(float(r[2]), 3) for r in main}, reverse=True)
            out_ = {}
            for r in runs:
                t, x, y, sz, it, bd = r; y = float(y)
                if sz > 0.95 * S: b = round(y, 3); sc = 0
                else:
                    b = min(bases, key=lambda bb: abs(y - bb)); sc = 64 if y > b + 0.05 * S else 32
                face = (1 if bd else 0) | (2 if it else 0) | sc
                L = out_.setdefault(b, [float(x), S, []]); L[0] = min(L[0], float(x))
                L[2].append((t, face, getattr(t, "c", None)))
            return [(b, *out_[b]) for b in sorted(out_, reverse=True)]
        def text_el(runs, color, just="Left"):
            """One <t> per line (each placed exactly where bondline set it)."""
            for b, xs, S, parts in lines_of(runs):
                if just == "Center":
                    w = max(float(r[1]) + self.F.adv(str(r[0]), r[3], r[4], r[5]) for r in runs if abs(float(r[2]) - b) < 0.6 * S)
                    p = ((xs + w) / 2, b); extra = ' Justification="Center" CaptionJustification="Center"'
                else: p = (xs, b); extra = ""
                body = segs(parts, None, S, color)
                out.append(f'<t id="{next(ids)}" p="{xy(p)}" Z="{next(z)}"{extra} InterpretChemically="no">{body}</t>')

        # ---- what the native objects replace, so it is not drawn twice
        skip_id, skip_val = set(), []
        def same(a, b):
            if a[0] != b[0] or len(a) < 2 or len(b) < 2: return False
            try:
                A, B = np.asarray(a[1], float), np.asarray(b[1], float)
                return A.shape == B.shape and bool(np.allclose(A, B, atol=1e-6))
            except Exception: return False

        # ---- structures
        frags = []; node_id = {}; bond_id = {}; lp_id = {}
        from rdkit import Chem
        PT = Chem.GetPeriodicTable()
        for m in self.mols:
            emitted = [a for a in m.atoms if not a.hidden or getattr(a, "_eta", None)]
            for a in emitted: node_id[a.uid] = next(ids)
            bl = [b for b in m.bonds if b.a.uid in node_id and b.b.uid in node_id and not b._endon]
            for b in bl: bond_id[id(b)] = next(ids)
            for b in bl: skip_id.update(id(p) for p in getattr(b, "_prims", None) or [])   # (a bond to a hidden atom, a
                                                                            # Newman back carbon or a floating bond's anchor, stays as drawn)
            for p in self._joints(m): skip_val.append(p)
            parent = {a.uid: a.uid for a in emitted}                         # connected pieces: one fragment each
            def root(u):
                while parent[u] != u: parent[u] = parent[parent[u]]; u = parent[u]
                return u
            for b in bl: parent[root(b.a.uid)] = root(b.b.uid)
            for a in emitted:
                if getattr(a, "_eta", None):
                    for x in a._eta:
                        if x.uid in parent: parent[root(a.uid)] = root(x.uid)
            groups = {}
            for a in emitted: groups.setdefault(root(a.uid), []).append(a)
            for g in groups.values():
                frags.append(self._cdx_fragment(g, [b for b in bl if b.a.uid in {x.uid for x in g}], node_id, bond_id,
                                                lp_id, xy, ci, segs, ids, z, PT, prims, skip_id, skip_val))

        # ---- curly arrows
        curl = []
        for c in self.curlies:
            el = self._cdx_curly(c, xy, xyz, ci, ids, z, node_id, bond_id, lp_id)
            if el is None: continue
            curl.append(el)
            skip_val.append(("line", list(c._pts))); skip_val.append(("poly", list(c._head)))

        # ---- reaction arrows
        arrows = []
        for it in self.items:
            if not isinstance(it, RArrow): continue
            r = self._cdx_rarrow(it, xyz, ids, z)
            if r is None: continue
            els, main = r
            arrows += els; skip_val += main

        # ---- everything else, as drawn
        left = []
        used = [False] * len(skip_val)
        for pr in prims:
            if id(pr) in skip_id: continue
            hit = False
            for k, sv in enumerate(skip_val):
                if not used[k] and same(pr, sv): used[k] = True; hit = True; break
            if not hit: left.append(pr)
        shapes = [e for pr in left for e in self._cdx_prim(pr, xy, ci, ids, z)]
        out_frags = list(frags)
        for t in texts:
            if t.get("atom"): continue
            if "".join(str(r[0]) for r in t["runs"]) in ("+", "−", "-") and t.get("box") is not None and any(
                    sv[0] == "chgtext" and t["box"][0] <= sv[1][0] <= t["box"][2] and t["box"][1] <= sv[1][1] <= t["box"][3]
                    for sv in skip_val): continue                          # (a charge the symbol above stands for)
            ls = lines_of(t["runs"])
            mids = [xs + (max(float(r[1]) + self.F.adv(str(r[0]), r[3], r[4], r[5]) for r in t["runs"] if abs(float(r[2]) - b) < 0.6 * S) - xs) / 2
                    for b, xs, S, _ in ls]
            just = "Center" if (t.get("cap") is not None or (len(mids) > 1 and max(mids) - min(mids) < 0.5)) else "Left"
            text_el(t["runs"], t.get("color") or st.ink, just)
        body = "".join(shapes) + "".join(out_frags) + "".join(curl) + "".join(arrows) + "".join(out)

        W, H = x1 - x0 + 2 * M, y1 - y0 + 2 * M
        from . import __version__ as _v
        head = ['<?xml version="1.0" encoding="UTF-8" ?>',
                '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >',
                f'<CDXML CreationProgram="bondline {_v}" Name="bondline figure" BoundingBox="{_f(M)} {_f(M)} {_f(W - M)} {_f(H - M)}"'
                f' FractionalWidths="yes" InterpretChemically="yes" ShowAtomQuery="yes" ShowAtomStereo="no"'
                f' ShowAtomEnhancedStereo="yes" ShowAtomNumber="no" ShowBondQuery="yes" ShowBondRxn="yes" ShowBondStereo="no"'
                f' ShowTerminalCarbonLabels="no" ShowNonTerminalCarbonLabels="no" HideImplicitHydrogens="no"'
                f' LabelFont="3" LabelSize="{_f(st.size)}" LabelFace="96" CaptionFont="3" CaptionSize="{_f(st.tsize)}"'
                f' HashSpacing="{_f(st.hash_step)}" MarginWidth="{_f(st.margin)}" LineWidth="{_f(st.lw)}"'
                f' BoldWidth="{_f(st.bold)}" BondLength="{_f(st.bond)}" BondSpacing="{_f(100 * st.dbl / st.bond)}"'
                f' ChainAngle="120" LabelJustification="Auto" CaptionJustification="Left" color="3" bgcolor="2">']
        head.append("<colortable>" + "".join(f'<color r="{r:g}" g="{g:g}" b="{b:g}"/>' for r, g, b in cols) + "</colortable>")
        head.append("<fonttable>" + "".join(f'<font id="{fid(n)}" charset="iso-8859-1" name={_xattr(n)}/>' for n in fonts) + "</fonttable>")
        page = f'<page id="{next(ids)}" BoundingBox="0 0 {_f(W)} {_f(H)}" HeaderPosition="36" FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1">'
        txt = "\n".join(head) + "\n" + page + "\n" + body.replace("><", ">\n<") + "\n</page></CDXML>\n"
        return txt, x1 - x0, y1 - y0

    # ------------------------------------------------------------------ one structure
    def _cdx_fragment(self, atoms, bonds, node_id, bond_id, lp_id, xy, ci, segs, ids, z, PT, prims, skip_id, skip_val):
        st = self.st; fr = next(ids); body = []; marks = []
        nb = {a.uid: [b for b in bonds if a in (b.a, b.b)] for a in atoms}
        for a in atoms:
            at = [f'id="{node_id[a.uid]}"', f'p="{xy(self.P(a))}"', f'Z="{next(z)}"']
            col = a.color or (HETERO.get(_ucore(label_units(a.label)[0]), st.ink) if st.hetero and a._g else st.ink)
            if a.color: at.append(f'color="{ci(a.color)}"')
            inner = ""
            if getattr(a, "_eta", None):                                  # an eta centroid: ChemDraw's multicentre node
                at.append('NodeType="MultiAttachment"')
                at.append('Attachments="' + " ".join(str(node_id[x.uid]) for x in a._eta if x.uid in node_id) + '"')
                body.append("<n " + " ".join(at) + "/>"); continue
            iso, lab = _iso_split(_lone_label(a.mol, a))
            q = _label_q(a, lab); lab = _QSIGN.sub("", lab)                # (the charge rule of formula(), to_rdkit())
            lab = re.sub(r"\^\{?(0|[IVX]+)\}?$", "", lab)                    # (an oxidation state: Pd^0, Fe^{III})
            lab = re.sub(r"\^\{(\d+)\}(?=[A-Z])|</?[ib]>|[_^<>{}]", lambda q_: q_.group(1) and q_.group(), lab)   # (as to_rdkit)
            u = label_units(lab) or ["C"]; el = re.sub(r"\d+'*$", "", u[0])
            single = (len(u) == 1 and u[0] == el) or (len(u) == 2 and u[0] == el and (u[1] == "H" or (u[1][:1] == "H" and u[1][1:].isdigit())))
            Z_ = 0
            if single and el in ELEMENTS and el != "D" and lab not in GROUPS and el not in GENERIC:   # (Pr propyl, Ar
                                                                             # aryl and Y as X, Y: not praseodymium, argon, yttrium)
                try: Z_ = PT.GetAtomicNumber(el)
                except Exception: Z_ = 0
            ext = []
            nrad = _nb_rad(a, el if Z_ else "")                              # (a carbene's or nitrene's own pair: 2)
            if Z_:
                if Z_ != 6: at.append(f'Element="{Z_}"')
                if a.drawn and (len(u) == 2 or nrad or el in ("H", "Li", "Na", "K", "Mg", "Al", "Si", "Ca") or _halenium(a.mol, a, el, q)):   # H's as the label writes them (else
                    at.append(f'NumHydrogens="{int(u[1][1:] or 1) if len(u) == 2 else 0}"')   # implicit, as to_rdkit())
                elif nrad and el == "C":                                  # a bare carbene or radical carbon
                    bo = sum(b.order for b in nb[a.uid] if b.style not in ("dash", "dot"))
                    at.append(f'NumHydrogens="{max(0, 4 - bo - nrad - abs(a.charge))}"')
                if iso: at.append(f'Isotope="{iso}"')
            elif el in GENERIC or el in ("R'", "R''"):
                at.append('NodeType="GenericNickname"'); at.append(f'GenericNickname={_xattr(lab)}')
            else:
                bo = sum(b.order for b in nb[a.uid] if b.style not in ("dash", "dot") and not (b.style == "dative" and b.a is a))
                fm = label_mol(lab, bo, q)                                # (as to_rdkit: a donor's dative bond uses none of its valence)
                if fm is None and el in ("B", "Al", "Ga") and any(b.style == "dative" and b.b is a for b in nb[a.uid]):
                    fm = label_mol(lab, bo, q - 1)                        # (an acceptor, R3N->BF3: its atoms, the bond
                                                                          # dative as drawn, as ChemDraw counts it)
                if fm is not None and fm.GetNumAtoms() > 1:
                    if iso:                                               # (13CO2H, 15NO2: the label's own atom)
                        from rdkit import Chem
                        fm = Chem.Mol(fm); fm.GetAtomWithIdx(0).SetIsotope(iso)
                    at.append('NodeType="Fragment"')
                    inner, ext = self._cdx_abbrev(a, fm, nb[a.uid], 0 if fm.HasProp("qset") else q, xy, ids, z, nrad)
                    at.append('BondOrdering="' + " ".join(str(bond_id[id(b)]) for b in ext) + '"')
                elif fm is not None:
                    if q and not fm.HasProp("qset"):                      # (a lone OH-, HS-, NH2-: the charge takes an H)
                        from rdkit import Chem
                        fm = Chem.RWMol(fm); fm.GetAtomWithIdx(0).SetFormalCharge(q); fm.UpdatePropertyCache(False)
                    A0 = fm.GetAtomWithIdx(0); at.append(f'Element="{A0.GetAtomicNum()}"')
                    at.append(f'NumHydrogens="{max(0, A0.GetTotalNumHs() - bo - nrad)}"')   # (HO•, H2N•: the label's H's)
                    if iso or A0.GetIsotope(): at.append(f'Isotope="{iso or A0.GetIsotope()}"')   # (18OH, 15NH2: OH, NH2
                                                                          # are GROUPS; H2^{18}O read as typed)
                else: at.append(f'NodeType="GenericNickname" GenericNickname={_xattr(lab)}')   # (a label bondline cannot read)
            if q: at.append(f'Charge="{q}"')
            if nrad: at.append('Radical="' + {1: "Doublet", 2: "Singlet"}.get(nrad, "Triplet") + '"')
            lt = ""
            if a._g:                                                     # the label as drawn
                runs = [r for g in a._g for r in g["runs"] if str(r[0]).strip()]
                if runs:
                    S = max(r[3] for r in runs); base = [r for r in runs if r[3] > 0.95 * S]
                    yb = float(base[0][2]); same_line = all(abs(float(r[2]) - yb) < 0.6 * S for r in runs)
                    order = sorted(runs, key=lambda r: float(r[1])) if same_line else runs
                    xs = [float(r[1]) for r in runs]; xe = max(float(r[1]) + self.F.adv(str(r[0]), r[3], r[4], r[5]) for r in runs)
                    P = self.P(a); right = same_line and (xe - P[0]) < (P[0] - min(xs))
                    if same_line: al = "Right" if right else "Left"
                    else: al = "Above" if any(float(r[2]) > yb + 0.6 * S for r in runs) else "Below"
                    x_start = min(xs) if same_line else float(base[0][1])
                    bases = [float(r[2]) for r in base]
                    def lface(r):                                         # ChemDraw's formula face (96) makes every
                        f = (1 if r[5] else 0) | (2 if r[4] else 0)       # digit a subscript: a superscript (R1, 13C,
                        if r[3] > 0.95 * S: return f | (0 if any(ch.isdigit() for ch in str(r[0])) else 96)   # Pd^II,
                        if float(r[2]) > min(bases, key=lambda bb: abs(float(r[2]) - bb)) + 0.05 * S: return f | 64   # tBu's
                        return f | (96 if str(r[0]).isdigit() else 32)    # t) is set as one, a full-size digit plain
                    txt = segs([(str(r[0]), lface(r), getattr(r[0], "c", None)) for r in order], None, S, col)   # and a subscript letter as one
                    lt = (f'<t id="{next(ids)}" p="{xy((x_start, yb))}" LabelJustification="{al}" LabelAlignment="{al}">' + txt + "</t>")
            body.append("<n " + " ".join(at) + ">" + inner + lt + "</n>" if (lt or inner) else "<n " + " ".join(at) + "/>")
            if _CDX_SYMBOLS:                                              # its charge, radical and lone pairs: ChemDraw
                nid = node_id[a.uid]; sw = 0.75 * st.size                 # symbols tied to it
                if a._chg and abs(a.charge) == 1:
                    c, r, _ = a._chg; sym = ("Circle" if st.charge == "circle" else "") + ("Plus" if a.charge > 0 else "Minus")
                    marks.append(self._cdx_symbol(sym, c, c - (sw, 0), "Charge", nid, a.color, xy, ci, ids, z))
                    skip_val.append(("chgtext", c))                       # (Style(charge="plain") draws it as text)
                    for pr in prims:
                        if pr[0] == "circle" and pr[1] is c: skip_id.add(id(pr))
                        elif pr[0] == "line" and len(pr[1]) == 2 and all(norm(np.asarray(p, float) - c) <= r + 1e-6 for p in pr[1]): skip_id.add(id(pr))
                if a._rad:
                    c = a._rad[0]; marks.append(self._cdx_symbol("Electron", c, c - (sw, 0), "Radical", nid, a.color, xy, ci, ids, z))
                    for pr in prims:
                        if pr[0] == "dot" and pr[1] is c: skip_id.add(id(pr))
                for l, c, d1, d2 in a._lp:
                    gid = next(ids); lp_id[id(l)] = gid
                    m_ = (np.asarray(d1, float) + np.asarray(d2, float)) / 2; u = m_ - self.P(a); u = u / (norm(u) or 1)
                    marks.append(self._cdx_symbol("LonePair", m_, m_ + norm(np.subtract(d1, d2)) * np.array([-u[1], u[0]]), "Radical", nid, a.color, xy, ci, ids, z, gid=gid))
                    for pr in prims:
                        if pr[0] == "dot" and (pr[1] is d1 or pr[1] is d2): skip_id.add(id(pr))
        for b in bonds:
            at = [f'id="{bond_id[id(b)]}"', f'Z="{next(z)}"', f'B="{node_id[b.a.uid]}"', f'E="{node_id[b.b.uid]}"']
            if b.style == "dative": at.append('Order="dative"')
            elif b.style in ("dot", "dash"): at.append('Order="hydrogen"')      # not a covalent bond (to_rdkit drops both)
            elif b.style == "partial": at.append('Order="1.5"')
            elif b.order != 1: at.append(f'Order="{int(b.order)}"')
            disp = {"wedge": "WedgeBegin", "hash": "WedgedHashBegin", "bold": "Bold", "dash": "Dash", "dot": "Dot", "wavy": "Wavy"}.get(b.style)
            if disp: at.append(f'Display="{disp}"')
            if b.order == 2 or b.style == "partial":
                at.append('DoublePosition="' + {1: "Left", -1: "Right"}.get(self._dside(b), "Center") + '"')
            if b.color: at.append(f'color="{ci(b.color)}"')
            body.append("<b " + " ".join(at) + "/>")
        return f'<fragment id="{fr}">' + "".join(body) + "".join(marks) + "</fragment>"

    def _cdx_symbol(self, kind, p, q, attr, nid, color, xy, ci, ids, z, gid=None):
        """ChemDraw's symbol geometry, read off its own files: the first point is the symbol's centre; the second is
        the centre less the symbol's width along x (charges, electrons) or, for a lone pair, the centre plus the dot
        spacing along the pair (the radial direction turned 90 degrees anticlockwise as drawn)."""
        gid = gid or next(ids); col = f' color="{ci(color)}"' if color else ""
        return (f'<graphic id="{gid}" BoundingBox="{xy(p)} {xy(q)}" Z="{next(z)}"{col} GraphicType="Symbol" SymbolType="{kind}">'
                f'<represent attribute="{attr}" object="{nid}"/></graphic>')

    def _cdx_abbrev(self, a, fm, bonds, q, xy, ids, z, rad=0):
        """The atoms an abbreviation stands for (OMe, CO2Me, Ph ...), as ChemDraw keeps them inside a contracted label:
        an inner fragment, laid out out of sight round the atom, with an external connection point for each bond."""
        from rdkit.Chem import rdDepictor
        from rdkit import Chem
        fm = Chem.RWMol(fm); Chem.Kekulize(fm, clearAromaticFlags=True); na = fm.GetNumAtoms()
        if bonds: fm.AddBond(0, fm.AddAtom(Chem.Atom(0)), Chem.BondType.SINGLE)   # (its neighbour, so a double bond
        rdDepictor.Compute2DCoords(fm)                                           # by it lies trans, as written: CH=CHPh)
        cf = fm.GetConformer(); Q = np.array([[cf.GetAtomPosition(i).x, cf.GetAtomPosition(i).y] for i in range(fm.GetNumAtoms())])
        A = self.P(a); k = self.st.bond / 1.5; nid = {}; s = []; R = np.eye(2)
        if bonds:                                                                # turned so that neighbour lies on the bond
            o = bonds[0].b if bonds[0].a is a else bonds[0].a; u, v = Q[na] - Q[0], self.P(o) - A
            t = np.arctan2(v[1], v[0]) - np.arctan2(u[1], u[0]); R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        for i, x in enumerate(fm.GetAtoms()):
            if i >= na: continue
            p = A + R @ (Q[i] - Q[0]) * k; nid[i] = next(ids)
            at = [f'id="{nid[i]}"', f'p="{xy(p)}"', f'Z="{next(z)}"']
            if x.GetAtomicNum() != 6: at.append(f'Element="{x.GetAtomicNum()}"' if x.GetAtomicNum() else 'NodeType="GenericNickname" GenericNickname="R"')
            if x.GetFormalCharge() + (q if i == 0 else 0): at.append(f'Charge="{x.GetFormalCharge() + (q if i == 0 else 0)}"')
            if x.GetIsotope(): at.append(f'Isotope="{x.GetIsotope()}"')
            r_ = (rad if i == 0 else 0) or x.GetNumRadicalElectrons()   # (Me2N radical cation: its N, not an H the reader
            if i == 0 and not rad: r_ = max(0, r_ - sum(int(b.order) for b in bonds))   # would add; lone CO2-, NO; a
            if r_: at.append('Radical="' + {1: "Doublet", 2: "Singlet"}.get(r_, "Triplet") + '"')   # group's open valence,
                                                                                    # [Si](C)(C)C, is its bonds)
            s.append("<n " + " ".join(at) + "/>")
        ext, ecp = [], []
        for k_, b in enumerate(bonds):
            o = b.b if b.a is a else b.a; e = next(ids); ext.append(b)
            s.append(f'<n id="{e}" p="{xy(self.P(o))}" Z="{next(z)}" NodeType="ExternalConnectionPoint" ExternalConnectionNum="{k_ + 1}"/>')
            s.append(f'<b id="{next(ids)}" Z="{next(z)}" B="{e}" E="{nid[0]}"' + (f' Order="{int(b.order)}"' if b.order in (2, 3) else "") + "/>")
            ecp.append(e)
        for bd in fm.GetBonds():
            if bd.GetEndAtomIdx() >= na: continue
            t = bd.GetBondType(); o = {Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(t, 1)
            s.append(f'<b id="{next(ids)}" Z="{next(z)}" B="{nid[bd.GetBeginAtomIdx()]}" E="{nid[bd.GetEndAtomIdx()]}"' + (f' Order="{o}"' if o != 1 else "") + "/>")
        return f'<fragment id="{next(ids)}" ConnectionOrder="{" ".join(map(str, ecp))}">' + "".join(s) + "</fragment>", ext

    # ------------------------------------------------------------------ arrows
    def _cdx_head_attrs(self, h, w, notch, lw):
        return (f' HeadSize="{round(100 * h / lw)}" ArrowheadCenterSize="{round(100 * notch * h / lw)}"'
                f' ArrowheadWidth="{round(100 * w / lw)}"')

    def _cdx_curly(self, c, xy, xyz, ci, ids, z, node_id, bond_id, lp_id):
        """A curly arrow: a ChemDraw arc arrow tied to its source and target (atom, bond or lone pair) when its shaft is
        one circular arc, else a curve through its shaft."""
        st = self.st
        if getattr(c, "_arc", None) is None: return None
        Tt, P, d = np.asarray(c._T, float), np.asarray(c._P, float), np.asarray(c._d, float)
        H = np.asarray(c._head, float); col = c.color or st.arrow
        if c.kind == "full": head = "Full"
        else:
            off = [cross(d, h - P) for h in H]; barb = H[int(np.argmax(np.abs(off)))]
            head = "HalfLeft" if cross(d, barb - P) > 0 else "HalfRight"     # (seen from the tail, as ChemDraw does)
        ha = self._cdx_head_attrs(st.c_head_len, st.c_head_w * (1.25 if c.kind != "full" else 1.0), st.head_notch, st.alw)
        line = ' LineType="Dashed"' if getattr(c, "dashed", False) else ""
        def obj(x):
            if isinstance(x, LP): return lp_id.get(id(x))
            if isinstance(x, Atom): return node_id.get(x.uid)
            if isinstance(x, (tuple, list)) and len(x) == 2 and isinstance(x[0], Atom):
                b = x[0].mol.find(*x); return bond_id.get(id(b)) if b is not None else None
            return None
        src, dst = obj(c.src), obj(self._edst(c))
        tie = (f' ArrowSource="{src}"' if src else "") + (f' ArrowTarget="{dst}"' if dst else "")
        S = np.asarray(c._arc, float)
        M, E = S[len(S) // 2], S[-1]                                       # circle through tail, middle and head base
        A_, B_, C_ = Tt, M, E
        D = 2 * (A_[0] * (B_[1] - C_[1]) + B_[0] * (C_[1] - A_[1]) + C_[0] * (A_[1] - B_[1]))
        if abs(D) > 1e-9:
            ux = ((A_ @ A_) * (B_[1] - C_[1]) + (B_ @ B_) * (C_[1] - A_[1]) + (C_ @ C_) * (A_[1] - B_[1])) / D
            uy = ((A_ @ A_) * (C_[0] - B_[0]) + (B_ @ B_) * (A_[0] - C_[0]) + (C_ @ C_) * (B_[0] - A_[0])) / D
            Cc = np.array([ux, uy]); R = norm(Tt - Cc)
            dev = float(np.max(np.abs(np.hypot(*(S - Cc).T) - R)))
            if dev < 0.25 and R < 40 * st.bond:
                a0 = math.atan2(*(Tt - Cc)[::-1]); am = math.atan2(*(M - Cc)[::-1]); a1 = math.atan2(*(E - Cc)[::-1])
                s1 = (am - a0 + math.pi) % (2 * math.pi) - math.pi; s2 = (a1 - am + math.pi) % (2 * math.pi) - math.pi
                sw = s1 + s2 + math.copysign(norm(P - E) / R, s1 + s2)    # ChemDraw's head lies on the arc: run on to the tip
                sweep = math.degrees(sw)                                   # signed, counter-clockwise as seen
                P = Cc + R * np.array([math.cos(a0 + sw), math.sin(a0 + sw)])
                bb = np.vstack([S, H]); lo, hi = bb.min(0), bb.max(0)
                return (f'<arrow id="{next(ids)}" BoundingBox="{xy((lo[0], hi[1]))} {xy((hi[0], lo[1]))}" Z="{next(z)}"'
                        f' color="{ci(col)}" LineWidth="{_f(st.alw)}"{line} FillType="None" ArrowheadHead="{head}" ArrowheadType="Solid"'
                        f'{ha} AngularSize="{_f(sweep)}" Head3D="{xyz(P)}" Tail3D="{xyz(Tt)}" Center3D="{xyz(Cc)}"'
                        f' MajorAxisEnd3D="{xyz(Cc + (R, 0))}" MinorAxisEnd3D="{xyz(Cc - (0, R))}"{tie}/>')
        cp = " ".join(xy(q) for q in _fit_pts(np.vstack([S, P[None]])))
        return (f'<curve id="{next(ids)}" Z="{next(z)}" color="{ci(col)}" LineWidth="{_f(st.alw)}"{line} CurveType="{8 if head == "Full" else 32}"'
                f' ArrowheadHead="{head}" ArrowheadType="Solid" HeadSize="{round(100 * st.c_head_len / st.alw)}"'
                f' HeadCenterSize="{round(100 * st.head_notch * st.c_head_len / st.alw)}" HeadWidth="{round(100 * st.c_head_w / st.alw)}"'
                f' CurvePoints="{cp}"/>')

    def _cdx_rarrow(self, it, xyz, ids, z):
        """A reaction arrow as ChemDraw arrows (two for the stacked multi-step arrow and an unequal equilibrium), and the
        primitives of bondline's drawing they replace."""
        st = self.st
        g = self._item_geo(it)
        ref = RArrow(kind=it.kind, dashed=getattr(it, "dashed", False), vertical=it.vertical); ref._B = it._B
        n0 = len(self._item_geo(ref)["prims"]); main = g["prims"][:n0]
        if not main: return None
        P = np.vstack([np.asarray(pr[1], float).reshape(-1, 2) for pr in main if pr[0] in ("line", "poly")])
        x, y = it.x, it.y
        if it.vertical:
            L = y - float(P[:, 1].min()); a, b = np.array([x, y]), np.array([x, y - L]); fw = np.array([0.0, -1.0])
        else:
            L = float(P[:, 0].max()) - x; a, b = np.array([x, y]), np.array([x + L, y]); fw = np.array([1.0, 0.0])
        if it.kind == "<<=>":                                              # (its far end is the long half's tail, set in
            L += 0.115 * st.bond; b = a + fw * L                           # 0.115 bond from the arrow's end)
        sd = -perp(fw)                                                     # (the side below a level arrow)
        hd = self._cdx_head_attrs(st.head_len, st.head_w, st.head_notch, st.lw)
        line = ' LineType="Dashed"' if getattr(it, "dashed", False) else ""
        def arrow(t, h, extra):
            return (f'<arrow id="{next(ids)}" Z="{next(z)}" LineWidth="{_f(st.lw)}"{line} FillType="None"{extra}'
                    f' ArrowheadType="Solid"{hd} Head3D="{xyz(h)}" Tail3D="{xyz(t)}"/>')
        k = it.kind; els = []
        if k == "->": els = [arrow(a, b, ' ArrowheadHead="Full"')]
        elif k == "<-": els = [arrow(b, a, ' ArrowheadHead="Full"')]
        elif k == "<->": els = [arrow(a, b, ' ArrowheadHead="Full" ArrowheadTail="Full"')]
        elif k == "-/->": els = [arrow(a, b, ' ArrowheadHead="Full" NoGo="Cross"')]
        elif k == "<-/-": els = [arrow(b, a, ' ArrowheadHead="Full" NoGo="Cross"')]
        elif k in ("=>", "<="):
            return None                                                    # retrosynthesis: kept as drawn
        elif k == "<=>":
            sp = round(100 * 0.23 * st.bond / st.lw)
            els = [arrow(a, b, f' ArrowheadHead="HalfLeft" ArrowheadTail="HalfLeft" ArrowShaftSpacing="{sp}"')]
        elif k in ("<=>>", "<<=>"):
            o = sd * -0.115 * st.bond; c, h_ = (a + b) / 2, (b - a) * 0.25
            fa, fb = (c - h_, c + h_) if k == "<<=>" else (a, b); ra, rb = (c - h_, c + h_) if k == "<=>>" else (a, b)
            g_ = lambda t, h: t + (h - t) / norm(h - t) * 0.115 * st.bond   # (each half's tail set in: staggered, as drawn)
            els = [arrow(g_(fa + o, fb + o), fb + o, ' ArrowheadHead="HalfLeft"'), arrow(g_(rb - o, ra - o), ra - o, ' ArrowheadHead="HalfLeft"')]
        elif k == "->>":
            sy = 0.3 * st.bond; l = 0.58 * L
            els = [arrow(a - sd * sy, a - sd * sy + fw * l, ' ArrowheadHead="Full"'),
                   arrow(b + sd * sy - fw * l, b + sd * sy, ' ArrowheadHead="Full"')]
        else: return None
        return els, list(main)

    # ------------------------------------------------------------------ the rest, as drawn
    def _cdx_prim(self, pr, xy, ci, ids, z):
        st = self.st; k = pr[0]
        def curve(pts, col, extra="", lw=None):
            return (f'<curve id="{next(ids)}" Z="{next(z)}" color="{ci(col)}"' + (f' LineWidth="{_f(lw)}"' if lw is not None else "")
                    + extra + f' CurvePoints="{" ".join(xy(q) for q in pts)}"/>')
        if k == "line":
            P = np.asarray(pr[1], float); dash = ' LineType="Dashed" CurveType="2"' if pr[4] else ""
            pts = _fit_pts(P) if len(P) > 8 else _poly_pts(P)
            return [curve(pts, pr[3], dash, pr[2])]
        if k == "poly":
            return [curve(_poly_pts(pr[1], closed=True), pr[2], ' Closed="yes" FillType="Solid" CurveType="129"', 0.0)]
        if k == "circle":
            lw = pr[5] if len(pr) > 5 else 0.8 * st.lw
            return [curve(_circle_pts(pr[1], pr[2]), pr[3], ' Closed="yes"' + (' FillType="Solid" CurveType="129"' if pr[4] else ' CurveType="1"'), lw)]
        if k == "dot":
            return [curve(_circle_pts(pr[1], pr[2]), pr[3], ' Closed="yes" FillType="Solid" CurveType="129"', 0.0)]
        if k == "orb":
            fill = pr[5] if (len(pr) > 5 and pr[4:5] == ("open",)) else pr[1]
            out = [curve(_poly_pts(fill, closed=True), pr[2], ' Closed="yes" FillType="Solid" CurveType="129"', 0.0)]
            out.append(curve(_poly_pts(pr[1], closed=not (pr[4:5] == ("open",))), pr[3], "", st.lw))
            return out
        return []


__all__ = [n for n in list(globals()) if not n.startswith("__")]
