"""bondline engine: text. Fonts and the rich-text parser (parse_rich); typography of formulas, units and chemical
text (_formula_markup, _formula_units, _formula_out, _chemtext, _typo and their helpers: LOOKALIKE, _suspended,
_salt, _PEEL, _DESCR, _NNLOC, _NAMEPRE); label parsing and anchoring (ABBR ... unit_runs, anchor_first, _anchor,
SIDED) and the element and metal sets labels are read with (ELEMENTS, VALENCE, METALS_T, HETMET, METALS)."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
from ._core import *  # noqa: F401,F403


LPCH = "\ue000"                   # a lone pair written in text ("B:", ":NEt3"): drawn as the dots used on atoms
VGLYPH = {"→": 1.25, "←": 1.25, "⇌": 1.25, "⊕": 0.80, "⊖": 0.80, LPCH: 0.42}   # drawn as vector shapes at the house weight
                                                                    # (advance in em); ⊕ ⊖ match the circled charges on atoms
_VSPLIT = re.compile("([" + "".join(VGLYPH) + "])")
SIGNS = "+−"                      # drawn as bars no lighter than the charge marks' (Fonts._sign)
_SSPLIT = re.compile("([" + "".join(VGLYPH) + re.escape(SIGNS) + "])")
SUPCH = dict(zip("⁺⁻⁰¹²³⁴⁵⁶⁷⁸⁹ⁿ", "+−0123456789n")); SUBCH = dict(zip("₀₁₂₃₄₅₆₇₈₉₊₋", "0123456789+−"))

NONROUND = set("ILTYJ17ijlrft)")   # letters far narrower than their cell: bonds and marks clear their real outline,
                                    # not the cap-height circle (which leaves a gap beside I, L, the t of Et, the ) of
                                    # Me2P(O))
GREEK = re.compile("[\u0370-\u03ff\u1f00-\u1fff]+")
GREEK_FONTS = ("Liberation Serif", "Times New Roman", "Times", "Nimbus Roman", "DejaVu Serif")
class Fonts:
    def __init__(self, families, greek="serif"):
        """greek="serif": Greek letters (Δ, δ, ν, α ...) come from a Times-style serif, as ChemDraw's Symbol font and most
        journals set them (a sans hν is hard to tell from hv), scaled to the label font's cap height."""
        self.family = "DejaVu Sans"
        for f in families:
            try:
                findfont(FontProperties(family=f), fallback_to_default=False); self.family = f; break
            except Exception:
                pass
        self.fallback = self.family not in (families[:-1] if len(families) > 1 else families)   # (one family, missing)
        self._p, self._w = {}, {}
        self.cap = TextPath((0, 0), "H", size=100, prop=self.prop()).get_extents().y1 / 100.0
        self.gfamily = None; self.gscale = 1.0
        if greek == "serif":
            for f in GREEK_FONTS:
                try:
                    findfont(FontProperties(family=f), fallback_to_default=False); self.gfamily = f; break
                except Exception:
                    pass
            if self.gfamily:
                self.gscale = self.cap / (TextPath((0, 0), "H", size=100, prop=self.gprop()).get_extents().y1 / 100.0)
    def gprop(self, it=False, bd=False):
        k = ("g", it, bd)
        if k not in self._p:
            self._p[k] = FontProperties(family=self.gfamily, style="italic" if it else "normal", weight="bold" if bd else "normal", size=100)
        return self._p[k]
    def _gsplit(self, s):
        """s as (text, is_greek) pieces; Greek pieces are drawn from the serif face when there is one."""
        if not self.gfamily or not GREEK.search(s): return [(s, False)]
        out, i = [], 0
        for m in GREEK.finditer(s):
            if m.start() > i: out.append((s[i:m.start()], False))
            out.append((m.group(0), True)); i = m.end()
        if i < len(s): out.append((s[i:], False))
        return out
    def prop(self, it=False, bd=False):
        k = (it, bd)
        if k not in self._p:
            self._p[k] = FontProperties(family=self.family, style="italic" if it else "normal",
                                        weight="bold" if bd else "normal", size=100)
        return self._p[k]
    def adv(self, s, size, it=False, bd=False):
        s = s.translate(LOOKALIKE); k = (s, it, bd)
        if k not in self._w:
            parts = self._gsplit(s)
            if len(parts) > 1 or parts[0][1]:
                self._w[k] = sum((text_to_path.get_text_width_height_descent(t, self.gprop(it, bd), ismath=False)[0] / 100.0 * self.gscale)
                                 if g else self.adv(t, 1.0, it, bd) for t, g in parts)
            elif any(ch in VGLYPH for ch in s):
                self._w[k] = sum(VGLYPH[g] if g in VGLYPH else self.adv(g, 1.0, it, bd) for g in _VSPLIT.split(s) if g)
            else:
                with warnings.catch_warnings():               # a missing glyph is reported by check() and raised on saving
                    warnings.simplefilter("ignore"); self._w[k] = text_to_path.get_text_width_height_descent(s, self.prop(it, bd), ismath=False)[0] / 100.0
        return self._w[k] * size
    def missing(self, s):
        """Characters of s that the active font has no glyph for (vector glyphs and spaces excepted)."""
        if not hasattr(self, "_ft"):
            from matplotlib import ft2font
            self._ft = ft2font.FT2Font(findfont(self.prop(), fallback_to_default=True)); self._miss = {}
        if self.gfamily and not hasattr(self, "_gft"):
            from matplotlib import ft2font
            self._gft = ft2font.FT2Font(findfont(self.gprop(), fallback_to_default=True))
        out = []
        for ch in s.translate(LOOKALIKE):
            if ch in VGLYPH or ch == " ": continue
            if ch not in self._miss:
                ft = self._gft if (self.gfamily and GREEK.match(ch)) else self._ft
                self._miss[ch] = ft.get_char_index(ord(ch)) == 0
            if self._miss[ch]: out.append(ch)
        return out
    def _vglyph(self, g, x, y, size):
        """Vector arrow glyphs (→ ← ⇌) in reaction-arrow proportions, centred on the cap height; ⊕ ⊖ as the circled
        charges drawn on atoms (ring 0.33 em, lighter than the sign, centred a little above mid cap height)."""
        from matplotlib.path import Path as _P
        em = size; yc = y + self.cap * size / 2; t2 = 0.0375 * em; hh = 0.34 * em; hw = 0.10 * em; k = 0.875
        x0, x1 = x + 0.125 * em, x + 1.125 * em; polys = []
        if g == LPCH:                            # two lone-pair dots (0.165 em, centres 0.377 em apart) stacked like a
            r = 0.0825 * em; cx = x + 0.21 * em; verts, codes = [], []           # colon, 0.13 em clear of the letter
            th = np.linspace(0, 2 * math.pi, 37)[:-1]
            for cy in (yc - 0.1885 * em, yc + 0.1885 * em):
                P = [(cx + r * math.cos(t), cy + r * math.sin(t)) for t in th]
                verts += P + [P[0]]; codes += [_P.MOVETO] + [_P.LINETO] * (len(P) - 1) + [_P.CLOSEPOLY]
            return _P(np.array(verts, float), codes)
        if g in ("⊕", "⊖"):
            c = np.array([x + 0.40 * em, y + 0.62 * self.cap * size]); r = 0.33 * em; tr, tm = 0.0693 * em, 0.0792 * em
            th = np.linspace(0, 2 * math.pi, 73)[:-1]
            outer = c + np.column_stack([np.cos(th), np.sin(th)]) * (r + tr / 2)
            inner = (c + np.column_stack([np.cos(th), np.sin(th)]) * (r - tr / 2))[::-1]
            s = 0.58 * r + tm / 2
            bars = [[(c[0] - s, c[1] - tm / 2), (c[0] + s, c[1] - tm / 2), (c[0] + s, c[1] + tm / 2), (c[0] - s, c[1] + tm / 2)]]
            if g == "⊕": bars.append([(c[0] - tm / 2, c[1] - s), (c[0] + tm / 2, c[1] - s), (c[0] + tm / 2, c[1] + s), (c[0] - tm / 2, c[1] + s)])
            verts, codes = [], []
            for P in [outer, inner] + bars:
                P = [tuple(p) for p in P]; verts += P + [P[0]]; codes += [_P.MOVETO] + [_P.LINETO] * (len(P) - 1) + [_P.CLOSEPOLY]
            return _P(np.array(verts, float), codes)
        def full(xa, xb, yy):                    # tail xa, tip xb (either direction)
            sg = 1 if xb > xa else -1; xn = xb - sg * k * hh; xs = xn - sg * (t2 / hw) * (1 - k) * hh
            return [(xa, yy - t2), (xs, yy - t2), (xb - sg * hh, yy - hw), (xb, yy), (xb - sg * hh, yy + hw), (xs, yy + t2), (xa, yy + t2)]
        def harpoon(xa, xb, yy, up):             # half head: one barb, above (up) or below the shaft
            sg = 1 if xb > xa else -1; sy = 1 if up else -1
            return [(xa, yy - sy * t2), (xb, yy - sy * t2), (xb - sg * hh, yy + sy * hw), (xb - sg * k * hh, yy + sy * t2), (xa, yy + sy * t2)]
        if g == "→": polys = [full(x0, x1, yc)]
        elif g == "←": polys = [full(x1, x0, yc)]
        else: polys = [harpoon(x0, x1, yc + 0.09 * em, True), harpoon(x1, x0, yc - 0.09 * em, False)]
        verts, codes = [], []
        for P in polys:
            verts += list(P) + [P[0]]; codes += [_P.MOVETO] + [_P.LINETO] * (len(P) - 1) + [_P.CLOSEPOLY]
        return _P(np.array(verts, float), codes)
    sign_w = 0.0                         # pt: the least bar weight of a + or − in text (Scene sets it to its charge marks')
    def _sign(self, g, x, y, size, it=False, bd=False, op=False):
        """A + or − in text as two (one) flat bars where the font draws it, but never lighter than sign_w: at the
        superscript size the font's own sign is half a letter's stem (H⁺, Na⁺ read faint), so every sign in a figure
        carries the weight of the signs in its circled charges, at any size. (An operator, op, keeps the font's weight.)"""
        from matplotlib.path import Path as _P
        k = ("sign", g, it, bd)
        if k not in self._w:
            e = TextPath((0, 0), g, size=100, prop=self.prop(it, bd)).get_extents()
            em = TextPath((0, 0), "−", size=100, prop=self.prop(it, bd)).get_extents()          # the font's bar weight
            self._w[k] = ((e.x0 + e.x1) / 200, (e.y0 + e.y1) / 200, (e.x1 - e.x0) / 200, (em.y1 - em.y0) / 100)
        cx, cy, h, t0 = self._w[k]; c = (x + cx * size, y + cy * size); h *= size; t = max(t0 * size, 0 if op else self.sign_w) / 2
        bars = [[(c[0] - h, c[1] - t), (c[0] + h, c[1] - t), (c[0] + h, c[1] + t), (c[0] - h, c[1] + t)]]
        if g == "+": bars.append([(c[0] - t, c[1] - h), (c[0] + t, c[1] - h), (c[0] + t, c[1] + h), (c[0] - t, c[1] + h)])
        verts, codes = [], []
        for P in bars: verts += P + [P[0]]; codes += [_P.MOVETO] + [_P.LINETO] * 3 + [_P.CLOSEPOLY]
        return _P(np.array(verts, float), codes)
    def path(self, s, x, y, size, it=False, bd=False):
        s = s.translate(LOOKALIKE); miss = self.missing(s)
        if miss:
            raise ValueError("the house font has no glyph for " + ", ".join(f"'{c}' (U+{ord(c):04X})" for c in dict.fromkeys(miss))
                             + f" in {s!r}: write it another way (Δ, hν, °C, −, ‡, δ+ and → are available; use S.arrow(kind='<=>') for equilibria)")
        gp = self._gsplit(s)
        if any(ch in VGLYPH or ch in SIGNS for ch in s) or len(gp) > 1 or gp[0][1]:
            from matplotlib.path import Path as _P
            parts, cx = [], x
            for t, g in gp:
                vs = _SSPLIT.split(t) if not g else [t]
                for i, v in enumerate(vs):
                    if not v: continue
                    if v in VGLYPH: parts.append(self._vglyph(v, cx, y, size))
                    elif g: parts.append(TextPath((cx, y), v, size=size * self.gscale, prop=self.gprop(it, bd)))
                    elif v in SIGNS: parts.append(self._sign(v, cx, y, size, it, bd, op="".join(vs[i + 1:])[:1].isspace()))
                    elif v.strip(): parts.append(TextPath((cx, y), v, size=size, prop=self.prop(it, bd)))
                    cx += self.adv(v, size, it, bd)
            return _P.make_compound_path(*parts)
        return TextPath((x, y), s, size=size, prop=self.prop(it, bd))
    def hull(self, ch, it=False, bd=False):
        """Convex hull of one glyph's outline at size 1 (array of vertices, CCW), or None for blank glyphs."""
        ch = ch.translate(LOOKALIKE); k = (ch, it, bd)
        if not hasattr(self, "_h"): self._h = {}
        if ch.isspace(): return None
        if k not in self._h:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                polys = (self._vglyph(ch, 0, 0, 100) if ch in VGLYPH else
                         TextPath((0, 0), ch, size=100 * self.gscale, prop=self.gprop(it, bd)) if (self.gfamily and GREEK.match(ch)) else
                         TextPath((0, 0), ch, size=100, prop=self.prop(it, bd))).to_polygons(closed_only=False)
            v = np.vstack(polys) if polys else np.zeros((0, 2))       # points on the outline itself (curves flattened),
            self._h[k] = _thin(_hull(v / 100.0)) if len(v) > 2 else None   # not the Bezier control points around it
        return self._h[k]

# ------------------------------------------------------------------ rich text and labels
SUBF = 0.70
SUPY = 0.50      # superscript raise (em): its foot clears a bond drawn to the letter's middle (R¹, Pd⁰) by ~0.9 pt
class _CStr(str):
    """The text of a run set in its own colour (<c=..>): the colour rides on the string, which drawing reads; slices and
    joins (measuring, checking) drop it."""
def parse_rich(s, _sz=1.0, _y=0.0, _it=False, _bd=False, _c=None):
    """'<i>..</i>', '<b>..</b>', '<c=#E8261A>..</c>' colour, '_{..}' / '_x' subscript, '^{..}' / '^x' superscript; they
    nest (10^{pK_a(H_3O^+)})."""
    runs, it, bd, cs, i, buf = [], _it, _bd, [_c], 0, ""
    def flush():
        nonlocal buf
        if buf:
            if cs[-1]: buf = _CStr(buf); buf.c = cs[-1]
            runs.append((buf, _sz, _y, it, bd)); buf = ""
    while i < len(s):
        mc = re.match(r"<c=([^<>\s]+)>|</c>", s[i:])
        if mc:
            flush(); i += mc.end()
            if mc.group(1): cs.append(mc.group(1))
            elif len(cs) > 1: cs.pop()
            continue
        for tag, val in (("<i>", ("it", True)), ("</i>", ("it", False)), ("<b>", ("bd", True)), ("</b>", ("bd", False))):
            if s.startswith(tag, i):
                flush(); i += len(tag)
                if val[0] == "it": it = val[1]
                else: bd = val[1]
                break
        else:
            c = s[i]
            if c in "_^" and i + 1 < len(s):
                flush()
                if s[i + 1] == "{":
                    d, j = 0, i + 1
                    while j < len(s):
                        d += (s[j] == "{") - (s[j] == "}")
                        if d == 0: break
                        j += 1
                    txt = s[i + 2:j]; i = j + 1
                else: txt = s[i + 1]; i += 2
                runs += parse_rich(txt, _sz * SUBF, _y + (-0.25 if c == "_" else SUPY) * _sz, it, bd, cs[-1]); continue
            buf += c; i += 1
    flush(); return runs

ELEMENTS = set(("D H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb "
                 "Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W "
                 "Re Os Ir Pt Au Hg Tl Pb Bi Th U").split())
TEXT_UNITS = sorted(set(("TBDMS TBDPS TIPS TBS TMS TES Fmoc Boc Cbz Troc PMP PMB DMAP Mes Tol Piv Ph Me Et Pr Bu Bn Bz Ac "
                         "Ts Ms Tf Ns Nf Cy Py Ad Np Tr Xyl Hex Pent Hept Oct Dec Cp Cp* IMes SIMes IPr SIPr BINAP "
                         "dppf dppe dppp dppb dmpe acac dba cod COD nbd bpy bipy phen ppy dtbbpy dtbpy bpz dap pin cat "
                         "dme glyme py tmeda TMEDA en terpy tpy dF OAc OTf OTs OMs THF").split()), key=len, reverse=True)
TEXT_GENERIC = ("R", "Ar", "X", "Y", "Z", "L", "M", "E", "Nu", "Hal", "LG", "PG")
def _formula_markup(tok):
    """A word written as a formula (H2O, CH2Cl2, Pd(PPh3)4, Et3N, iPr2NEt, H3O+, PF6-, Fe2+, R1, Pd0, [Ru(bpy)3]2+)
    in rich-text markup: counts subscript, numbered groups (R¹) and a metal's zero oxidation state superscript, charges
    superscript, alkyl prefixes italic superscripts (ᵗBuOK) as in labels. None if the word is not a formula or needs
    no change (THF, PCC, C1, E2, a number)."""
    units = _formula_units(tok)
    if units is None: return None
    if not any(k in ("d", "q", "p", "ph", "os") for k, _ in units): return None
    atoms = [k for k, _ in units if k in ("u", "g")]
    if not atoms: return None
    return _formula_out(units, atoms)
def _formula_units(tok):
    """A word parsed as a formula: [(kind, text)] with kind 'u' unit, 'g' generic group, 'p' alkyl prefix, 'o'/'c'
    bracket, 'd' digits, 'q' closing charge, "'" prime, 'os' oxidation state; None if it is not one."""
    if not tok or not tok[0].isalpha() and tok[0] not in "([": return None
    units, i, n = [], 0, len(tok)
    while i < n:
        c = tok[i]
        mo = re.match(r"\((?:0|I{1,3}|IV|VI{0,3}|V)\)", tok[i:])
        if mo and units and units[-1][0] == "u" and units[-1][1] in METALS_T:   # Pd(0), Pd(II): as written
            units.append(("x", mo.group(0))); i += mo.end(); continue
        mo = re.match(r"(?:VIII|VII|VI|IV|III|II)(?![a-z])", tok[i:])   # PdII as in labels (CuI: an iodide; a V is the
        if mo and units and units[-1][0] == "u" and units[-1][1] in METALS_T and units[-1][1] != "V":   # numeral's: (VII)
            units.append(("os", mo.group(0))); i += mo.end(); continue
        mo = re.match(r"([omp])-(tolyl|anisyl|xylyl|Tol|An)(?![a-z])", tok[i:])   # P(o-tolyl)3
        if mo: units.append(("x", "<i>" + mo.group(1) + "</i>-" + mo.group(2))); i += mo.end(); continue
        if c == "." and units and tok[i + 1:i + 2].isalnum():   # an adduct or salt written with a full stop: Et3N.HCl
            units.append(("x", ".")); i += 1; continue
        mo = re.match(r"\(([A-Za-z][A-Za-z0-9*-]+)\)", tok[i:])   # (esp), (TFA), (p-cymene): a ligand the units do
        if mo and _formula_units(mo.group(1)) is None:          # not hold, kept as typed (its o-, m-, p- italic)
            units += [("o", "("), ("x", re.sub(r"^([omp])-", r"<i>\1</i>-", mo.group(1))), ("c", ")")]; i += mo.end(); continue
        if c in "([": units.append(("o", c)); i += 1; continue
        if c in ")]": units.append(("c", c)); i += 1; continue
        if c in "'′": units.append(("'", c)); i += 1; continue
        if c in "0123456789":                                   # (ASCII digits only: H₂O typed with its own
            j = i                                               # subscript is kept as typed)
            while j < n and tok[j] in "0123456789": j += 1
            units.append(("d", tok[i:j])); i = j; continue
        if c in "+-−" and i == n - 1: units.append(("q", "−" if c in "-−" else "+")); i += 1; continue
        hit = None
        for p in ("tert-", "sec-", "t-", "i-", "n-", "s-", "t", "i", "n", "s"):   # an alkyl prefix only before an alkyl
            if tok.startswith(p, i):                                              # group (NaOt-Bu keeps its hyphen)
                for a in ("Bu", "Pr", "Pent", "Hex", "Am"):
                    if tok.startswith(a, i + len(p)): hit = ("ph" if p.endswith("-") else "p", p.rstrip("-")); break
            if hit: break
        if hit: units.append(hit); i += len(hit[1]) + (1 if hit[0] == "ph" else 0); continue
        for a in TEXT_UNITS:
            if tok.startswith(a, i): hit = ("u", a); break
        if not hit:
            for g in sorted(TEXT_GENERIC, key=len, reverse=True):
                if tok.startswith(g, i) and not (g in ("E", "M", "L", "X", "Y", "Z", "R") and tok[i:i + 2] in ELEMENTS and len(g) == 1 and tok[i:i + 2] != g):
                    hit = ("g", g); break
        if not hit and tok[i:i + 2] in ELEMENTS and tok[i + 1:i + 2].islower() and not (tok[i] in "NPBO" and _group(tok, i) == tok[i]):
            hit = ("u", tok[i:i + 2])   # not NiPr2, PtBu3: N(iPr)2, P(tBu)3 as in labels (S: SnBu_3)
        if not hit and tok[i] in ELEMENTS: hit = ("u", tok[i])
        if not hit and tok[i] == "n" and units and units[-1][0] in ("c", "g") and units[-1][1] in (")", "]", "L"):
            hit = ("d", "n")                                       # (CH2)n, Ln: a count
        if not hit: return None
        units.append(hit); i += len(hit[1])
    return units
def _formula_out(units, atoms):
    if len(atoms) == 1 and units[0][0] == "u" and units[0][1] == "C" and len(units) in (2, 3) and units[1][0] == "d" and \
            units[2:] in ([], [("'", "′")], [("'", "'")]): return None   # C1, C2, C3′: locants
    numbered = sum(1 for j, (k, v) in enumerate(units[:-1]) if k == "g" and units[j + 1][0] == "d") > 1
    out, j = [], 0
    while j < len(units):
        k, v = units[j]
        if k == "p": out.append("<i>^{" + v + "}</i>")
        elif k == "ph": out.append("<i>" + v + "</i>-")
        elif k == "x": out.append(v)
        elif k == "d":
            pk, pv = units[j - 1] if j else (None, None)
            if pk is None or pk == "o": return None
            if pk == "x" and pv == ".": out.append(v); j += 1; continue   # MgSO4.7H2O: a coefficient
            if j == len(units) - 2 and units[j + 1][0] == "q":    # digits before a closing charge: Fe2+, SO42−, [..]2+, NH4+
                if pk == "c" and pv == "]" or len(atoms) == 1 and pk == "u" and len(units) == 3 and \
                        not (pv in ("N", "I", "Br") and v == "3" or pv == "N" and v == "2"):   # N3-, I3-, N2+: azide,
                                                                   # triiodide, diazonium (N_3^-, ArN_2^+; no N²⁺ exists)
                    out.append("^{" + v + units[j + 1][1] + "}"); j += 2; continue
                if len(v) == 2 and pk in ("u", "c", "g"):
                    out.append("_{" + v[0] + "}^{" + v[1] + units[j + 1][1] + "}"); j += 2; continue
            if pk == "g" and v != "n" and (numbered or len(units) == 2 and pv not in ("X", "Hal") or v == "1"):
                out.append("^{" + v + "}")                          # R1, Ar2: numbered; X2: a dihalogen
            elif v == "0" and pk == "u" and pv in METALS_T: out.append("^{0}")
            elif v == "1" and pk != "c": return None                # nobody writes a count of one: not a formula (C1-C2)
            else: out.append("_{" + v + "}")
        elif k in ("q", "os"): out.append("^{" + v + "}")
        elif k == "'": out.append("′")                          # R′, CO₂R′: a prime, not an apostrophe
        else: out.append(v)
        j += 1
    return "".join(out)
METALS_T = set("Li Na K Cs Mg Ca B Al Sc Ti Zr Hf V Nb Ta Cr Mo W Mn Re Fe Ru Os Co Rh Ir Ni Pd Pt Cu Ag Au Zn Cd Hg Sn Pb Bi La Ce Sm Yb".split())
_SN = re.compile(r"(?<![A-Za-z])S([NE]|RN)(1|2|i|Ar)(?=$|[^A-Za-z0-9])")
# a word: a tag (<c=#..>) stays inside it, as do the commas of (R,R)-, (1R,2S)-, N,N- (word()'s helpers: end of file)
_DI = r"(?:\d+[a-z]?)?(?:RS|SR|a[RS]|[RS][ap]|[RSEZ])\*?"          # one descriptor: R, 1R, 4aR, R*, RS (racemic), aR, Rp
_WORD = re.compile(r"(?:<[^<>]*>|\(%s(?:[,/]%s)+\)|(?<![A-Za-z])[EZRS]/[EZRS]-(?=[a-z])|[NOSCP]['′]*(?:,[NOSCP]['′]*)+-(?=[A-Za-z(])|[^\s,;/:·=<])+"
                   % (_DI, _DI))                       # ((2RS,3SR)-, E/Z-isomers: one word)
def _chemtext(s):
    """Chemical typography for running text (conditions, captions, notes): formulas typeset as in labels (H₂O, CH₂Cl₂,
    Pd(PPh₃)₄, Et₃N, H₃O⁺, Fe²⁺, ᵗBuOK, R¹, Pd⁰), S_N2 / S_EAr, E1_cB, p<i>K</i>_a, italic stereodescriptors ((R)-, (E)-,
    (1R,2S)-), italic locant and isomer prefixes (O-silylation, N-oxide, N,N-, p-TsOH, m-CPBA, cis-, trans-, syn-, anti-,
    fac-, n-butyl, tert-butyl; suspended: C- vs O-alkylation), hapticity (η⁶-) and unit exponents (mol⁻¹, cm⁻¹).
    Words already holding markup (_ ^ <) are left alone; a backslash before a word keeps it as typed (\\C2)."""
    if not s or not re.search(r"[A-Za-zηκμµ]", s): return s      # (η3/η1: hapticity alone)
    numx = re.search(r"(?<![A-Za-z])(?:X|Hal)(?:1(?!\d)|\d+'?\s*=)", s)  # X1 or X2 = Cl: numbered, not a dihalogen
    def symbolic(w):                                       # B, Nu, Base, X, NEt3, R3N, HO ...: a species, not a word of prose
        return w in ("B", "Base", "Nu", "E", "X", "Y", "Z", "A", "M", "L", "R", "Ar") or (len(w) <= 6 and _formula_units(w) is not None
                                                                                             and w not in ACRONYMS | _SOLVENTS)   # (THF:, DBU:, MeOH:)
    s = re.sub(r"(?<![\w:\\])([A-Za-z][A-Za-z0-9]{0,5}):(?=$|[⊖⊕⁻⁺\-−+,;)^]|\s+(?:$|[⊖⊕⁻⁺\-−+]))",   # B:, Nu:−, B: + HA;
               lambda q: q.group(1) + LPCH if symbolic(q.group(1)) else q.group(0), s)    # not R: Me, H2O: 5 mL
    s = re.sub(r"(?:(?<=^)|(?<=[\s(])):(?=([A-Za-z][A-Za-z0-9]{0,5})(?:$|[\s⊖⊕⁻⁺\-−+,;)^]))",
               lambda q: LPCH if symbolic(q.group(1)) else q.group(0), s)
    def word(m):
        w = m.group(0); W = lambda x: word(re.match(r".*", x))
        if w.startswith("\\"): return w[1:]
        mt = re.fullmatch(r"((?:<[^<>]*>)*)(.*?)((?:<[^<>]*>)*)", w)      # <i>−CO2</i>, <b>Ru(bpy)3Cl2</b>: the
        if mt.group(1) or mt.group(3):                                     # word inside its tags
            return mt.group(1) + (W(mt.group(2)) if mt.group(2) and "<" not in mt.group(2) else mt.group(2)) + mt.group(3)
        if "<" in w or ">" in w: return w
        pk = _PEEL.fullmatch(w)
        if pk and any(pk.group(1, 3, 4, 6)):                               # then H2O., CO2(g), 'H2O': the word inside
            return (pk.group(1) or "") + W(pk.group(2)) + "".join(g or "" for g in pk.group(3, 4, 5, 6))
        w = re.sub(r"(?<![A-Za-z])([ηκ])(\d)(?=-|$)", r"\1^{\2}", w)   # η6-benzene, κ2-: raised
        w = re.sub(r"(?<![A-Za-z])([μµ])(\d)(?=-)", r"\1_{\2}", w)     # μ3-O: lowered
        if _MARK.search(w):                                                # H3O^+: the plain parts typeset, markup kept;
            ps = re.split("(" + _MARK.pattern + ")", w)                    # a part after markup goes on the same word
            return "".join(p if not p or _MARK.fullmatch(p) else (W(p) if k == 0 or p[0] not in "-–" else p[0] + W(p[1:]))
                           for k, p in enumerate(ps))
        if re.search(r"[{}]", w): return w
        if len(w) > 1 and w[0] in (LPCH, "•"): return w[0] + W(w[1:])
        if len(w) > 1 and w[-1] in (LPCH, "•"): return W(w[:-1]) + w[-1]   # B:, R2CH• (the dot as typed)
        if len(w) > 1 and w[-1] in ("⊖", "⊕"): return W(w[:-1]) + "^{" + w[-1] + "}"   # H3O⊕: a charge, raised
        if len(w) > 2 and w[-2] == LPCH and w[-1] in "-−+": return W(w[:-1]) + "^{" + ("+" if w[-1] == "+" else "−") + "}"   # Nu:−
        mu = re.fullmatch(r"([A-Za-z0-9()\[\]]*[A-Za-z0-9)\]])([⁰¹²³⁴⁵⁶⁷⁸⁹]*[⁺⁻])", w)   # NMe3⁺, N3⁻: unicode charge signs
        if mu:
            f = _formula_markup(mu.group(1) + "".join(SUPCH[c] for c in mu.group(2)))
            if f is not None: return f
        mx = re.match(r"^(\d+(?:\.\d+)?)[×x](?=[A-Z(\[])", w)     # 2×LDA, 2xMe3SiCl: a multiple of a reagent
        if mx: return mx.group(1) + "×" + word(re.match(r".*", w[mx.end():]))
        mc = re.match(r"\d+(?=[A-Z(\[])", w)      # 2H2O, CeCl3·7H2O: a coefficient (1O2, 13CO2: as typed, not counts)
        if mc and 1 < int(mc.group(0)) <= (99 if re.match(r"H(?![a-z])", w[mc.end():]) else 10) and (f := _formula_markup(w[mc.end():])):
            return mc.group(0) + f
        sg = re.match(r"^([-−+])(?=\d*[A-Z])", w)                 # -H2O, +H2O, -2H2O: a species lost or gained
        cat = re.search(r"(?<![A-Za-z])([A-Z][a-z]?|[A-Za-z0-9]*NH?\d?)(?:\d?\+|⁺|\^\{\d?\+\})\s+$", m.string[:m.start()])
        if sg and sg.group(1) in "-−" and cat and (cat.group(1) in METALS_T or re.search(r"NH?\d?$", cat.group(1))):
            return "^{−}" + word(re.match(r".*", w[1:]))          # Na+ −OEt, Bu4N+ −F, Et3NH+ −OAc, NH4+ −OAc: the anion's charge
        if sg: return ("−" if sg.group(1) in "-−" else "+") + word(re.match(r".*", w[1:]))
        if w[:1] in "([" and re.fullmatch(r"(?:Hal|[A-Z][a-z]?)\d+'?", w[1:]): return w[0] + W(w[1:])   # (X2 = Cl), (R2 = Me)
        if re.fullmatch(r"E[12]'?", w): return w                  # E1 and E2 eliminations
        if numx and re.fullmatch(r"(?:X|Hal)\d+'?", w): return re.sub(r"\d+", r"^{\g<0>}", w)   # X1 = Cl, X2 = Br
        w = _SN.sub(lambda q: "S_{" + q.group(1) + "}" + q.group(2), w)
        w = re.sub(r"(S_\{(?:N|E|RN)\}(?:1|2|i))'", "\\1′", w)  # SN2', SN1': a prime, as R′
        w = re.sub(r"^Ad([EN])([23])$", r"Ad_{\1}\2", w)           # AdE2, AdN2: as S_N2 (not adamantyl's E2)
        if "_{" in w: return w
        w = re.sub(r"^E1c([Bb])$", r"E1_{c\1}", w)
        if "_{" in w: return w
        w = re.sub(r"^p(K)(a|aH|b)('?)$", lambda q: "p<i>K</i>_{" + q.group(2) + "}" + ("′" if q.group(3) else ""), w)
        if "<" in w: return w
        w = re.sub(r"^(mol|cm|s|h|min|M|L|g|kg|K|nm|m)[-−](\d)$", lambda q: q.group(1) + "^{−" + q.group(2) + "}", w)
        if "^" in w: return w
        w = _DESCR.sub(lambda q: "(" + re.sub("(?:(?<!\\d)[ap]|[RSEZPM])+", r"<i>\g<0></i>", q.group(1)) + ")", w)   # (R)-, (1R,2S)-
        w = _NNLOC.sub(lambda q: re.sub("([NOSCP])", r"<i>\1</i>", q.group(0)), w)             # N,N-
        susp = w.endswith("-") and _suspended(m.group(0)[:-1], m.string[m.end():], m.string[:m.start()])   # C- vs O-: a suspended prefix
        e = "|$" if susp else ""
        w = re.sub(r"^(?:(cis|trans|syn|anti|endo|exo|meso|rac|fac|mer|ortho|meta|para|ipso)-(?=[A-Za-z(0-9]%s)"
                   r"|([ompNOSCP])-(?=[A-Za-z(<]%s)|([tnsi])-(?=Bu|Pr|Am|Pent|Hex%s)"   # (p-N,N-); E-alkene, R-enantiomer
                   r"|([EZR]|[EZRS]/[EZRS])-(?=(?:alken|olefin|isomer|enol|enantiomer|epimer|diastereomer|configur|geometr|selectiv)%s))"
                   % (e, e, e, e), lambda q: "<i>" + (q.group(1) or q.group(2) or q.group(3) or q.group(4)) + "</i>-", w)
        w = _NAMEPRE.sub(r"<i>\1</i>-", w)   # n-hexane, tert-butyl
        if re.fullmatch(r"\(([A-Z]{2,}[A-Z0-9]*)\)(\d)[A-Z]{2,}", w): return re.sub(r"\)(\d)", r")_{\1}", w, 1)   # (DHQ)2PHAL: a
                                                                                     # ligand's count lowered
        if w.startswith("<i>") and re.match(r"<i>[NOSCP]</i>-[A-Z]", w): w = re.sub(r"^<i>([NOSCP])</i>", r"\1", w)   # C-H, N-H: bonds
        head = re.match(r"^((?:<i>[^<]*</i>-)?)(.*)$", w); pre, body = head.group(1), head.group(2)
        if susp and body: return pre + W(body[:-1]) + "-"           # Pd- and Ni-
        if f := _salt(body, m.string[m.end():]): return pre + f      # Me3S+I−, Ph3P+CH3 Br−: a salt
        if re.search(r"[A-Za-z0-9)\]][-−]$", body) and _formula_markup(body[:-1] + "−") is not None:
            return pre + _formula_markup(body[:-1] + "−")         # PF6-, BF4-: a trailing hyphen is a charge
        f = _formula_markup(body) if "-" in body else None          # NaOt-Bu, P(o-tolyl)3: a formula holding a
        if f is not None: return pre + f                             # hyphen, tried whole before splitting there
        parts = re.split(r"([-–])", body); out = []
        for k, p in enumerate(parts):
            if p in ("-", "–") or not p: out.append(p); continue
            if p in ("o", "m", "p") and 0 < k < len(parts) - 2 and parts[k + 2][:1].isupper():
                out.append("<i>" + p + "</i>"); continue             # C6H4-p-OMe: the prefix italic, as p-TsOH's
            if re.fullmatch(r"d\d+", p) and k > 1 and parts[k - 1] == "-" and parts[k - 2]:
                out.append("<i>d</i>_{" + p[1:] + "}"); continue     # DMSO-d6, toluene-d8: d italic, its count lowered
            f = _formula_markup(p)
            if f is None and "'" in p and any(k == "'" for k, _ in _formula_units(p) or ()): f = p.replace("'", "′")   # R', Ar'
            out.append(f if f is not None else p)
        return pre + "".join(out)
    return re.sub(r"(?<=[(\[])([omp])-(?=[A-Za-z]{2})", r"<i>\1</i>-", _WORD.sub(word, s))   # (p-cymene), (o-tolyl)

def _typo(s, F=None, minus=True, chem=False):
    """Typographic clean-up of text: unicode super/subscripts become ^{..}/_{..} runs (the house font lacks several of
    them, and runs keep them all alike), ℃ becomes °C, and a hyphen before a number (−78 °C) becomes a true minus.
    chem=True also applies the chemical typography of _chemtext (running text, not labels)."""
    s = s.replace("℃", "°C")
    if chem: s = _chemtext(re.sub(r"(?:(?<=^)|(?<=[\s(]))[–-](?=\d)", "−", s))
    def conv(tab, mark):
        def f(m):
            g = m.group(0)
            if F is not None and not F.missing(g): return g        # labels: only where the font cannot draw them
            return mark + "{" + "".join(tab[c] for c in g) + "}"
        return f
    s = re.sub("[" + "".join(SUPCH) + "]+", conv(SUPCH, "^"), s)
    s = re.sub("[" + "".join(SUBCH) + "]+", conv(SUBCH, "_"), s)
    if minus: s = re.sub(r"(?:(?<=^)|(?<=[\s(]))-(?=\d)", "−", s)
    return s

ABBR = sorted(("TBDMS TBDPS TIPS TBS TMS TES Fmoc Boc Cbz Troc Alloc Teoc PMP PMB DMB DMAP Base Hal Mes Tol Piv Ph "
               "Me Et Pr Bu Pent Hex Hept Oct Dec Bn Bz Ac Ar Het Ts Ms Tf Ns Nf Cy Py Nu LG PG FG DG EWG EDG THP MOM "
               "MEM SEM BOM DBS PNB POM LA LB Ad Np Tr Xyl dppf dppe dppp acac Cp Cp* IMes SIMes IPr SIPr "
               "MIDA DMTr DMT MMTr MMT DNB TDS").split(),
              key=len, reverse=True)
_ABBR_RE = "|".join(map(re.escape, ABBR))                  # (Cp*: its star is not a regex's)
ELEM2 = set(("He Li Be Ne Na Mg Al Si Cl Ca Sc Ti Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Zr Nb "
             "Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te Xe Cs Ba La Ce Nd Sm Eu Gd Yb Lu Hf Ta Re Os Ir Pt Au "
             "Hg Tl Pb Bi Po At Rn Th").split())
PREFIX = ("tert", "sec", "iso", "t", "i", "n", "s", "c")
ALKYL = ("Bu", "Pr", "Am", "Pent", "Hex", "Hept", "Oct")
LOWER_UNITS = ("pin", "cat", "dan", "neop", "mida", "dba", "cod", "nbd", "acac", "bpy", "phen", "py", "tmeda", "en")
_MARK = re.compile(r"[\^_](?:\{(?:[^{}]|\{[^{}]*\})*\}|[^{])")     # one ^{..} / _{..} (one level of nesting) or ^x / _x

def _alkyl_at(lbl, i):
    """The prefixed alkyl group starting at i (tBu, iPr, nBu, cHex, nC6H13; t-Bu, sec-Bu as ACS writes them, Bu-t, Pr-i
    as CAS does), or None: a prefix only before an alkyl."""
    for p in PREFIX:
        if lbl.startswith(p, i):
            k = i + len(p) + (lbl[i + len(p):i + len(p) + 1] == "-")
            for a in ALKYL:
                if lbl.startswith(a, k): return lbl[i:k] + a
            if lbl.startswith("C", k) and lbl[k + 1:k + 2].isdigit(): return lbl[i:k] + "C"
    m = re.match(r"(?:%s)-(?:%s)(?![a-z])" % ("|".join(ALKYL), "|".join(PREFIX)), lbl[i:])
    return m.group() if m else None

def _group(lbl, i):
    for a in ABBR:                                         # (not an acronym whose last capital starts a symbol: the
        if lbl.startswith(a, i) and not (len(a) > 1 and a[-1].isupper() and lbl[i + len(a):i + len(a) + 1].islower()):
            return a                                       # POM of POMe2, which is P, O, Me2)
    if lbl[i].isupper() and lbl[i:i + 2] in ELEM2:
        m = re.match(r"([NPBOS])([tinsc]-?(?:%s))(\d*)" % "|".join(ALKYL), lbl[i:])  # NiPr2, Pt-Bu3, OiPr: N(iPr)2, P(t-Bu)3
        if not (m and int(m.group(3) or 1) <= (3 if m.group(1) in "NPB" else 1)):   # and O-iPr, but SnBu3, SiPr3 and
            return lbl[i:i + 2]                                                      # NiCl2 are tin, silicon, nickel
    return lbl[i]

def _label_style(lbl):
    """A label wrapped whole in <b>..</b> and/or <i>..</i> (a bold [M]): (the label inside, italic, bold)."""
    it = bd = False
    while lbl:
        m = re.fullmatch(r"<([bi])>(.*)</\1>", lbl)
        if not m or f"</{m.group(1)}>" in m.group(2): break
        it, bd, lbl = it or m.group(1) == "i", bd or m.group(1) == "b", m.group(2)
    return lbl, it, bd

def _ucore(u):
    """A label unit without its markup, count, primes and oxidation state: Pd^{II} -> Pd, Pd(0) -> Pd, ^{13}C -> C, L_n -> L,
    Ln -> L, Me2 -> Me."""
    u = re.sub(r"(?<=[A-Za-z])\((?:0|I{1,3}|IV|VI{0,3}|V)\)$", "", _MARK.sub("", u))   # (Pd(0), Ni(II): the metal)
    return re.sub(r"(?<=[L)\]])n$", "", re.sub(r"[\d']+$", "", u))

WHOLE = {"C6H5", "C6F5"}                                    # formula labels read as one block either way (never H5C6)
def label_units(lbl): return list(_label_units(lbl if lbl.isascii() else _plain_label(lbl)))   # (CO₂Me as CO2Me)
@functools.lru_cache(maxsize=4096)
def _label_units(lbl):
    """'CO2Me' -> ['C','O2','Me'] (the first unit is the atom the bonds attach to). A unit is an element, an
    abbreviation (OTBS -> O, TBS; PG, FG, EWG are one word), a prefixed alkyl (tBu), a bracketed group ((OMe)2, [M]),
    or a lowercase word: its own unit after an element (Bpin, B2pin2), else part of the word before it (Nuc, Phth).
    Counts and primes stay with their unit (Me2, R'), as does markup after it (Pd^{II}, L_n); a mass number goes with
    the element after it (^{13}C, 13CH3, H2^{18}O); a count n after L or a bracket is a count (Ln, (CH2)n). A
    whole-label <b>/<i> is set aside."""
    lbl = _label_style(lbl)[0]
    if lbl in WHOLE or lbl in ACRONYMS or "<" in lbl or lbl.startswith("\\"): return (lbl,)
    if re.match(r"(?:\d+(?:,\d+)*|[omp])-[A-Z(]", lbl): return (lbl,)   # a name with its locants (2-Py, 4-MeOC6H4,
                                                                      # 3,5-(CF3)2C6H3): one block, as typed either way
    fa = re.fullmatch(r"(?:(?:n|i|s|t|sec|tert|iso)-?)?C(\d+)([HF])(\d+)", lbl)   # C6H13, n-C6H13, C6F13: an alkyl formula reads as written
    if fa and int(fa.group(1)) >= 2 and int(fa.group(3)) == 2 * int(fa.group(1)) + 1: return (lbl,)   # (CH3 flips: H3C)
    units, i, n, pre = [], 0, len(lbl), ""
    while i < n:
        mk = _MARK.match(lbl, i)
        if mk:                                             # markup belongs to the unit before it (an isotope's to the next:
            iso = re.fullmatch(r"\^\{?\d+\}?", mk.group(0)) and mk.end() < n and _group(lbl, mk.end()) in ELEMENTS
            if units and not (iso and _ucore(units[-1]) not in METALS_T | set(TEXT_GENERIC)): units[-1] += mk.group(0)
            else: pre += mk.group(0)                       # H2^{18}O; but Pd^{0}L2, R^{1}O number the unit before)
            i = mk.end() + (len(re.match("'*", lbl[mk.end():]).group()) if units else 0)   # (R^{1}': its prime too)
            if units: units[-1] += lbl[mk.end():i]
            continue
        iso = None if units else re.match(r"\d+", lbl[i:])
        if iso and i + iso.end() < n and _mass_ok(int(iso.group(0)), _group(lbl, i + iso.end())):   # 13CH3, 2H, 18OH: a mass number
            pre += "^{" + iso.group(0) + "}"; i += iso.end(); continue
        c = lbl[i]
        if c in "([":
            d, j = 0, i
            while j < n:
                d += (lbl[j] == c) - (lbl[j] == {"(": ")", "[": "]"}[c])
                if d == 0: break
                j += 1
            u = lbl[i:j + 1]
        else:
            u = _alkyl_at(lbl, i)
            if u is None and c.islower():                  # a lowercase word: Bpin, Nuc, cat; or the n of Ln
                j = i + 1
                while j < n and lbl[j].islower() and _alkyl_at(lbl, j) is None: j += 1
                run, prev = lbl[i:j], (units[-1] if units else None)
                if prev is not None and not _MARK.search(prev):
                    core = _ucore(prev)
                    if (run == "n" and (core == "L" or prev[-1:] in ")]")) or \
                            not (run in LOWER_UNITS and (core in ELEM2 or core in ELEMENTS)):
                        units[-1] = prev + run; i = j          # Ln, (CH2)n; Nuc, Phth: one word; Bpin, Bcat: their own unit
                        m = re.match(r"\d+'*|'+", lbl[i:])
                        if m: units[-1] += m.group(0); i += len(m.group(0))
                        continue
                u = run
            u = u or _group(lbl, i)
        i += len(u)
        if u == "C" and units and units[-1][:1] == "(" and re.match(r"H\d$", lbl[i:]):   # (CH2)11CH3: its CH3 end is
            u += lbl[i:]; i = n                                                              # one unit
        m = re.match(r"\d+'*|'+\d*", lbl[i:])             # (R'2: the count of R')
        if m: u += m.group(0); i += len(m.group(0))
        elif u in METALS_T:                                # PdII, NiIII, TiIV: an oxidation state (one I or V is an
            m = re.match(r"(?:VIII|VII|VI|IV|III|II)(?![a-z])", lbl[i:])   # element: CuI, AgI)
            if m: u += "^{" + m.group(0) + "}"; i += len(m.group(0))
        units.append(pre + u); pre = ""
    if pre: units.append(pre)
    if any(_ucore(u) in ("G", "J", "Q") for u in units): return (lbl,)  # not a formula: an acronym, read as one word
    return tuple(units)

VALENCE = {"O": 2, "S": 2, "Se": 2, "Te": 2, "N": 3, "P": 3, "As": 3, "Sb": 3, "B": 3, "Al": 3, "Ga": 3,
           "C": 4, "Si": 4, "Ge": 4, "Sn": 4, "Pb": 4}
def r_ident(units, k, bonds=1, onium=False):
    """True if the digits of R-group unit k (R1, Ar2) in a condensed label number the group (OR¹, CO₂R², NR¹R², CH₂Ar¹)
    rather than count it (NR₂, SiR₃, PAr₃, CR₃): a count needs that many free bonds on the atom the group hangs from.
    bonds: bond orders at the label's atom (0 for a lone species). onium: the atom is a cation or bonded to a metal, so
    N, P, O or S there has one bond more (NR₃⁺, Ar₃P→M)."""
    m = re.fullmatch(r"(R|Ar)(\d+|\^\{\d+\})'*", units[k])  # (OR1', NR1'R2: a prime does not make a count)
    if not m or k == 0: return False                       # a lone R1, X1, Ar2: unit_runs(first=True) decides
    if m.group(2)[0] == "^": return True                   # R^{1}, R¹: set as a number
    n = int(m.group(2))
    if n <= 1: return True                                 # nobody counts one group
    if sum(bool(re.fullmatch(r"(?:R|Ar)\d*'*", u)) for u in units) > 1: return True     # NR1R2: two different groups
    used, j = 0, k - 1
    while j > 0:
        h = re.fullmatch(r"([A-Z][a-z]?)(\d*)", units[j])
        if h and h.group(1) != "H" and h.group(1) in VALENCE: break
        c = re.search(r"(\d+)'*$", units[j]); used += int(c.group(1)) if c else 1      # H2, Me2, (OMe): bonds taken
        j -= 1
    host = re.match(r"[A-Z][a-z]?", units[j]); el = host.group(0) if host else ""
    if el not in VALENCE: return False                     # a metal or a group: a count (PdL2, Ph3)
    used += bonds if j == 0 else 1                         # the bonds into the host: the skeleton's, or the chain's
    free = VALENCE[el] - used + (1 if (onium and j == 0 and el in ("N", "P", "As", "Sb", "O", "S", "Se")) else 0)
    return n > free

def unit_runs(u, first=True, ident=False):
    """Runs of one label unit. Digits are subscripts (counts) except: the number of a lone R-group label (R1, X2, Ar1),
    an R-group number inside a condensed label (ident=True, see r_ident), and an oxidation state of zero (Pd0, Ni0):
    those are superscripts. The n of Ln or (CH2)n is a count too; markup in the unit (Pd^{II}, L_n) is set as written."""
    runs, prev, i = [], "", 0; loc = (re.match(r"\d+(?:,\d+)+-", u) or re.match("", u)).end()
    for seg in _MARK.split(u) if not _MARK.search(u) else re.split("(" + _MARK.pattern + ")", u):
        if not seg: continue
        if seg[0] in "^_" and _MARK.fullmatch(seg): runs += parse_rich(seg); prev = seg; i += 1; continue
        for mt in re.finditer(r"\(\d+\)|\[\d+\]|\d+|L(?=n(?![a-z]))|(?<=[L)\]])n(?![a-z])|[A-Z](?=[tinsc](?:%s)(?![a-z]))|[A-Z][a-z]*|[a-z]+|."
                              % "|".join(ALKYL), seg):   # Pd(0) as typed; (OiPr)4: O, then the italic i
            tok = mt.group()
            if tok.isdigit() and prev == "·": runs.append((tok, 1.0, 0.0, False, False)); prev = tok; i += 1; continue   # CeCl3·7H2O:
                                                           # a hydrate's figure is a coefficient, on the line
            if tok == "d" and seg[mt.start() - 1:mt.start()] == "-" and re.match(r"\d", seg[mt.end():]):   # DMSO-d6: the
                runs.append((tok, 1.0, 0.0, True, False)); prev = tok; i += 1; continue                   # deuterium d italic
            if tok.isdigit() and (i == 0 or mt.end() <= loc): runs.append((tok, 1.0, 0.0, False, False))   # nothing before
                                                           # it to count (2-Py), or a locant (3,5-(CF3)2C6H3)
            elif tok.isdigit():
                sup = (i == 1 and (ident or (first and prev in ("R", "X", "Z", "Ar", "L", "E")))) or (tok == "0" and prev[:1].isalpha())
                runs.append((tok, SUBF, SUPY if sup else -0.25, False, False))
            elif tok == "n" and prev[-1:] in ("L", ")", "]"): runs.append((tok, SUBF, -0.25, False, False))   # Lₙ
            elif tok in PREFIX and "-" in (seg[mt.end():mt.end() + 1], seg[mt.start() - 1:mt.start()]):   # t-Bu, Bu-t
                runs.append((tok, 1.0, 0.0, True, False))
            elif tok in PREFIX: runs.append((tok, SUBF, SUPY, True, False))
            else: runs.append(("′" if tok == "'" else tok, 1.0, 0.0, False, False))   # Ar′: a prime, not an apostrophe
            prev = tok; i += 1
    return runs


HETMET = set("O N S P Se Te Si Ge Sn B As Sb Bi Mg Li Na K Cs Be Ca Zn Cd Hg Cu Ag Au Al Ga In Tl Ti Zr Pb".split())
METALS2 = set("Mg Li Na K Cs Be Ca Zn Cd Hg Cu Ag Au Al Ga In Tl Ti Zr Pb Sn B Si".split())
METALS = set("Li Na K Cs Mg Ca B Al Ga In Sc Ti Zr Hf V Nb Ta Cr Mo W Mn Re Fe Ru Os Co Rh Ir Ni Pd Pt Cu Ag Au Zn Cd Hg "
             "Sn Pb Bi La Ce Sm Yb M".split())         # acceptors a lone pair can be dative to (Et₃N→BH₃, Ar₃P→Pd)
def anchor_first(lbl):
    """A label typed the way it reads with its bond coming from the right (HO, H2N, H3C, MeO, EtO, AcO, TsO, Me2N,
    BocHN, BrMg, F3C ...) rewritten anchor-first (OH, NH2, CH3, OMe, OEt, OAc, OTs, NMe2, NHBoc, MgBr, CF3), so bonds,
    charges and lone pairs attach to the bonded atom. Returns (label, was_reversed). Rich labels are left alone."""
    if not lbl or re.search(r"[<]|\^(?!\{\d+\}[A-Z])", lbl): return lbl, False
    plain = re.sub(r"_\{?(\d+)\}?", r"\1", lbl) if re.fullmatch(r"(?:[A-Za-z()']+(?:_\{?\d+\}?)?)+", lbl) else lbl
    if "_" in plain: return lbl, False
    m = re.fullmatch(r"([HDT])(\d*)([A-Z][a-z]?)", plain)
    if m and (m.group(3) in HETMET or m.group(3) in ("C", "F", "Cl", "Br", "I", "X", "Y", "Z", "Nu", "A", "E")) and \
            (m.group(1) == "H" or m.group(3) in ("C", "N", "O", "S")):
        return m.group(3) + m.group(1) + m.group(2), True   # (HY, HX, HNu: the generic H-Y bonds through Y; D3C, DO: CD3, OD)
    m = re.fullmatch(r"([HF])(\d+)C(\d+)", plain)                # H5C2, F5C2: C2H5, C2F5 (an ethyl, a perfluoroethyl)
    if m and int(m.group(2)) == 2 * int(m.group(3)) + 1: return "C" + m.group(3) + m.group(1) + m.group(2), True
    mi = re.findall(r"\^\{(\d+)\}([A-Z][a-z]?)", lbl); bare = re.sub(r"\^\{\d+\}(?=[A-Z])", "", lbl)
    if mi and not re.search(r"[\^<]", bare):                       # mass numbers (N^{13}C, O2^{15}N): the label reversed
        out, rev = anchor_first(bare)                               # without them, each put back on its element
        for n, el in mi:
            hit = list(re.finditer(el + "(?![a-z])", out))
            if not rev or len(hit) != 1: return lbl, False
            out = out[:hit[0].start()] + "^{" + n + "}" + out[hit[0].start():]
        return out, rev
    m = re.fullmatch(r"(F|Cl|Br|I)(\d+)(C|Si)", plain)
    if m: return m.group(3) + m.group(1) + m.group(2), True
    m = re.fullmatch(r"(F|Cl|Br|I)([A-Z][a-z]?)", plain)
    if m and m.group(2) in METALS2: return m.group(2) + m.group(1), True
    m = re.fullmatch(r"((?:tert|sec|iso|t|i|n|s|c)?(?:%s|R)'*)(\d*)(H\d*)?([A-Z][a-z]?)" % _ABBR_RE, plain)
    if m and m.group(4) in HETMET: return m.group(4) + (m.group(3) or "") + m.group(1) + m.group(2), True
    grp = r"((?:tert|sec|iso|t|i|n|s|c)?(?:%s|R|H)'*)" % _ABBR_RE
    m = re.fullmatch(grp + r"(\d*)O2C", plain)                       # EtO2C, MeO2C, tBuO2C, HO2C -> CO2Et, CO2Me, CO2H
    if m: return "CO2" + m.group(1) + m.group(2), True
    m = re.fullmatch(grp + r"(\d*)C(H\d*)?", plain)                  # R2CH, Me2CH, Ph3C, PhCH2, R2C -> CHR2, CHMe2, CPh3, CH2Ph, CR2
    if m and m.group(1) != "H": return "C" + (m.group(3) or "") + m.group(1) + m.group(2), True
    m = re.fullmatch(r"(?:HO(H\d*)C|HOC(H\d*))", plain)              # HOH2C, HOCH2 -> CH2OH
    if m: return "C" + (m.group(1) or m.group(2)) + "OH", True
    m = re.fullmatch(r"(Li|Na|K|Rb|Cs)(?:(O|S)|O(2C|3S))", plain)     # NaO, KS, NaO2C, NaO3S -> ONa, SK, CO2Na, SO3Na
    if m: return (m.group(2) + m.group(1)) if m.group(2) else m.group(3)[::-1].replace("2", "O2").replace("3", "O3") + m.group(1), True
    m = re.fullmatch(r"((?:%s|R)'*)(\d*)SO2" % _ABBR_RE, plain)   # PhSO2, MeSO2 -> SO2Ph, SO2Me
    if m: return "SO2" + m.group(1) + m.group(2), True
    REV = {"O2N": "NO2", "NC": "CN", "OHC": "CHO", "HOOC": "COOH", "H3CO": "OCH3", "H3CS": "SCH3", "F3CO": "OCF3",
           "(HO)2B": "B(OH)2", "pinB": "Bpin", "H3CN": "NCH3", "PhthN": "NPhth", "CF3CH2O": "OCH2CF3",    # (Phth: two bonds to its N)
           "H2C=CH": "CH=CH2", "CH2=CH": "CH=CH2", "HC≡C": "C≡CH", "H2C=CHCH2": "CH2CH=CH2",   # (vinyl, ethynyl, allyl)
           "H2C=HC": "CH=CH2", "O=C=N": "N=C=O", "S=C=N": "N=C=S", "O=N": "N=O", "ON": "NO", "O2NO": "ONO2", "KF3B": "BF3K"}
    if plain in REV: return REV[plain], True
    return lbl, False

def _formula_only(lbl):
    """True for a formula of element symbols and counts after its anchor (PF6, BF4, HSO4, NO3): read only as typed."""
    u = label_units(lbl)
    return len(u) > 1 and all((lambda c: c in ELEMENTS and c not in ABBR and c != "H")(_ucore(x)) for x in u[1:])

def _sub_unit(u):
    """A label unit that can stand before the atom it hangs from: H, a halide (Br of BrPd, Cl2 of Cl2B), an alkyl, aryl
    or acyl group (Me2, tBu, Ph, Ac, R1, Ar'), a ligand (L, Ln, L_2, Cp*) or a bracketed group ((PPh3)4, (Ph))."""
    c = _ucore(u)
    return u[:1] in "([" or c in ("H", "L", "X", "R", "M", "F", "Cl", "Br", "I") or c in ABBR or \
        bool(_alkyl_at(c, 0) == c)

def _anchor(lbl):
    """How a label is stored and read: (label stored anchor-first, typed reading leftwards, pivot). Besides the
    reversals of anchor_first (HO, MeO, Et3N, F3C ...): a metal written after its ligands (L2Pd, LnNi^{II}, (PPh3)4Pd^0,
    L2(Ph)Pd^{II}, LnM) is anchored on the metal and reads that way leftwards; a heteroatom or metal written between
    groups (EtOH, MeNH2, iPr2NEt, PhSH, L2Pd(Br)Ph, LnPdX) is anchored where it stands, its left part stored last:
    pivot is the number of units drawn to the anchor's left, in the order typed."""
    ml = re.fullmatch(r"\^\{(\d*[+\-−])\}([A-Z][^\^<\\]*)", lbl or "")   # a sign typed first (−O2C, +H3N, 2−O3PO, −O): a
    if ml:                                                           # left-hand ion read leftwards, its sign kept last
        mo = re.fullmatch(r"O(\d*)(C|S|P)(O?)", ml.group(2))         # (the O's of CO2, SO3, OPO3 typed before their atom)
        lab, rev = (mo.group(3) + mo.group(2) + "O" + mo.group(1), True) if mo else _anchor(ml.group(2))[:2]
        if rev or len(label_units(lab)) == 1: return lab + "^{" + ml.group(1) + "}", True, 0
    mq = re.fullmatch(r"([^\^<\\]+)(\^\{\d*[+\-−]\})", lbl or "")    # a sign typed at the end (Ph3P+, Me3N+): the
    if mq:                                                           # label anchored without it, the sign kept last
        lab, rev, piv = _anchor(mq.group(1))
        if rev: return lab + mq.group(2), rev, piv
    lab, rev = anchor_first(lbl)
    if rev or not lbl or "<" in lbl or lbl.startswith("\\"): return lab, rev, 0
    units = label_units(lbl)
    if len(units) < 2 or re.fullmatch(r"\(C[HDF]2\)[\dn]*", re.sub(r"[_{}]", "", units[0])): return lbl, False, 0   # ((CH2)3OH, (CH2)_3OH:
    cores = [_ucore(u) for u in units]                                                        # a chain, bonded at its first CH2)
    k = next((i for i, c in enumerate(cores) if i and (c in METALS_T or c == "M")), None)
    if k and {"F", "Cl", "Br", "I", "X"} & set(cores[:k]) and not all(re.fullmatch(r"H\d*", u) or _sub_unit(u) for u in units[k + 1:]):
        k = None                                           # (BrMgO, IZnCH2: a chain, bonded at its far end)
    if k is None:
        k = next((i for i, c in enumerate(cores) if i and c in ("O", "N", "S", "P")), None)
        if k is None or k == len(units) - 1 or not all(re.fullmatch(r"[HDT]\d*", u) or _sub_unit(u) for u in units[k + 1:]):
            k = None                                       # (MeOCH2: the CH2 holds the bond, not the O)
    ox = k is not None and cores[k] in ("P", "S") and all(c in ("O", "(O)") for c in cores[k + 1:])   # (Ph2P(O): its oxo,
    if k is None or not all(_sub_unit(u) for u in units[:k]) or ox and _leftwards(units):          # not a group)
        lf = _leftwards(units)                             # typed leftwards (R1R2N, MeOCH2), else anchored as typed
        return (lf, True, 0) if lf else (lbl, False, 0)
    if k == len(units) - 1: return units[k] + "".join(reversed(units[:k])), True, 0
    return units[k] + "".join(units[k + 1:]) + "".join(units[:k]), False, k

SIDED = {"NC"} | {"H" + g for g in ("A", "X", "Y", "Z", "E", "B", "Nu")}   # read from the bond outwards (Atom._nc_iso)


# text typography helpers for _chemtext and Fonts
LOOKALIKE = str.maketrans("\u2206\u00b5\u2126", "\u0394\u03bc\u03a9")   # ∆ µ Ω as keyboards type them: the Greek Δ μ Ω
_SUSP = re.compile(r"(?:\s*,\s*\S+?-)*,?\s+(?:and/or|and|or|nor|to|vs\.?|versus)\s+(\S*?)-(?:[A-Za-z(]|(\s+)[a-z])")   # what
                                                       # follows a suspended hyphen: C- vs O-alkylation, N-, O- and S- (not F-, N-alkyl)
_SUSPL = re.compile(r"(?:^|\s)(\S+?)-,?\s+(?:and/or|and|or|nor|to|vs\.?|versus)\s+$")   # what comes before the last one
def _suspended(p, rest, before=""):
    """p- before rest is a suspended prefix if the word after the conjunction has a prefix of the same kind: locant or
    descriptor letters (C- vs O-alkylation, N- and N,O-, E- or Z-), a word (cis-, o-), a bracketed descriptor ((R)-)
    or a formula (Pd- and Ni-, Boc- and Cbz-, F- and Cl-). So EtO- vs t-BuO-, F- or n-BuLi, I- and N-iodosuccinimide
    and Br- or N-bromosuccinimide keep their charges. Both conjuncts may stand before a separate noun (C- vs O- attack,
    cis- or trans- isomer), for letters, words and descriptors only (F- or Cl- ions keep their charges)."""
    kind = lambda x: ("c" if re.fullmatch("[BCENOPRSZ]['′]*(?:,[BCENOPRSZ]['′]*)*", x) else "w" if re.fullmatch("[a-z]+", x)
                      else "d" if x[:1] == "(" else "f" if _formula_units(x) else None)
    q = _SUSP.match(rest)
    if q: return kind(p) is not None and kind(p) == kind(q.group(1)) and not (q.group(2) and kind(p) == "f")
    q = _SUSPL.search(before)
    return bool(q and re.match(r"\s+[a-z]", rest)) and kind(p) in ("c", "w", "d") and kind(p) == kind(q.group(1))
def _salt(body, rest):
    """A salt written with the cation's inner charge, as markup: Me3S+I− in one word, or Ph3P+CH3 when its anion is the
    next word (Ph3P+CH3 Br−); None otherwise (a lone Ph3P+CH3 may be a sum)."""
    ms = re.fullmatch(r"([^+]+\+)([A-Z][^+]*?)([-−]?)", body)
    if not ms or not (ms.group(3) or re.match(r"\s+[A-Z][A-Za-z0-9]*[-−⁻](?![^\s.,;!?)])", rest)): return None
    y = ms.group(2) + ("−" if ms.group(3) else "")
    a, b = _formula_markup(ms.group(1)), _formula_markup(y) or (y if _formula_units(y) else None)   # (Ph3P+Me: as typed)
    return a + b if a and b else None
_PEEL = re.compile(r"(['‘“\"])?(.+?)(\((?:s|l|g|aq)\))?([.!?]*)((?(1)['’”\"]))([.!?]*)")   # a word in quotes, before
                                                       # sentence punctuation or a state symbol: 'H2O', then H2O., CO2(g)
_DESCR = re.compile(r"\((%s(?:[,/]%s)*|[PM](?=\)-))\)" % (_DI, _DI))   # (R)-, (R,R)-, (1R,2S)-, (4aR,8aS)-, (RS)-, (E/Z)-,
                                                       # (aR)-, (Rp)-, and helicity (P)-, (M)- before a hyphen
_NNLOC = re.compile(r"(?<![A-Za-z0-9])[NOSCP]['′]*(?:,[NOSCP]['′]*)+(?=-[A-Za-z(])")   # N,N-, N,N′-, 4-N,N- (locants)
_NAMEPRE = re.compile(r"(?<![A-Za-z])(tert|sec|[tnsi])-(?=but|prop|pent|hex|hept|oct|non|dec|dodec|amyl)")   # n-butyl


__all__ = [n for n in list(globals()) if not n.startswith("__")]   # every name, for the other parts
