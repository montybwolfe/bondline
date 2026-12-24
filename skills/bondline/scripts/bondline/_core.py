"""bondline engine core: geometry primitives, Style (with the HETERO atom colours, and TOUCH, the contact distance
check() and the layouts share) and the scene item classes (Item, Text, RArrow, Group, Pointer, Curly)."""
# Part of the bondline engine (see __init__.py): every module sees the names of _core ... _chem, Scene and its
# mixins at call time (_share()), as in a single module; other top-level names of a Scene-mixin module are its own.
import math, re, os, copy as _copy, itertools, warnings, functools
_FIGURE_DIRS = set()   # folders a PNG was saved into by this process (sdf(): the 3D model comes after the figure)
import numpy as np
import matplotlib
from matplotlib.figure import Figure as _Figure   # no pyplot: the caller's backend and rcParams stay as they were
from matplotlib.patches import PathPatch, Polygon, Circle
from matplotlib.path import Path as _MPath
from matplotlib.transforms import Bbox as _Bbox
from matplotlib.textpath import TextPath, text_to_path
from matplotlib.font_manager import FontProperties, findfont


_RC = {"lines.scale_dashes": False, "svg.hashsalt": "bondline"}   # set around each render (save, save_pdf) only

# ------------------------------------------------------------------ geometry
def unit(v):
    n = math.hypot(v[0], v[1]); return v / n if n > 1e-12 else np.zeros(2)
def dirv(deg):
    r = math.radians(deg); return np.array([math.cos(r), math.sin(r)])
def ang(v): return math.degrees(math.atan2(v[1], v[0]))
def rotv(v, deg):
    r = math.radians(deg); c, s = math.cos(r), math.sin(r)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])
def perp(v): return np.array([-v[1], v[0]])
def cross(a, b): return a[0] * b[1] - a[1] * b[0]
def adiff(a, b): return (a - b + 180.0) % 360.0 - 180.0
def norm(v): return math.hypot(v[0], v[1])
def box_dist(p, b):
    dx = max(b[0] - p[0], 0.0, p[0] - b[2]); dy = max(b[1] - p[1], 0.0, p[1] - b[3])
    return math.hypot(dx, dy)
def box_gap(a, b):
    """White between two boxes (negative when they overlap)."""
    dx = max(b[0] - a[2], a[0] - b[2]); dy = max(b[1] - a[3], a[1] - b[3])
    return max(dx, dy) if dx < 0 and dy < 0 else math.hypot(max(dx, 0.0), max(dy, 0.0))
def seg_box_gap(p, q, b):
    """Distance from segment pq to box b (0 when the segment enters the box)."""
    p, q = np.asarray(p, float), np.asarray(q, float)
    t0, t1, d = 0.0, 1.0, q - p                                  # clip the segment to the box (Liang-Barsky)
    for k, lo, hi in ((0, b[0], b[2]), (1, b[1], b[3])):
        if abs(d[k]) < 1e-12:
            if p[k] < lo or p[k] > hi: t0, t1 = 1.0, 0.0
            continue
        a0, a1 = (lo - p[k]) / d[k], (hi - p[k]) / d[k]
        t0, t1 = max(t0, min(a0, a1)), min(t1, max(a0, a1))
    if t0 <= t1: return 0.0
    C = np.array([[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]]])
    return min(box_dist(p, b), box_dist(q, b), float(_segs_dist(C, np.array([[*p, *q]])).min()))
def _mix(col, t):
    """A tint of col: t of the colour on white (the fill of a shaded lobe drawn in a colour)."""
    from matplotlib.colors import to_rgb
    return "#%02X%02X%02X" % tuple(round(255 * (1 - t + t * c)) for c in to_rgb(col))
def arc(p0, p1, bend, n=48):
    """Points of a circular arc from p0 to p1 that turns through bend degrees (bulging to the left of p0->p1 for
    bend > 0, as a cubic through the same tangents would): even curvature, no kink in the middle."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float); th = math.radians(bend)
    if abs(th) < 1e-6: return np.array([p0 + (p1 - p0) * t for t in np.linspace(0, 1, n)])
    c = p1 - p0; L = norm(c); u = c / L; v = perp(u)
    R = L / (2 * math.sin(abs(th) / 2)); C = (p0 + p1) / 2 - v * math.copysign((L / 2) / math.tan(abs(th) / 2), th)
    a0 = math.atan2(*(p0 - C)[::-1]); sw = -th                   # the tangent turns clockwise for a left bulge
    return np.array([C + R * np.array([math.cos(a0 + sw * t), math.sin(a0 + sw * t)]) for t in np.linspace(0, 1, n)])
def bezier(P, n=64):
    t = np.linspace(0, 1, n)[:, None]
    return (1-t)**3*P[0] + 3*(1-t)**2*t*P[1] + 3*(1-t)*t*t*P[2] + t**3*P[3]
def _segs_dist(pts, S):           # pts (n,2), S (m,4) -> (n,m) distances (component-wise: same arithmetic, half the time)
    ax, ay, bx, by = S[:, 0], S[:, 1], S[:, 2], S[:, 3]; px, py = pts[:, 0:1], pts[:, 1:2]
    dx, dy = bx - ax, by - ay; L2 = np.maximum(dx * dx + dy * dy, 1e-12)
    t = np.clip(((px - ax) * dx + (py - ay) * dy) / L2, 0, 1)
    return np.hypot(ax + t * dx - px, ay + t * dy - py)
def _polys_dist(Q, E, starts):
    """Distances (n, k) from points Q to k convex CCW polygons given as one edge list E (rows x0 y0 x1 y1, grouped
    by polygon; `starts` = first edge of each polygon). 0 inside."""
    if not len(starts): return np.zeros((len(Q), 0))
    D = _segs_dist(Q, E)
    cr = (E[None, :, 2] - E[None, :, 0]) * (Q[:, None, 1] - E[None, :, 1]) - (E[None, :, 3] - E[None, :, 1]) * (Q[:, None, 0] - E[None, :, 0])
    out = np.minimum.reduceat(D, starts, axis=1)
    out[np.add.reduceat((cr < 0).astype(np.int32), starts, axis=1) == 0] = 0.0
    return out
def _seg_x(p, q, r, s):           # proper intersection of segments pq and rs
    d = cross(q - p, s - r)
    if abs(d) < 1e-9: return False
    t = cross(r - p, s - r) / d; u = cross(r - p, q - p) / d
    return 0.02 < t < 0.98 and 0.02 < u < 0.98

def _hull(P):
    P = sorted(set(map(tuple, np.round(P, 4))))
    if len(P) < 3: return np.array(P)
    def half(pts):
        h = []
        for p in pts:
            while len(h) >= 2 and cross(np.subtract(h[-1], h[-2]), np.subtract(p, h[-2])) <= 0: h.pop()
            h.append(p)
        return h
    lo, up = half(P), half(P[::-1]); return np.array(lo[:-1] + up[:-1])
def _thin(H, tol=0.008):
    """Drop hull vertices that lie within tol (em) of the line through their neighbours (curves keep ~16 points)."""
    H = np.asarray(H, float)
    while len(H) > 8:
        a, c = np.roll(H, 1, axis=0), np.roll(H, -1, axis=0); e = c - a
        dev = np.abs(e[:, 0] * (H[:, 1] - a[:, 1]) - e[:, 1] * (H[:, 0] - a[:, 0])) / np.maximum(np.hypot(*e.T), 1e-12)
        i = int(np.argmin(dev))
        if dev[i] >= tol: break
        H = np.delete(H, i, axis=0)
    return H
def _hull_dist(p, H):
    """Distance from p to a convex polygon (0 inside)."""
    e = np.roll(H, -1, axis=0) - H; w = p - H
    if (e[:, 0] * w[:, 1] - e[:, 1] * w[:, 0] >= 0).all(): return 0.0
    t = np.clip((w * e).sum(1) / np.maximum((e * e).sum(1), 1e-12), 0, 1)
    return float(np.hypot(*(H + t[:, None] * e - p).T).min())

# ------------------------------------------------------------------ style & fonts
class Style:
    """One Style per document. Every size derives from `bond` (pt per bond length)."""
    def __init__(self, bond=14.4, font=("Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"),
                 ink="#000000", arrow="#FF2600", hetero=False, charge="circle", preset="default", greek="serif",
                 chemtext=True, lone_pairs="full"):
        """hetero=True colours every heteroatom label by element (labels only, never bonds).
        lone_pairs="full": a neutral O or S whose lone pair a curly arrow uses shows both its pairs (an anion or a
        halogen shows the pair used); "used" draws only the pairs you add, to match a given picture.

        preset="default": ChemDraw's ACS 1996 geometry (14.4 pt bonds, 10 pt Arial, 120 deg) with 1.1 pt lines,
        the weight ChemDraw figures for slides and handouts usually use.
        preset="acs": the strict ACS 1996 sheet (0.6 pt lines) for journal-style output."""
        for o, v, ok in (("charge", charge, ("circle", "plain")), ("preset", preset, ("default", "acs")), ("greek", greek, ("serif", "sans")),
                         ("lone_pairs", lone_pairs, ("full", "used"))):
            if v not in ok: raise ValueError(f"Style({o}={v!r}): {' or '.join(map(repr, ok))}")
        if isinstance(font, str): font = (font,)               # one family, not read letter by letter
        self.bond = float(bond); k = self.bond / 14.4          # ACS 1996 geometry = 14.4 pt bonds
        self.font, self.ink, self.arrow, self.hetero, self.charge = font, ink, arrow, hetero, charge
        self.greek = greek                # "serif": Greek letters from a Times-style face (ChemDraw's Symbol look); "sans"
        self.chemtext = chemtext          # chemical typography in text: H2O -> H₂O, SN2 -> S_N2, pKa (see _chemtext)
        self.preset = preset; self.lone_pairs = lone_pairs
        self.lw = (0.6 if preset == "acs" else 1.1) * k     # bond line width (7.7 % of the bond by default)
        self.bold = 2.0 * k                                 # bold-bond bar
        self.size = 10.0 * k              # atom label size (Arial/Helvetica metrics)
        self.tsize = 10.0 * k             # conditions, captions, notes
        self.dbl = (0.18 if preset == "acs" else 0.19) * self.bond   # double-bond line spacing
        # wedges: envelope over the full bond, narrow end = line width, cut where a label begins
        self.wedge = (2.0 * k) if preset == "acs" else 0.27 * self.bond      # width at the far atom
        self.wedge_tip = self.lw
        self.hash_step = (2.5 * k) if preset == "acs" else 0.206 * self.bond # hash bar spacing
        self.hash_wide = (2.0 * k) if preset == "acs" else 0.30 * self.bond
        self.hash_tip = 0.4 * self.lw
        self.margin = 1.6 * k             # bond-to-label margin
        self.lp_r = 0.0825 * self.size    # lone-pair dot radius (dots 0.165 em)
        self.lp_sep = 0.377 * self.size   # dot centre spacing
        self.lp_gap = 0.15 * self.size    # clear space between the label and the dots
        self.chg_r = 0.33 * self.size     # circled charge radius: the ring is as tall as a capital letter, so it reads as
                                          # a mark on the atom rather than another letter (ChemDraw's own runs ~15 % larger)
        self.alw = self.lw                # curly-arrow line width (same weight as bonds)
        self.head_len = 10.0 * self.lw    # ChemDraw default arrowhead: HeadSize 1000 % of line width
        self.head_w = 2.5 * self.lw       # ArrowheadWidth 250 % (half-width)
        self.head_notch = 0.875           # ArrowheadCenterSize 875 / HeadSize 1000
        self.c_head_len = 0.40 * self.bond   # curly (electron-pushing) arrowhead: ChemDraw proportions (length 4 x half-width)
        self.c_head_w = 0.10 * self.bond     # half-width (full width 0.2 bond)
        self.tip_gap = 1.0 * k               # space between an arrow tip and the label it points at
        self.rxn = 2.6                    # reaction arrow length (BU)
        self.gap = 0.6                    # default item gap in rows (BU)

TOUCH = 0.55   # BU: two atoms not bonded (one a bond's bare end) closer than this read as touching (check(), layouts)
HETERO = {"O": "#D01C1C", "N": "#1F4FD1", "S": "#B8860B", "P": "#D96A00", "F": "#2E8B57",
          "Cl": "#2E8B57", "Br": "#8B3A1A", "I": "#6A1B9A", "B": "#B07800", "Si": "#6D6D6D"}


# ------------------------------------------------------------------ scene items
class Item:
    def move(self, dx, dy): self.x += dx; self.y += dy   # pt

class Text(Item):
    def __init__(self, s, x=0.0, y=0.0, size=None, ha="center", va="center", color=None):
        self.s, self.x, self.y, self.size, self.ha, self.va, self.color = s, x, y, size, ha, va, color

class RArrow(Item):
    """Reaction arrow. kind: '->', '<-', '<=>' (equilibrium), '<->' (resonance), '=>' and '<=' (retrosynthesis),
    '-/->' and '<-/-' (a crossed arrow: the reaction does not happen), '->>' (several steps: two short arrows, stacked
    and staggered, as Clayden draws them), '<=>>' and '<<=>' (an unequal equilibrium: the favoured half full length,
    the other half short). dashed=True draws the shaft dashed (a step that does not happen, or one only proposed).
    above/below hold text and/or reagent structures (Mol)."""
    KINDS = ("->", "<-", "<=>", "<->", "=>", "<=", "-/->", "<-/-", "->>", "<=>>", "<<=>")
    def __init__(self, above=None, below=None, kind="->", length=None, step=None, vertical=False, dashed=False, split=False):
        if kind not in self.KINDS: raise ValueError(f"arrow kind {kind!r}: use one of {', '.join(self.KINDS)}")
        self.above, self.below, self.kind, self.length, self.step = above, below, kind, length, step
        self.vertical, self.x, self.y, self.dashed, self.split = vertical, 0.0, 0.0, dashed, split
        self.branches = []; self._bmols = []         # curved arrows joining or leaving it (Scene.branch), their structures
        self._mols = [p for side in (above, below) for p in (side if isinstance(side, (list, tuple)) else [side])
                      if isinstance(p, Mol)]
        self._B = 14.4
    def move(self, dx, dy):
        self.x += dx; self.y += dy
        for m in self._mols + getattr(self, "_bmols", []): m.move(dx / self._B, dy / self._B)   # its structures travel with it

class Group:
    def __init__(self, *mols): self.mols = list(mols)

class Pointer:
    def __init__(self, targets, text, side, color, dashed, length, bend):
        self.targets, self.text, self.side, self.color, self.dashed, self.length, self.bend = targets, text, side, color, dashed, length, bend
    def mols(self):
        out = []
        for t in self.targets:
            for a in ((t.a, t.b) if isinstance(t, Mid) else t if isinstance(t, tuple) else (t,)):
                if a.mol not in out: out.append(a.mol)
        return out

class Curly:
    def __init__(self, src, dst, kind="full", side=None, bend=None, color=None, dashed=False):
        self.src, self.dst, self.kind, self.side, self.bend, self.color = src, dst, kind, side, bend, color
        self.dashed = dashed

# ------------------------------------------------------------------ scene

__all__ = [n for n in list(globals()) if not n.startswith("__")]   # every name, for the other parts
