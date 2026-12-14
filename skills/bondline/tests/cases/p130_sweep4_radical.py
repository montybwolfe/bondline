# Sweep 4 of radical mechanisms:
# 1. Beta-scission: a radical's fishhook into its own bond (Mid(C, O) on a C-O drawn whole) with the breaking bond's
#    fishhook into the same Mid. The two heads end beside the C-O bond's middle (they were kept on the line itself, and
#    the radical's own arrow looped 246 deg from a dot parked by the bond); the dot's fishhook may leave its far side
#    and curl in. Printed: check(), each head's distance from the C-O line (pt, beside it, not on it), the radical
#    fishhook's turn.
from bondline import *

def beta(**kw):
    S = Scene(Style()); y = from_smiles("CS[C](SC)OC1CCCCC1"); cx, ox, r = y.atoms[2], y.atoms[5], y.atoms[6]
    y[cx].radical = True
    S.fish(y[cx], Mid(y[cx], y[ox]), **kw); S.fish((y[ox], y[r]), Mid(y[cx], y[ox])); S.fish((y[ox], y[r]), y[r])
    z = y.copy(); z.find(z[cx], z[ox]).order = 2; z[cx].radical = False; z[r].radical = True
    rad = z.release(z[r], z[ox])
    S.row([y, S.arrow(), z, "+", rad]); return S, y, cx, ox
for nm, kw in (("plain", {}),):
    S, y, cx, ox = beta(**kw); S.save(f"beta_{nm}.png", dpi=300); iss = S.check(quiet=True)
    b = y.find(y[cx], y[ox]); p, q = b._vis; u = (q - p) / np.hypot(*(q - p)); n = np.array([-u[1], u[0]])
    off = [round(float((c._P - p) @ n), 1) for c in S.curlies[:2]]
    print(f"beta {nm}: check {iss or 'OK'}; heads off the C-O line (pt) {off}; radical fishhook turns "
          f"{S.curlies[0]._sweep:.0f} deg")
