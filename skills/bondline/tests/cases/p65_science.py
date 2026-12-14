# 1.2.0, Claude Science: save(layout=path) writes a layout map, each drawn element's box as fractions of the saved image
# from its left and top edges (the way a figure comment gives a region); layout_hits() lists what a region holds. The
# boxes must match the PNG: every box holds ink, and every inked pixel lies in some box. Mol.sdf() writes a 3D model
# (fixed seed, MMFF) with its stereo kept, the same bytes every time, and declines a metal complex.
import json
import numpy as np
from PIL import Image
from bondline import *

def run(name, f):
    try: print(name + ":", f())
    except Exception as e: print(name + ": EXC", type(e).__name__, e)

S = Scene(Style())
m = from_smiles("C[C:1](=[O:2])C"); nu = hydroxide(); m.attack(nu, m.map(1))
p = m.copy(); p.bond(p.map(1), [a for a in p.atoms if a.charge == -1 and a is not p.map(2)][0]) if False else None
S.row([m, S.arrow(above="H2O", below="fast"), from_smiles("CC(C)([O-])O")])
S.curly(m.lp(m.atoms[-1]) if False else [l for a in m.atoms if a.charge == -1 for l in [a.lp()]][0], m.map(1))
S.curly((m.map(1), m.map(2)), m.map(2))
S.caption(m, "acetone"); S.check()
size = S.save("addition.png", layout="addition.layout.json")
d = json.load(open("addition.layout.json"))

def kinds():
    k = {}
    for e in d["elements"]: k[e["kind"]] = k.get(e["kind"], 0) + 1
    return sorted(k.items())
run("elements", kinds)
run("image size matches", lambda: d["size_px"] == list(Image.open("addition.png").size))
im = np.asarray(Image.open("addition.png").convert("L")) < 200; H, W = im.shape
def px(e, pad=0):
    return (max(0, int(e["left"][0] * W) - pad), min(W, int(np.ceil(e["left"][1] * W)) + pad),
            max(0, int(e["top"][0] * H) - pad), min(H, int(np.ceil(e["top"][1] * H)) + pad))
def empty_boxes():
    return [e.get("id", e.get("index", e.get("text"))) for e in d["elements"] for l, r, t, b in [px(e)] if not im[t:b, l:r].any()]
run("boxes with no ink", empty_boxes)
def uncovered():
    cov = np.zeros_like(im)
    for e in d["elements"]:
        l, r, t, b = px(e, pad=2); cov[t:b, l:r] = True
    return int((im & ~cov).sum())
run("inked pixels outside every box", uncovered)
def hit_arrow():
    c = [e for e in d["elements"] if e["kind"] == "curly arrow" and e["index"] == 1][0]
    h = layout_hits(d, (100 * c["left"][0], 100 * c["left"][1]), (100 * c["top"][0], 100 * c["top"][1]))
    return h[0]["kind"], h[0].get("index"), h[0]["src"], h[0]["dst"]
run("region round arrow 1", hit_arrow)
run("region off the figure", lambda: layout_hits(d, (0, 0.5), (0, 0.5)))
run("atom ids and map numbers", lambda: [(e["id"], e["label"], e["mapno"]) for e in d["elements"] if e["kind"] == "atom"][:4])

print("== 3D models")
from rdkit import Chem
def model():
    a = from_smiles("C[C@H](O)CC(=O)O")
    r = a.sdf("hb.sdf", name="(S)-3-hydroxybutanoic acid"), a.sdf("hb_noH.sdf", hydrogens=False)
    x = Chem.MolFromMolFile("hb.sdf", removeHs=False); y = Chem.MolFromMolFile("hb_noH.sdf")
    first = open("hb.sdf").read(); a.sdf("hb.sdf", name="(S)-3-hydroxybutanoic acid")
    return (r, x.GetNumAtoms(), y.GetNumAtoms(), Chem.FindMolChiralCenters(x), x.GetConformer().Is3D(),
            first == open("hb.sdf").read(), first.splitlines()[0])
run("hydroxybutanoic acid", model)
run("a metal complex is declined", lambda: from_smiles("Cl[Pd]Cl").sdf("pd.sdf"))
