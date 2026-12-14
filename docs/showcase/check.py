# check() reading the chemistry of a mechanism, not just the drawing: protonation of acetone drawn twice, once with
# the common student error (the curly arrow starting at H+, which has no electrons) and once correctly (from the
# oxygen's lone pair to the proton). The wrong arrow and atom are coloured blue from S.findings, and the message printed
# under them is check()'s own text for this figure.
import textwrap
from bondline import *
S = Scene(Style())

def step(wrong):
    m = Mol(); c = m.atom("C", (0, 0), name="c"); m.attach(c, 210, name="me1"); m.attach(c, 330, name="me2")
    m.attach(c, 90, "O", 2, name="o")
    p = Mol(); h = p.atom("H", (0, 0), name="h"); h.charge = 1; m.merge(p); m.dock(m["h"], m["o"], 30, 2.0)
    S.curly(m["h"], m["o"]) if wrong else S.curly(m["o"].lp(), m["h"])
    n = m.copy(); n.join(n["o"], n["h"]); n["o"].charge = 1; n["h"].charge = 0; n.tidy()
    return m, n

w1, w2 = step(True); r1, r2 = step(False)
S.row([r1, S.arrow(), r2], under=S.row([w1, S.arrow(), w2]), row_gap=1.8)
S.save("check.png", dpi=260); issues = S.check()
HL = "#0969da"                                         # blue: curly arrows are already red
for f in S.findings:                                   # colour what each finding is about
    for c in f["arrows"]: c.color = HL
    for a in f["atoms"]: a.color = HL
msg = S.findings[0]["text"]
x0, y0, x1, y1 = S._mol_box(w2, curlies=False)
S.text("\n".join(textwrap.wrap("check(): " + msg, 46)), at=(x1 / S.st.bond + 1.0, (y0 + y1) / 2 / S.st.bond), ha="left", color=HL, size=8)
print(S.save("check.png", dpi=260))
