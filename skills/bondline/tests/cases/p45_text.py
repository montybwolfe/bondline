# Text typography in conditions, captions and free text, the text extents check() uses, and Style's text options:
# stacked captions whose lower line carries a superscript are not reported as overlapping (texts that touch still
# are); a suspended hyphen (C- vs O-alkylation) is a prefix, not a charge, but only before a prefix of its own kind
# (EtO- vs t-BuO-, F- or n-BuLi keep their charges); descriptor and locant lists ((R,R)-, (1R,2S)-, (4aR,8aS)-, N,N-,
# 4-N,N-) and prefixes of names (n-butyllithium, tert-butyl) are italic; hapticity is raised (η⁵-, a lone η3);
# PdII and NiPr2/PtBu3 read as in labels, a Roman numeral ((VII), Group VIIB) is not vanadium; X2 is a dihalogen
# unless the text numbers its X groups (X1, X2 = Cl); a coefficient (CeCl3·7H2O) is typeset, a mass number (13CO2)
# left as typed; a charge after a lone-pair colon is raised (Nu:−) and 'R: Me' keeps its colon; punctuation, a state
# symbol, quotes and a salt's inner charge (Me3S+I−, Ph3P+CH3 Br−) no longer stop a formula; a prefix or mass number
# after a count is not stacked over it (CO₂ᵗBu, H₂¹⁸O, PR₂ᵗBu), a charge, an oxidation state or a group's number still
# is (NH₄⁺, Fe₂ᴵᴵᴵO₃, R_2^1N); the label Pd(0) keeps its zero full size; ∆, µ and Ω (ohm) typed from a keyboard are
# the Greek Δ, μ and Ω; Style(font=) takes one family as a string, a lone missing family is reported by name, and
# unknown charge=, preset= and greek= values are refused.
import contextlib, io
from bondline import *
from bondline import _typo, LPCH


def overlaps(S):
    return [i for i in S.check(quiet=True) if i.startswith("texts overlap")]


print("== check(): captions stacked by the engine are measured by their ink, as the layout spaces them")
S = Scene(Style())
m = from_smiles("CC(=O)C"); S.caption(m, "<b>TS1</b>"); S.caption(m, "ΔG‡ = 21.3 kcal mol-1")
n = from_smiles("CC(=O)C"); S.caption(n, "<b>3</b>"); S.caption(n, "[Ru(bpy)3]2+")
S.row([m, n], gap=2); print(S.save("captions.png", dpi=300))
print("stacked captions reported as overlapping:", overlaps(S) != [])
S.text("NaOH", (0, -3.5)); S.text("THF", (0, -3.95))
print("two texts placed touching still reported:", overlaps(S) != [])

print("== text: suspended hyphens, descriptor and locant lists, prefixes in names, hapticity")
t = lambda *ss: " | ".join(_typo(x, chem=True) for x in ss)
print("suspended:", t("C- vs O-alkylation", "N-, O- and S-alkylation", "N- and N,N-dimethylation", "cis- and trans-isomers",
                      "o- and p-substituted", "Pd- and Ni-catalysed", "Boc- and Cbz-protected", "F- and Cl-substituted",
                      "Cl- and Br- salts", "F-, N-alkylation"))
print("charges before another kind of prefix:", t("EtO- vs t-BuO-", "F- or n-BuLi", "Br- or N-bromosuccinimide",
                                                  "I- and N-iodosuccinimide", "OH- or (S)-proline", "F- or N-F reagents"))
print("lists:", t("(R,R)-Jacobsen", "(1R,2S)-ephedrine", "(4aR,8aS)-", "N,N-dimethylformamide", "N,N′-dicyclohexylcarbodiimide",
                  "4-N,N-dimethylaminopyridine", "p-N,N-dimethylaminobenzaldehyde", "the (R,R)- and (S,S)-isomers"))
print("names:", t("n-butyllithium", "sec-butyllithium", "di-tert-butyl dicarbonate", "(η5-C5H5)Fe", "κ2-N,O-chelate", "μ3-O", "η3/η1", "κ2/κ1"))
S = Scene(Style())
S.row([from_smiles("CC(=O)C"), S.arrow(above=["C- vs O-alkylation", "(R,R)-Jacobsen", "EtO- vs t-BuO-, F- or n-BuLi"],
                                       below=["N,N-dimethylformamide", "4-N,N-dimethylaminopyridine", "n-BuLi, (η5-C5H5)Fe; η3/η1"]),
       from_smiles("CC(=O)CC")])
print(S.save("prefixes.png", dpi=300)); S.check()

print("== text reads tokens as labels do")
print("labels' rules:", t("PdII/PdIV", "MnVII", "Pd(PtBu3)2", "LiNiPr2", "Al(OsBu)3", "CuI", "NiCl2", "SnBu3"))
print("Roman numerals, not vanadium:", t("VII", "(VII)", "(XVII)", "Group VIIB"))

print("== formulas in text")
print("dihalogens:", t("X2, FeX3", "Hal2"))
print("numbered groups:", t("R1, Ar2", "X1 = Cl, X2 = Br", "X2 = Cl", "R1 = Me, X2 = Br", "Y2, Z2",
                         "3a (X2 = Cl)", "(R2 = Me)", "(E2 elimination)", "[R3 = H]", "(Ar2 = Ph)", "(X2' = Br)",
                         "(Hal2 = Cl)"))
print("coefficients:", t("CeCl3·7H2O", "CuSO4·5H2O", "−2H2O", "2OH-", "18O-labelled", "1H NMR", "13CO2", "1O2"))
lp = lambda *ss: t(*ss).replace(LPCH, "[lone pair]")
print("lone pairs:", lp("Nu:−", "B:-", "B:⁻", ":Nu⁻", "B: + H-A", ":NEt3", "R: Me", "H2O: 5 mL"))
print("punctuation, states, salts:", t("then H2O.", "CO2(g)", "'H2O'", "BH3.THF", "Me3S+I−", "Ph3P+CH3 Br−", "Ph3P+Me Br−", "Ph3P+CH3",
                                      "catalyst(s).", "NO!!"))
def stacked(s):                        # does a superscript sit over the subscript before it?
    lay = S._lay(parse_rich(_typo(s, chem=True)), 0, 0, S.st.size)
    return any(abs(p[1] - q[1]) < 1e-6 for p, q in zip(lay, lay[1:]) if max(p[3], q[3]) < S.st.size)
print("stacked:", ", ".join(f"{s} {stacked(s)}" for s in ("CO2tBu", "Et2iPrN", "H2^{18}O", "PR2tBu", "NMe3+", "SO42-", "NH4+Cl-",
                                                         "E_{1/2}^{red} = 0.1 V", "Fe_2^{III}O_3", "R_2^{1}N")))
S = Scene(Style())
S.row([from_smiles("CC(=O)O"), S.arrow(above=["CO2tBu, H2^{18}O, Pd(PtBu3)2, PR2tBu", "X2, FeX3; CeCl3·7H2O", "R1 = Me, X2 = Br"],
                                       below=["Nu:−, then H2O.", "CO2(g), Me3S+I−", "Ph3P+CH3 Br−, compound (VII)"]),
       from_smiles("CC(=O)OC")])
print(S.save("formulas.png", dpi=300)); S.check()

print("== labels: a bracketed oxidation state is drawn as typed")
def drawn(lab):                        # the label as drawn: _x subscript, ^x superscript
    m = Mol(); a = m.atom(lab, (0, 0)); S._prep_mol(m)
    return " ".join(t for x, t in sorted((x, ("" if sz >= S.st.size - 1e-6 else "^" if y > g["y"] + 0.01 else "_") + t)
                                         for g in a._g for t, x, y, sz, it, bd in g["runs"]))
print("labels:", " | ".join(drawn(l) for l in ("Pd(0)", "L2Pd(0)", "Ni(0)", "Pd(II)", "Pd0", "(CH2)2")))
S = Scene(Style()); ms = []
for lab in ("L2Pd(0)", "Pd(II)"):
    m = Mol(); m.atom(lab, (0, 0)); S.caption(m, lab); ms.append(m)
S.row(ms, gap=1.5); print(S.save("pd0.png", dpi=300)); S.check()

print("== Greek look-alikes typed from a keyboard (∆ U+2206, µ U+00B5) are drawn as the Greek Δ and μ")
same = lambda a, b: S.F.adv(a, 10) == S.F.adv(b, 10) and S.F.path(a, 0, 0, 10).vertices.tolist() == S.F.path(b, 0, 0, 10).vertices.tolist()
print("∆ as Δ, µL as μL, Ω (ohm) as Ω:", same("∆", "Δ"), same("µL", "μL"), same("\u2126", "\u03a9"),
      "| outlines alike:", S.F.hull("∆").tolist() == S.F.hull("Δ").tolist(), S.F.hull("µ").tolist() == S.F.hull("μ").tolist())

print("== Style: a font named as a string is one family; unknown option values are refused")
def refused(**kw):
    try: Style(**kw); return "accepted"
    except ValueError as e: return str(e)
print("font='Liberation Sans' is one family:", Style(font="Liberation Sans").font == ("Liberation Sans",),
      "| a lone missing family is reported:", Fonts(("No Such Font",)).fallback)
print("refused:", " | ".join(refused(**{k: v}) for k, v in (("charge", "circled"), ("preset", "ACS"), ("greek", "Times"))))
Scene._warned_font = False; out = io.StringIO()          # the warning names the missing family
with contextlib.redirect_stdout(out): Scene(Style(font="No Such Font"))
print("warning:", out.getvalue().strip())
