# An energy profile read straight from Gaussian output: F⁻ + CH3Cl → CH3F + Cl⁻ in water (Gaussian 09, PBE0-D3BJ/def2-SVP
# frequencies with SMD water, def2-TZVP single points), the run that ships in autodE's test data and in bondline's tests.
# Each species is a frequency job plus a single point; the reactant and product pairs are summed; G is moved to 1 M.
import os
from bondline import *
here = os.path.dirname(os.path.abspath(__file__))
qm = next(p for p in (os.path.join(here, "..", "..", "skills", "bondline", "tests", "data", "qm"),    # (public repo)
                      os.path.join(here, "..", "..", "..", "bondline", "tests", "data", "qm")) if os.path.isdir(p))   # (dev)
g = lambda n: read_calc(os.path.join(qm, f"sn2_{n}.log.gz"), sp=os.path.join(qm, f"sn2_{n}_sp.log.gz"))
S = Scene(Style())
S.profile_calc([("F^{−} + CH_{3}Cl", [g("F-"), g("CH3Cl")]), ("TS", g("TS")), ("CH_{3}F + Cl^{−}", [g("CH3F"), g("Cl-")])],
               style="levels", standard_state="1 M", deltas=[(0, 1), (0, 2)])
print(S.save("gaussian.png", dpi=260)); S.check()
