# bondline changes

## 1.1.1 (2026-11-29)

A bug-fix and consistency release. Each part of the engine was checked against REFERENCE.md and against the other
parts, and what didn't agree was fixed.

### Scripts that may need a change

- A carbene or nitrene from SMILES ([CH2], [C], PhN) now has its non-bonding pairs drawn. A script that set
  `a.radical = False` and added `a.lp()` on such an atom now draws a second pair, which `check()` reports: drop those
  two lines.
- Mistakes that used to draw something wrong now raise ValueError: a reagent Mol already merged into another molecule
  (it moved the first molecule's copy), both partners of a placing helper or `dock()` in one molecule (the whole
  molecule moved), `swing()` of a branch in a ring through the pivot, `release()` of a ring bond, an `a.charge` that
  isn't a whole number, an `a.partial` other than + or −, and a bond or `stereo()` style the engine can't draw (the
  bond used to vanish while `check()` said OK).
- A Mol belongs to the Scene that lays it out. Adding it to a second Scene raises ValueError; give that Scene
  `m.copy(keep_lps=True)`, which keeps its lone pairs.
- `atom()`, `attach()` and a `bond()` restyle refuse a keyword that isn't an atom or bond attribute, with a TypeError
  that names the closest valid one (`chrage=` suggests `charge`). A refused call changes nothing.
- `curly()` and `fish()` check their arguments: `bend=` is the total turn, 0 to 360, `side=` is None, "left" or
  "right", and an arrow onto its own atom or bond raises ValueError (give a point for a free end). `dipole()`,
  `wiggle(at=)` and `pointer(side=)` check theirs too. These used to fail at `save()` or draw past the bond.
- An `abbrev=` string other than "auto", and an unknown `Style(charge=, preset=, greek=)` value, raise ValueError.
- Importing bondline no longer changes matplotlib's backend or rcParams. Rendering sets its dash scaling and SVG hash
  salt inside `save()` and `save_pdf()` only.

### Fixes

#### Building structures

- `attach()` never puts a new atom inside a ring of up to 12 atoms. At a ring-fusion atom of a hand-built decalin,
  hydrindane or hydroazulene, the H or methyl takes the gap outside both rings. In 7/6, 7/5 and 8/6 systems it always
  went inside the larger ring, and in 6/6 systems about half the time.
- `attach()`, `chain()` and `join()` draw nitriles, alkynes, allenes, joined cyanides and isocyanides straight, and
  `protonate()` brings H⁺ to a nitrile N in line. A new bond on a triple bond to a cation still bends, because it
  makes that bond double (a nitroso N made by `join()` onto N≡O⁺, an azo N onto ArN≡N⁺).
- `ring_fuse()` puts the new ring outside the ring the shared bond is in, also when both shared atoms carry a
  substituent. An epoxide fused to 1,2-dimethylcyclohexene used to land in the middle of the cyclohexane.
- `kekule=True` gives an odd ring one atom without a double bond (a heteroatom where there is one) instead of an atom
  with two double bonds, so furan, pyrrole, thiophene and imidazole can be built with `labels=`.
  `ring_fuse(kekule=True)` gives a benzo ring three double bonds, the shared bond being one of them, and never a
  second double bond at a shared atom; `ring_at(kekule=True)` leaves the spiro centre single-bonded. An even ring
  keeps 1.1.0's alternation whatever its labels, so a six-membered ring with O, NH or S is drawn as the pyrylium,
  pyridinium or thiopyrylium ion.
- `chain()` takes labels and orders as lists or `{index: value}` dicts; short lists are filled with C and single bonds
  instead of raising an error.
- `numbered()` leaves hidden atoms (an η centroid, a floating bond's anchor, the Newman back carbon) unnumbered, so no
  stray numbers sit inside rings and the real atoms are numbered without gaps.
- `attach(..., deliberate=True)` marks an H that `tidy()` keeps.
- `m.bond(a, b, side=)` on a bond stored the other way round takes `side=` as seen from a to b.
- `rotate()` turns lone pairs, pinned charges and perspective-ring frames with the molecule, and the directions the
  placing helpers remember for a later step turn with `rotate()` and `flip()`. `flip()` also mirrors double-bond sides
  (a `deloc()` allyl's dashes) and label sides, and keeps a perspective ring's depth wedges, which it used to turn
  into hashes.
- A dative bond made with `join(donor, acceptor, style="dative")` points from the donor whichever fragment moves, and
  restyling a bond to a wedge, hash, wavy or dative bond with `m.bond(a, b, style=)` puts its narrow end (its donor)
  at a. The arrow used to point backwards when the donor's fragment was the smaller one.
- `merge()`, `split()` and `remove()` keep `deloc()` hybrids, `persp_ring()` frames and `newman()` circles with their
  atoms, and `merge()` gives an atom whose uid is already in the molecule a new one. A merged Cp⁻ used to lose its
  circle and charge, and merging a copy of a molecule into itself (a self-aldol) broke lookups and `validate()`.
- `deloc()` on a Kekulé ring makes its bonds single, the circle standing for the double bonds. The double bonds used
  to show inside the circle, and `formula()` lost every H.
- `deloc()` rings export their π system: `to_rdkit()`, `to_molfile()` and `stereo_report()` see a Kekulé form.
  Benzene drawn with its circle used to export as cyclohexane, and a descriptor next to such a ring could flip. A
  charged ring's charge goes on an atom chosen with that form: a heteroatom first, N before O or S (pyrylium O⁺,
  thiazolium and imidazolium N⁺, pyrrolide N⁻), otherwise a carbon without a double bond (Cp⁻, C₇H₇⁺, indenyl⁻,
  COT²⁻), whatever the order of the atoms given to `deloc()`. A charge already on a ring atom (from SMILES) is kept. In a neutral ring with an odd number of carbons, the carbon left
  without a double bond takes a radical, so ferrocene drawn with `sandwich()` exports as C₁₀H₁₀Fe, as `formula()` counts it.
- `bridge()` without `away=` bulges to the side with more room, so a chelate's arc no longer runs through its metal.
- An eclipsed Newman projection (`back_rot` equal to `front_rot`, mod 120) shows both sets of groups. It is drawn at
  the staggered size with its back bonds turned 25°, or up to 40° where a back bond would pass close to a front
  label. The back bonds used to lie exactly behind the front ones and hide the back groups.
- `newman()` has a C–C bond between its two carbons, seen end on and not drawn: a curly arrow can end on it or on
  `Mid(front, back)` (an E2 on a Newman projection), `validate()` counts it, and `formula()` counts the back carbon (a
  butane Newman projection used to read C₃H₁₁).
- `ligate()` turns a chain off a site's label (the benzyl ring under a PPh₃ in a Heck intermediate) by swinging a
  single bond outside any ring. It never turns a ring, and `check()` reports what it can't clear.

#### From SMILES and molfiles

- Isotopes from SMILES are drawn as labels: [2H] and [3H] as D and T, [13C] as ¹³C (¹³CH₃ at an end), [15NH2] as
  ¹⁵NH₂ and [18OH] as ¹⁸OH. The drawing is turned or mirrored so that no bond leaves through a superscript, and no
  wedge goes to such a label when another bond can take it. `to_rdkit()`, `to_molfile()`, `formula()` and
  `stereo_report()` read the labels back, so a CHD centre is a stereocentre. A label typed with a mass number (13CH3,
  18OH, 15NH2) draws and exports the same way.
- [H+], [H-] and [H][H] are drawn.
- A carbon with no bonds is labelled with its H count ([CH3+] as CH₃⁺, [CH2] as CH₂, C as CH₄), and a carbene's or
  nitrene's non-bonding pairs are drawn ([C] and [N] get both pairs, a carbene anion its own pair as well). The pairs
  survive every reader, writer and copy: `from_molfile()` reads them (a 2D file used to read them as a radical and
  export one H too many), `to_rdkit()` and `to_molfile()` export them as radical electrons (1.1.0 wrote [CH2] as a
  bare C), `to_molfile(expand=False)` writes them, and `copy()` keeps them. The step that bonds to the carbene drops
  the pair the new bond uses, including a dative bond to a metal (an NHC on palladium). An isotope-labelled carbene or nitrene behaves the same.
- A carbon left with no bonds is drawn as its formula once it has a charge, radical or lone pair (a methyl cut off and
  given `charge=1` draws CH₃⁺), and `release()` labels a methyl it lets go CH₃ straight away.
- `from_smiles()` keeps every E/Z of the SMILES (trans-cyclooctene is drawn E), and `check()` names a double bond
  drawn the other way: "double bond X=Y is drawn Z, but the SMILES has it E: pin its atoms with xy=". The E/Z record
  belongs to that drawing: `copy()` drops it, so a later step (an E to Z isomerisation) is not held to it.
- `from_smiles()` tries RDKit's own layout when CoordGen's sets an NH between two bonds on another label
  (Ac-Phe-NHMe's HN used to write over its acetyl O) or leaves a one-bond atom within 0.55 BU of an atom it isn't
  bonded to (a propyl silicate's methyl lay on a ring carbon), and takes it when its bonds are as even.
- Ring-fusion H's are no longer stacked on one another.
- `from_molfile()` reads V2000 and V3000 stereo flags. A crossed (either) double bond becomes a wavy bond on one
  substituent, with no E/Z. The wavy bond goes on a chain bond before a ring bond, and the file's layout is kept (a
  neighbouring gem pair used to swing).
- `from_molfile()` reads M ISO isotopes as D or ¹³C labels and R# atoms as R1, R2. A SUP group's or alias's net
  charge and radical go on its label; a sign the label writes (NMe3+, SO3-) is its charge when the file's atoms carry
  none, and the file's charge stands when they do. A label passed through `labels=` is drawn as written.
- `from_molfile()` takes `align=(i, j, deg, k)` as `from_smiles()` does, and both take `align=` as a list or a tuple.
- A 3D (SDF) or 0D molfile is laid out afresh as `from_smiles()` would: a note says so, H atoms are dropped, stereo
  comes from the 3D shape or the parity flags, atom names stay the file's indices, and its aliases and contracted SUP
  group labels are kept. A group bonded to nothing (TfOH) is set beside its molecule; it used to land 4 BU out.
- `to_molfile()` saves a zero-length wedge or hash, and `to_rdkit()` and `to_molfile()` give a radical the right H
  count.
- `to_rdkit()` and `to_molfile()` read a P or S label at a higher valence when its groups fill it exactly: a PPh3 label
  double-bonded to O exports as Ph₃P=O, and an oxaphosphetane's PPh3 and SF5 export as their atoms. A label's negative
  charge goes on an end O or on boron, so CO2, SO3 and BF3 labels with charge −1 export as a carboxylate, a sulfonate
  and a trifluoroborate. All of these used to export as a dummy atom.
- An N3 label is an azide, and N2 with charge +1 a diazonium, in `to_rdkit()`, `to_molfile()` and `stereo_report()`.
- `stereo_report()` gives no E/Z for a double bond at a cumulated centre (allene, ketene, isocyanate, carbodiimide,
  azide, a [3]cumulene) or one whose substituent on one side is inside a label (C=NOH).
- `stereo_report()` lists a stereocentre drawn with no wedge or hash as `=unspecified`, under the key "unspecified"
  (present only when there is one), so a flat drawing of a chiral molecule no longer reads as having no stereocentres.
  Only tetrahedral centres are listed; an undrawn ring cis/trans relation is not.
- `abbrev=True` writes Boc and Cbz on N or O, and NHCbz; a tert-butyl or benzyl ester on carbon stays CO2tBu or CO2Bn.
  An `abbrev=` list may name MOM, THP, "NBoc" (a ring N-Boc, the N keeping its ring bonds), "CHO" and "COOH" ("CO2H"
  is the same group). A group is tried before any smaller group inside it (Bn before Ph; a listed MOM, PMB or PMP
  before OMe). A name no table has prints a note and is left drawn out, and an isotope-labelled atom is never
  contracted.
- When a contraction leaves only a methyl, the molecule becomes one label, Me plus the group (MeMgBr, MeOTf), only
  when that label reads back as the same molecule. Otherwise the bond stays (CH₃–NO₂, Me₄Si, Me₃N, CH₃–CN).

#### Templates and layout from SMILES

- A bornane template (camphor, borneol, isoborneol, camphorsulfonic acid, camphorsultam, Davis oxaziridine): C7 and
  its gem-dimethyl on top, C1's methyl to the left, the C2–C3 bridge with its C=O or OH in front. A bornane with a
  group on C5 or C6 is laid out by RDKit instead. `flip=True` mirrors the perspective drawing, which brings the C7
  bridge forward.
- A gonane template for steroids, aza- and oxa-steroids: ring A lower left, C5–C10 and C13–C14 upright, so C18 and
  C19 stand straight up as wedges and the ring-fusion H's are drawn. A lone group on a fusion carbon (dexamethasone's
  9α-F) stands opposite its upright bond, a 13-ethyl bends over C12, and a C17 side chain laid onto C18 is flipped
  over its C17–C20 bond or turned off it, far enough that `check()` doesn't report the two as touching (budesonide,
  spironolactone, eplerenone).
- Cyclopentadiene's Diels–Alder adducts with a ring fused at C5–C6 (maleic anhydride, maleimides, quinones,
  dicyclopentadiene) are drawn on the bornane's perspective, the endo adduct with hashed ring-fusion bonds and the exo
  adduct with wedged ones. They used to come out flat, with a hashed bridge that `check()` rejected.
- An oleanane template for pentacyclic triterpenes (oleanolic, ursolic and glycyrrhetinic acids, β-amyrin).
- `like=` carries a cage: a cage in the reference (a template's or RDKit's perspective drawing, or a pinned one) stays
  a cage in the product with its perspective bond lengths. A group the product adds is turned out of the cage, and a
  group swapped for another on the same atom (PhBr to PhB(OH)₂, camphor to its oxime) stays where the reference has
  it.
- A product drawn `like=` another gets its new groups turned clear of each other (tetrahydrogestrinone drawn like
  testosterone, whose two ethyls used to cross), and a chain the reference doesn't place goes on in zigzag (an
  alcohol drawn like its aldehyde when the aldehyde is contracted to CHO).

#### Mechanisms

- `join()` and `transfer()` at a ring carbon with one exocyclic group (cyclohexanone with CN⁻, hydride or a Grignard)
  make a gem pair symmetric about the exterior bisector, as `attach()` does, instead of putting the new bond 60° from
  the C–O. A trigonal centre taking a fourth bond becomes a cross whichever fragment moves.
- When one of a gem pair on a chain carbon leaves (`release()`, `unbond()`, `transfer()`, `tidy()`), the other swings
  back onto the bisector, so a tBu cation or an enolate carbon is drawn 120° apart rather than 90/120/150°. A ring gem
  pair from `from_smiles()` does the same where there is room (the 1-methylcyclohexyl cation is 120/120/120°, not
  80/120/160°).
- `tidy()` treats a folded N–H as it does a C–H (the gem partner back on the bisector, a cross from `join()` redrawn
  at 120°), and folds an unused explicit H into a lone conjugate acid too (EtO–H to EtOH, Et₃N–H⁺ to Et₃NH⁺), and an H beside a D or T (DO–H to HOD). `check()`
  suggests `tidy()` only for an H it would fold.
- `transfer()` and `dock()` record the atoms they move, so `continuity()` no longer reports proton transfers and
  dockings as atoms that wandered. `continuity()` reports a pair of steps that share no atoms.
- A salt's counter-ion (the Na⁺ of NaOEt, the Li⁺ of LDA), also one merged in by hand, moves with the ion that a
  placing helper or `dock()` places, seated clear of the substrate. It used to stay behind, on top of the substrate.
- `protonate()` and `deprotonate()` treat a D or T from SMILES as a proton, as the atom or with the acid passed whole
  ([2H]Cl; D₂O with `.key` set to one D), and `attack()` keeps a deuteride's or tritide's bond in line.
- `attack()` keeps a wide nucleophile label (NHiPr₂, NH₂tBu) off another label's text line, so di-tert-butyl ketone
  with iPr₂NH no longer reads OiPr₂NH.
- A curly arrow to an atom of a molecule that isn't laid out in the Scene raises ValueError at `save()`.
- `validate()` treats a lone pair given to an acceptor that the next step draws as a dative bond
  (`join(donor, acceptor, style="dative")`, Et₃N with BF₃) as making no charges, and the adduct falling apart as taking
  none back. It used to ask for + and − charges.
- When a π bond attacks an atom of its own molecule, `validate()` takes the end of the π bond that the next step bonds
  to that atom, and uses distance only when the next step doesn't show it. A Breslow intermediate adding to
  benzaldehyde no longer gets four false mismatch lines.
- When `transfer()`, or `unbond()` and `join()`, take a proton from a carbon and leave it drawn as a T, `check()`
  suggests releasing the H, merging it back and joining it to the base, which redraws the carbon. It used to suggest
  `release()` alone, which doesn't fit a proton transfer.
- `join()` on two atoms of one molecule says that the bond would close a ring, which it can't lay out, and how to draw
  that step: build the ring product, then copy it and break the bond for the earlier step. It used to say the atoms
  were already connected.

#### Labels

- A mass number before an element is an isotope superscript: 13CH3, 2H, 18OH, 15NH2 and markup such as H2^{18}O draw
  ¹³CH₃ and so on. A number smaller than the element's atomic number is a coefficient and stays full size (2NaCl,
  2LiCl). D and T read as ²H and ³H (CD3, OD, CDCl3), and 2H and 3H count as D and T in `formula()`.
- A halide written before a metal (BrPd, ClRh, Cl2B, Cl3Sn) is anchored on the metal, as BrMg already was. When
  something other than the metal's ligands follows (BrMgO, ClZnO, IZnCH2), the label is a chain bonded at its far end.
- NCS as an atom label is the isothiocyanate, bonded at N and reading SCN leftwards; write SCN for a thiocyanate. In
  conditions text NCS stays the reagent.
- Cp*, IMes, SIMes, IPr, SIPr, Ns, Nf and Dec are label abbreviations, and NsO and PhthN turn round (ONs, NPhth).
- A label typed as it reads leftwards, with several groups before its bonded atom (R1R2N, BnMeN, (MeO)2P, MeOCH2,
  H2NOC, tBuMe2SiO, (EtO)2P(O)CH2, NCCH2), is bonded at that atom and stored anchor-first.
- A label typed round its atom (BocNH, MeNH, (EtO)2P(O), Cp2ZrCl, EtOH, iPr2NEt) reads as typed when alone or bonded
  from above or below, and turns to read away from a bond from the left or right (BocHN, (EtO)2(O)P, Cp2ClZr on the
  left; NHBoc, P(O)(OEt)2, ZrClCp2 on the right).
- A label whose chain has a C or N with bonds it doesn't account for (MeCN, PhCHO, Me2CO, tBuNC, PhNCO, Me2SO) is kept
  as typed and exported by `to_rdkit()` and `to_molfile()` as `*` with the label as its alias, rather than as a wrong
  structure. t-Bu, Ot-Bu, i-Pr, SiH2, SiH3, MeOD, EtOD, (CF3CH2O)2P(O) and Me2PO are read and exported; Me2PO is now stored
  and drawn as P(O)Me2. Ph2PO, (EtO)2PO, PhSO and MeSeO are stored the same way (P(O)Ph2, P(O)(OEt)2, S(O)Ph,
  Se(O)Me), so none reads like an ester on either side of its bond.
- A sign typed at the end of a label is set as a superscript, with the figure before it as the charge's size where the
  formula reads so (Ca2+ as Ca²⁺, SO42- as SO₄²⁻; NH4+ stays NH₄⁺), and its figure no longer counts as atoms in
  `formula()`. On a lone label (OH-, NH2-, Cl-, or OH^{-}) it is exported as the charge, and on a bonded atom
  `check()` asks for `.charge` instead. A lone radical heteroatom ([O], [S], [N]) exports without H.
- In a numbered group with a prime (OR1', NR1'R2) the number is a superscript (R¹′), and NR'2 keeps its count (R′₂).
  The Unicode primes ′ and ″ are read as ' and ''.
- Unicode subscripts and superscripts typed in a label (CO₂Me, R¹, ᵗBu) are read as the plain label or markup.
- A hyphenated alkyl prefix (t-Bu, n-Bu, i-Pr; Ot-Bu, CO2t-Bu, N(i-Pr)2) is one unit, set full size in italic on the
  baseline as ACS does; an unhyphenated tBu keeps its raised italic prefix.
- Pd(0) and Ni(0) keep the zero full size, as typed; Pd0 still raises it.
- An alkyl prefix or mass number after a count is no longer stacked over it (CO₂ᵗBu, H₂¹⁸O), while an oxidation state
  or group number still is (Fe₂ᴵᴵᴵO₃, R¹₂N).

#### Text

- Text reads tokens as labels do (PdII as Pdᴵᴵ, LiNiPr2 as LiNⁱPr₂), and a Roman compound number such as (VII) stays
  as typed.
- X2, FeX3 and Hal2 in text are halogen counts unless the text numbers them (X1, X2 = Cl), and a bracketed definition
  such as (R2 = Me) is a superscript like an unbracketed one.
- Formulas after a coefficient (CeCl3·7H2O, 2H2O), in quotes, before end punctuation or a state symbol (CO2(g)) and in
  salts with an inner charge (Me3S+I−, Ph3P+Me Br−) are typeset. A mass number (13CO2, 1H NMR) stays as typed.
- A charge after a lone-pair colon is raised (Nu:−), and a colon before a value (R: Me) or after a solvent or reagent
  (THF:, DMF:, DBU:) stays a colon, while a species (Et3N:, NHC:, B:) gets its lone pair.
- Hapticity is raised (η⁵-, also a bare η3 or κ2) and bridging counts are lowered (μ₃-).
- Suspended prefixes (C- vs O-alkylation, Pd- and Ni-catalysed) are italic and no longer read as charges; an anion
  before another kind of prefix keeps its charge (EtO− vs t-BuO−).
- Descriptor and locant lists ((R,R)-, (1R,2S)-, N,N-), name prefixes (n-butyllithium, tert-butyl) and the
  stereodescriptors (RS)-, (E/Z)-, (aR)-, (Rp)-, (P)-, (M)- are italic, as is a bare E-, Z- or R- before a stereo word
  (E-alkene).
- A bracketed ligand name the formula rules don't know ([RuCl2(p-cymene)]2, Rh2(esp)2, Pd(TFA)2) is kept as typed
  while the rest of the formula is typeset.
- ∆ (increment), µ (micro) and Ω (ohm) typed from a keyboard are drawn as the Greek Δ, μ and Ω.
- `Style(font="Arial")` names one family (a string used to be read letter by letter), and a missing family is
  reported.

#### Schemes, rows and cycles

- Rows, `flow()` rows, `via=` arrows and frames are measured with the captions where they are drawn, so the gap below
  a row's caption line is exactly `row_gap`.
- A caption under several structures goes below whatever stands between them in the row (an arrow's conditions,
  another structure's captions), and a heading over several goes above their own headings.
- A caption or heading declared after `row()` joins its row's line without moving the ones the row spaced, and
  `check()` names it where the row would have spaced it.
- Rows keep clear of brackets round several items and of frames declared by then, and `check()` names frames within
  0.4 BU of each other. A `via=` arrow's text stays between the frames of the rows it joins.
- Arrows grow for reagent structures with captions.
- `flow()` never ends a row with an arrow: one wider than `width_cm` keeps its product beside it. `flow([])` lays out
  nothing, as `row([])` does.
- Laying a list out again leaves no stray +, and a Mol emptied by `merge()` is left out of the figure.
- Catalytic cycle arcs stop short of everything a station draws (its captions, brackets, charges, pointers, curly
  arrows and lone pairs). They used to stop at its letters and bond ends only, so an arc could run through a caption.
- Branches on a reaction arrow join clear of what the arrow carries on their side (its text, reagent structures, step
  circle), the arrow growing to make room, and several branches of one kind stand side by side 1 BU apart. On an
  equilibrium arrow a branch joins a drawn half; on ->> a reagent joins the first arrow and a by-product leaves the
  second.
- A cycle's step name goes where no line runs through it whenever there is such a place, and a feed's note keeps clear
  of the stations.
- A crowded catalytic cycle grows, 0.25 BU at a time and 3 BU at most, while a branch inside it or a step name not
  placed with `at=` has no clean place.
- `step=` draws its circled number on vertical arrows too (it was dropped), and the circle widens for a number such as
  10 or 2a.
- `dashed=True` dashes every kind of arrow, horizontal or vertical; =>, <=, <=>, <=>>, <<=> and ->> used to ignore it.
- Plausible mistakes fail at the call with a plain message instead of an internal error: `row(via=)` without
  `under=`, a misspelt `align=`, `frame()` given strings, `branch()` with an arc the cycle doesn't have, and
  `caption()` or `brackets()` given nothing or something that isn't a structure. One item of what `row()` returned can
  stand for its structures in `caption()` and `brackets()`.

#### Output and checks

- `save()`, `save_pdf()`, `review()` and `zoom()` on an empty scene raise an error that says so, and `check()`
  reports it. They used to fail inside numpy while `check()` passed.
- `save()` returns plain floats rounded to 0.1 pt.
- A PNG's canvas is rounded up to whole pixels, so a figure's edge is never cut part-way through a pixel. A PNG can be
  one pixel wider or taller than in 1.1.0.
- `review()` and `zoom()` write the sheet under the name asked for (PNG when it has no extension) and the whole figure
  as `<name>_full.png`. A close-up that reaches past the figure's edge is white rather than framed in black, and
  `review("x.jpg")` no longer overwrites its own render.
- The electrons of an s orbital sit inside the sphere, which grows to hold them, and the atom's bonds stop at it. They
  used to sit outside, where they read as a lone pair.
- A charge or radical on a multi-letter label (N-methylpyridinium, OH₂) sits beside its anchor letter, off the other
  letters.
- New `check()` reports: a three-bond centre spread unevenly (a gap outside 105 to 135°); a vertex of one structure on
  another structure's bond; a bond ending within 2.9 pt of a label it isn't bonded to; a substituent drawn inside its
  own ring; two double bonds at one atom of a ring of eight or fewer; a bond cut back to a stub by something drawn at
  its end; a mark touching its own label's letters; text touching a curved arrowhead; and two atoms that aren't bonded
  and share no neighbour, one of them a bond's bare end, drawn closer than 0.55 BU (humulene's methyls).
- `check()` measures text by its ink. Text runs into a bond when its glyphs come within 0.6 pt of the line or the bond
  passes through a gap between the words of one line; captions the engine stacks are no longer reported as overlapping.
- `check()` uses the engine's own list of metals, so a tetrahedral ZrCl₄ or a cis ScCl₂ is a metal centre.
- An atom on a ring of any size, a medium ring or macrocycle included, is no longer held to the 120-or-180° rule.
- `check()` no longer fails with a NameError when text stands near an arrowhead.
- Internally the engine is split into modules by subject. Figures are unchanged by the split.

### Curly arrows

- An arrow with no clean placement is drawn as a flagged straight arrow instead of crashing.
- An arrow from an atom (a radical's fishhook, a bare carbanion's arrow) starts at its mark, and the mark is set
  facing the arrow's target. An arrow from a bare carbanion into its own bond (enolate resonance, E1cB) keeps the
  charge outside the chain's bend and arcs from it into the bond at any angle.
- An arrow sent to `Mid(a, b)` of a bond that is already drawn, such as a carbanion's arrow making its C=C, ends
  beside the bond as an arrow sent to `(a, b)` does. It used to lie along the bond.
- When a lone pair whose arrow goes into its own bond could sit on either side of that bond, it takes the side where
  the arrow has room to curl in, unless that puts it inside a bond angle. Step 4 of the Vilsmeier–Haack reagent's
  formation has its N pair above the N again, as in 1.1.0. A tiny difference in layout no longer flips the pair.
- `Mid(a, b)` works as a source, and `validate()` books it as the bond a–b; a point (x, y) works as a free tail.
- `bend=` is honoured whenever a clean placement turns within 30° of it. When none does, `check()` notes "turns N deg,
  not the bend=B asked for".
- `validate()` no longer passes steps it can't compare. It reports "the steps share no atoms" (suggesting `copy()`
  when the two have the same atoms), "no atom the arrows use is in the next step", and a by-product made afresh rather
  than `split()` off a copy. It names an arrow with a free end as not checked.
- An arrow into a Newman projection's C–C bond draws a short arc into the centre in every orientation. It used to loop
  beside the C–H bond.

### Setup

- Setup picks the newest installed copy of the skill wherever it is installed. When the skill's folder wasn't passed
  in (as on claude.ai), an older copy left in ~/.claude/skills used to win over a newer plugin. A copy under the
  working directory or in /mnt/user-data is used only when no installed copy is found.

### Examples

- The cholesterol showcase no longer moves the C17 wedge by hand: `from_smiles()` puts it on the side chain.

### Style decisions

- An eclipsed Newman projection is drawn at the staggered size with its back bonds turned 25° (up to 40° near a front
  label), as textbooks offset them so both sets of groups show.
- Hyphenated alkyl prefixes in labels (t-Bu, i-Pr) are set full size, italic and on the baseline, as ACS does.
- A label typed round its atom turns round when bonded from the side.
- A charge on a multi-letter label sits beside its anchor letter. A sideways label with bonds on both sides (Ar–NH⁺=C)
  keeps its charge out of the angle between them, above or below the anchor letter.
- A lone X2 atom label is a numbered substituent (X²); in text, X2 is the dihalogen (X₂) unless defined (X2 = Cl).
- A bornane whose bridgehead marks would bring the C7 bridge forward is drawn mirrored, with C1 on the right, so both
  marks are hashes and C2–C3 stays in front, as in ChemDraw and Clayden.
- On a template stereocentre the wedge goes on the bond out of the ring where there is one (cholesterol's 17β side
  chain), not on a ring bond.
- A steroid epoxide whose place outside the ring is taken (eplerenone's 9,11-epoxide) is drawn inside ring C; the 8β-H
  then has no room and is left out, and C8's configuration is shown by a mark on a ring bond.
- A pentacyclic triterpene is drawn with ring A (the end carrying the C4, C8 and C10 methyls) at the lower left and
  ring E at the upper right, however the SMILES is written.

### Known limitations

- Humulene's methyls stand 0.50 BU apart inside its ring in every layout RDKit gives; `check()` reports it. Pin the
  ring with `xy=`.
- A propyl silicate (a five-coordinate spiro Si) is still laid out poorly, and ATP's triphosphate is legible but
  crowded.
- Eplerenone's C19 wedge ends on the 9α,11α-epoxide O. Budesonide's PubChem SMILES and some writings of the other
  16,17-acetonides draw the C17–C20 and C17–O bonds 45° apart; `check()` reports it, and pinning the atoms fixes it.
- `kekule=True` can't draw 1,4-dihydropyridine, 4H-pyran or 2-pyridone; set their bond orders by hand.
- The suffix spellings OBu-t and Bu-t export as `*` (write Ot-Bu, t-Bu). A label typed POMe2 is misread; write Me2PO.
- A P(O)R2 label drawn to the left of its bond reads Me₂(O)P, and Ph2PO reads Ph₂(O)P.
- `formula()` counts only `.charge` in the net charge, not a sign typed on a label, while `to_rdkit()` reads that
  sign. Set `.charge` for the chemistry.
- A crowded catalytic cycle grows by rebuilding the figure for each 0.25 BU step, so the most crowded cycles take up
  to about 2.5 times as long to save as in 1.1.0.

## 1.1.0

### Fixes

- Bonds between two labels (O–H, H–Cl) show the same length everywhere. An O–H that a curly arrow starts or ends on
  used to keep its short default stub, so the two O–H bonds of one water could differ.
- At a centred double bond (a ketone's C=O, an isopropenyl's C=CH₂), the neighbouring bonds stop at its near line,
  even when one of them is almost in line with it. Previously a C=CH₂ didn't trim them at all and a wide-angled C=O
  didn't either, so a stub of the neighbour poked into the gap between the two lines.
- A double bond beside the wide end of a hash is drawn offset, as beside a wedge, so its line no longer runs into the
  last hash bar.
- The + and − of text (H⁺, Na⁺, superscript charges) carry the same bar weight as the signs in circled charges. The
  font's own superscript plus was about half the weight of a letter's stem. A sign followed by a space, the minus of
  "a − b" in an exponent, is an operator and keeps the font's weight.
- Text in PNGs is drawn at its true weight everywhere. The rasteriser used to round the square stems of H, L, I, E
  and T to a whole number of pixels, so the same letter came out 3 or 4 pixels wide depending on where it stood (two
  L ligands, a bonded H beside the H of H₃PO₄). Each run of text also starts on a whole pixel, so a letter is drawn
  with identical pixels wherever it stands.
- An orbital lobe drawn on a labelled atom (the p orbital of a C=O's oxygen) is shaded right up to the letter. A thin
  white line used to separate the shading from the letter. An orbital's name (`label=`) stands 5 pt clear of its
  lobe instead of 1.5 pt.
- Rows of a scheme (`flow()`, `row(under=)`) sit 1.3 BU apart instead of 0.9, so captions no longer crowd the
  conditions of the row below.

### Curly arrows

- When no single or joined arc can reach its target without touching or crossing a bond or label, the arrow is drawn
  as a free curve instead: a smooth one-way bend that leaves its source over a wider fan of directions and swings
  round whatever is in the way. Arrows that fit as arcs are unchanged.

### Examples

- The Suzuki cycle (example 08 and the README) draws its real aryl groups (4-bromoanisole and phenylboronic acid to
  4-methoxybiphenyl) on Pd(PPh₃)₂, with the phenyl cis to the aryl for reductive elimination, and names each step.
- New README figures: ferrocene and acetylferrocene, and a gallery of orbitals, a chair, a Newman projection and
  (η⁶-benzene)Cr(CO)₃.
- The skill says plainly that molfiles go in with `from_molfile()` and out with `to_molfile()`.

### Style decisions

- Signs in text are drawn at the charge marks' weight (0.79 pt by default) rather than the font's, so a superscript
  plus is a little heavier than in ChemDraw.

## 1.0.0

First release.

### Style decisions

House choices that differ from ChemDraw's defaults or common practice; each could become an option.

- Circled charges are as tall as a capital letter, with a lighter ring, because ChemDraw's larger ones crowd letters.
- Greek letters (Δ, δ, ν) come from a Times-style serif, as journals set them.
- A superscript slides up to 2 pt aside for a steep bond, rather than the bond starting beyond it.
- Lopsided and narrow letters (L, F, P, I, T) meet bonds at their ink, not their box.
- An aldehyde's H is left implicit unless you draw it, to keep schemes uncluttered.
- Numbered groups are superscripts (R¹) and counts subscripts (R₂), so the two never look alike.
- Ring-fusion stereocentres show a wedged H (the steroid convention) rather than a wedged ring bond.
- Perspective cages use plain bonds with the back bond broken, keeping wedges for stereochemistry.
- Decorative wedges on non-stereocentres (a gem-dimethyl) are drawn plain.
- Electrons in orbitals are dots, not half-arrows, and orbitals are grey unless given `color=`.
- Arrowheads are ChemDraw's default size, a little larger against the bonds than in most textbooks; it shows most on
  the double-headed resonance arrow.
- H⁺ and H₃O⁺ in conditions take a plain superscript plus; type ⊕ for the circled one.
- The two fishhooks of a homolysis sit on opposite sides of the bond, rather than mirrored on one side.
- Spectator ions are separate ions with circled charges, the charge after the last letter.
- Conditions are centred on their arrow, and captions under their structure.
- `abbrev="auto"` contracts only what schemes always write as labels, larger groups first, unless `labels=` says
  otherwise.
- Outside `like=`, the bond RDKit picks to wedge is kept (move it with `m.stereo()`).

### Known limitations

- Octahedral tris-chelates (Ru(bpy)₃²⁺, fac-Ir(ppy)₃) and other chelate complexes come out tangled from SMILES. Pin
  every atom with `xy=`, or import a molfile.
- Taxanes and tropanes have no curated template yet and come out crowded, and in 14-hydroxymorphinans (oxycodone,
  naloxone) the 14-OH crowds the bridge. Pin the skeleton with `xy=`, or import a molfile.
- Macrocycles come out as regular polygons, and the alkynes round a dehydroannulene bend; pin the ring with `xy=`.
- Very crowded centres (an aryl-laden quaternary stereocentre, a bulky biaryl phosphine, a carbon shared by three
  rings) can give uneven bonds or tight angles, which `check()` reports. Pinning the atoms round the centre fixes it.
- `like=` doesn't fold an open chain onto its product's ring, so a ring-closing metathesis substrate stays extended
  unless you pin the chain.
- There is no fan-out from one starting material to several products, no square layout closed by a second vertical
  arrow, and no elbow arrow under a row. Use one row per product, or place items with `S.place()`.
- Two catalytic cycles that share a step, or a reversible pair of arcs between two stations, can't be joined; draw
  the two cycles side by side with `center=`.
- There are no orbitals along a bond (σ ellipses, σ* lobes) and no wavy interaction lines; p orbitals are the nearest
  stand-in.
- Reaction arrows can't be coloured (their text can), highlights go behind captions and free text only, there are no
  braces, hollow block arrows or angle arcs, and ≡ between structures is text-sized.
- Polymer brackets take their n, but the backbone bonds stop at the brackets instead of crossing them.
- In very crowded places a curly arrow can still go the long way round or touch a bond, and the placing helpers can
  struggle with bulky partners or a hypervalent centre. `check()` says so; steer with `side=` or `bend=`, or place the
  partner with `dock()`.
- After an SN2, `join()` lays the new bond in the widest gap rather than along the line of attack; turn it with
  `swing()`.
- Only a curved callout's note moves itself to keep 5 pt from structures; notes on a named side, captions and free
  text are checked and reported, not moved.
- A ring bond between two labels (N–Pd in a palladacycle) can stay short; neighbouring labels that collide (CO₂H
  beside an N–H) need their side set with `a.ldir`; an H-bond acceptor between two donors is placed by hand.
