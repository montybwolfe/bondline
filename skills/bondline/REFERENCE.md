# bondline API reference

Read the part you need while building; SKILL.md says how to work. Units: positions in bond units (BU, 1 BU = 14.4 pt
bond), angles in degrees counter-clockwise from east. Every script starts `from bondline import *` and draws into one
`S = Scene(Style())`. The eleven scripts in `examples/` are complete starting points.

## Structures

- `m = Mol()`; `a = m.atom(label="C", xy=(0, 0), name=None, show=False)`; `m.bond(a, b, order=1, style="plain", free=False)`;
  styles `plain`, `wedge`, `hash`, `bold`, `dash` (partial), `dot` (coordination, forming bonds in a TS), `dative`,
  `wavy`, `partial` (another raises ValueError); order 1, 2 or 3; an atom of another Mol (merge() it first) or a bond
  from an atom to itself raises ValueError, in attach() too; `m.bond(a, b, style=)` restyles an existing bond, a wedge's, hash's or
  wavy bond's narrow end (a dative bond's donor) at a; `free=True` for a bond drawn at a deliberate length (attach(length=) sets it).
  atom(), attach() and bond() refuse a keyword that is not an atom or bond attribute (TypeError). check() counts a
  dashed or dotted bond as a partial one (a transition state's half bond, an H-bond). A bond between two labels shows
  at least 6 pt of line: a label with no other bond (O-H, H-Cl, Pd-H, C-R¹) is moved out along it at drawing time
  (not one a curly arrow uses); a level bond leaves a label past its superscript (Pd^II-OR). `m.find(a, b)` gives the bond;
  `m[name]` the atom (merge() keeps names and uids unique: a merged atom whose name is taken gets a prime, 8 → "8'");
  `m.nbrs(a)`; `m.unbond(a, b)`; `m.remove(a)`.
- `m.attach(a, angle=None, label="C", order=1, style="plain", length=1.0, name=None, toward=None)`: a new atom on the
  standard outward direction (zigzag, or the exterior bisector on a ring; never into a ring; straight on at an sp
  centre, counting `order`, but bent on a cation's triple bond, which it makes double: N≡O⁺, ArN≡N⁺); a fourth substituent on a chain carbon
  makes a gem pair. `toward=partner` keeps a direction free for an incoming reagent; `deliberate=True` marks an H that
  tidy() keeps. `m.chain(a, angles, labels, orders)` for runs of atoms (labels, orders: lists or {index: value} dicts).
- Rings: `m.ring(n, center, rot=90, labels={i: "O"}, kekule=False)`; `m.ring_out(a, angle, n)` (hanging off a);
  `m.ring_at(a, angle, n)` (a spiro vertex); `m.ring_fuse(a, b, n)` (sharing bond a-b, outside the ring a-b is in, else on the side with more room; `side=1 | -1` for left or right of a->b; a side into the ring a-b is in raises ValueError; a new vertex on an atom of the same ring system is that atom (a bay: phenalene, pyrene), and kekule=True then alternates only the bonds it adds).
  `kekule=True` (all four) alternates as many double bonds as fit: an even ring whatever its labels (a 6-ring O, NH or
  S makes the -ium ion: set its charge), an odd ring leaving one atom out, a heteroatom if there is one (furan,
  pyrrole, imidazole build with labels=); ring_fuse() makes a single shared bond one of a benzo ring's double bonds.
  A 6-ring that cannot alternate all round reads every label: `labels={0: "NH", 3: "CH2"}` is 1,4-dihydropyridine
  (`{0: "O", 3: "CH2"}` 4H-pyran; set `r[3].label = "C"` afterwards for a bare vertex), and a ring built with
  `ring_at()` on a C=O carbon is a pyridone or pyranone (`labels={1: "NH"}`).
  A floating substituent (any ring position, generic schemes): `m.floating(a, b, "R1")`, its bond across the ring edge a-b.
- `from_smiles(smi, align=(i, j, deg), rotate=0, flip=False, labels=None, explicit_h=False, abbrev="auto",
  like=None)`. With no `align`, `rotate`, `flip`, `xy` or `like` the molecule stands in the house pose, the same for any
  spelling of its SMILES: C=O and other end groups up, chains level in zigzag, a ring at the left of its chain, linear
  species level (O=C=O), an amine or OH to the right, a ring N low (pyridine, a dihydropyridine), a sugar's ring O at the
  top with its anomeric carbon on the right, a phosphate chain straight through each P; a curated skeleton as its template has it. A carbon alone beside one
  heteroatom is written out (H₃C–OH, H₃C–Br, H₂C=O, HC≡N). Atom names are RDKit indices (`m[3]`). `align` turns the line from atom i to atom j (a bond, or two
  ends of a chain for a level zigzag) to deg; `align=(i, j, deg, k)` also puts atom k on its left (above it when it
  points right), e.g. a ketone's O up; without k, the better of the two mirror images. `flip` then mirrors left-right. Ring-fusion stereocentres get their H drawn
  straight up or down on a short wedge or hash (the steroid convention) when the drawing is level. `abbrev="auto"` writes NO2, silyl groups, OTf/OTs/OMs, Ts, CF3, Bpin, OLi, MgBr as labels, and PPh2/PCy2/PtBu2 where the phosphine drawn out lays out uneven (BINAP, XPhos, Xantphos; never two of PPh3's; a list may name them); `True` also esters,
  ethers (OMOM, OTHP, OPMB too), Boc and Cbz on N or O, NHBoc, NMe2, CN...; a list picks names, alkyl and acyl ones among them (tBu, iPr,
  Et, Bn, Ac, Bz, Piv, PMB, Cy, MOM, THP; an acyl name contracts only the acyl, so an ester reads O-Ac, two labels bonded: name `"OAc"`, `"OBz"`, `"NHAc"` for AcO, BzO, AcHN), `"NMe"` or `"NBoc"` for a ring N-methyl or N-Boc (the N keeps its ring bonds),
  `"CHO"`, `"COOH"` or `"CO2H"` (an unknown name prints a note; a string other than "auto" raises ValueError); `False`
  draws every atom; an atom named in `labels=` or an isotope is never contracted. `like=other` lays the part shared with a
  drawn Mol out exactly as there, so products match starting materials (a cage stays a cage, a group the product adds
  turned out of it or off another new group, a chain the product extends going on in zigzag, also past a
  label such as CHO). `explicit_h=True` keeps [H] atoms; `explicit_h="CHO"` draws only each aldehyde's H, on its own bond (C(=O)H, as textbooks do; by default it stays implicit). Isotopes become labels (D, T, ^{13}C, ^{18}OH) that to_rdkit,
  to_molfile, formula() and stereo_report() read back. A carbene or nitrene ([CH2], [C], [N]) gets its non-bonding
  pairs drawn: don't add lp() or set radical=False. from_molfile() reads them the same way. Those pairs are the
  carbene's own: copy() keeps them into the next step, and the step that bonds to the carbene (cyclopropanation,
  insertion, an NHC adding to C=O) drops the pair the new bond uses when Mol.bond() makes it; a dative bond the
  carbene donates (`join(C, M, style="dative")`, NHC->Pd) takes its pair too (export and formula() unchanged), and gets it back when unbond() breaks that bond. An ylide's carbanion pair
  is drawn with lp(), as for any carbanion. Every E/Z of the SMILES is kept (trans-cyclooctene); check() names
  a double bond drawn the other way: pin its atoms with `xy=`. The E/Z record belongs to from_smiles()'s own drawing: a
  copy() (a later step) drops it, so a step redrawn with the other geometry on purpose is not flagged. Where CoordGen's
  layout draws an E/Z the other way, crosses a ring system's bonds or labels, sets an NH between two bonds on another
  label, or leaves a one-bond atom within 0.55 BU of an atom it is neither bonded to nor shares a neighbour with,
  from_smiles() takes RDKit's own layout if that is better and its bonds are as even.
- Curated skeletons (`TEMPLATES`): a molecule containing a penam (penicillins: the beta-lactam square upright, S on
  top), a cephem or carbapenem (cephalosporins, imipenem, meropenem; also carbacephems, oxacephems, clavams) in the
  penam's drawing (the beta-lactam square upright with its C=O down-left, the six-ring (cephem) or five-ring
  (carbapenem) on its right with atom 1 on top, the bridgehead H up on a hash), a morphinan (morphine, codeine,
  dextromethorphan: A/B/C flat, the N-bridge and 4,5-ether in perspective, the bridge crossing ring C with the back
  bond broken), a 14-hydroxymorphinan (oxycodone, oxymorphone, naloxone, naltrexone, nalbuphine: the
  epoxymorphinan's rings, the 14-OH on a wedge out to the right, the N-bridge in perspective round it, N up right;
  butorphanol-type, no 4,5-ether: the morphinan's rings with the same 14-OH and N-bridge; matched before the plain
  entries, so morphine and codeine are unchanged), an orvinol (6,14-ethenomorphinan: buprenorphine, etorphine,
  dihydroetorphine, diprenorphine, thevinone: the epoxymorphinan's rings and N, the 6,14-bridge hashed behind ring C,
  the N-bridge crossing in front of it, the C7 side chain down right; matched first), the strychnos ring system (strychnine, brucine: flat, 1 BU bonds),
  a bornane (camphor, borneol, camphorsultam: C7 on top, C2-C3 in front; a 7-azanorbornane, epibatidine, the same with NH on top), a norbornane or norbornene with a five- or
  six-ring fused at C5-C6 (cyclopentadiene's Diels-Alder adducts: the bornane's perspective, the C=C in the hashed back
  bridge, the fused ring below, hashed when endo and wedged when exo; a group on the bridge or bridgeheads leaves
  it to RDKit), a gonane (steroids, aza- and oxa-steroids:
  ring A lower left, C18 and C19 up as wedges), an oleanane (pentacyclic triterpenes: ring A lower left), a lupane (betulin, lupeol, hopanes: the oleanane's stair
  with ring E a pentagon; matched before the gonane), an ergoline (lysergic acid, LSD, ergometrine, ergotamine,
  pergolide, cabergoline: flat, the benzene ring on the left, the pyrrole below it, ring D up on the right with the C8
  group straight up), a pinane (alpha- and beta-pinene, myrtenol, verbenone, nopinone, pinocarvone: the six-ring a hexagon, C6
  its top corner on slightly longer bonds with the methyls a V up, C7 a plain corner inside it (the four-ring a
  rhombus), the bridgeheads' marks wedges to C6; a spiro or fused ring on the flat edge outside, regular; a norpinane
  and the second pinane of Ipc2BH keep RDKit's layout), four linear six-rings (tetracyclines, anthracyclines: a
  straight row of hexagons), a taxane
  (paclitaxel, docetaxel, cabazitaxel, baccatin III on the oxetane template (a 1-dehydroxybaccatin on baccatin_1h), taxadiene on the bare skeleton: ring A
  on the left, ring C and the oxetane on the right, ring B on longer perspective bonds round C15, whose two methyls
  stand inside it as a wedge (upper) and a hash) or a tropane (cocaine, atropine, scopolamine, tropinone: the
  piperidine ring the outline with C3 at the bottom, the N-Me bridge in front on wedges, the C6-C7 bridge behind it
  inside the ring, scopolamine's epoxide O inside the cage under N8; nortropanes (no N-substituent) and trospium (its
  spiro pyrrolidine standing on N8) on the same drawing; a group on C6/C7 other than the epoxide leaves it to RDKit)
  is laid out on the textbook drawing of it, the rest round it (a side chain laid onto C18 flipped or turned to
  check()'s 0.55 BU clear); `xy=` and `like=` take precedence (a `like=` product holding a curated skeleton its
  reference only partly has gets the template fitted onto the shared atoms: scopolamine like= hyoscyamine), `align=`, `rotate=`,
  `flip=` still turn it (flip=True on a bornane brings C7 forward instead). On a template its wedges sit on bonds to non-stereocentres where they can; anywhere, a
  stereocentre whose one wedge would leave its other bonds within 180 deg gets it on a bond that leaves them spread.
- A transition metal with four bonds in no ring (cisplatin, AuCl4⁻, ArPd(Br)L2) is drawn square, bonds 90 deg apart:
  write cis or trans with a square-planar tag, `Cl[Pt@SP1](Cl)([NH3])[NH3]` cis, `@SP2` here trans (a SMILES without one
  has no cis/trans: the layout's order is kept); where squaring would cross bulky ligands (Wilkinson's PPh3s), the
  layout stays as it was. Chelates are left to the layout.
- Bridged and caged polycycles: `from_smiles` uses RDKit's ring-system template where one exists (norbornane,
  adamantane, cubane) and keeps the cage's perspective; wherever two bonds cross, the
  one behind is broken (depth read from a 3D conformer fitted to the drawing; `bond.behind = True` decides it). For any
  other perspective drawing (a slide's twin chair, a sketch) pin the atoms where the picture has them:
  `from_smiles(smi, xy={i: (x, y)})` in BU (y up, 1 BU = one bond of the picture), the rest laid out around them;
  bonds inside the pinned part are drawn plain (the perspective carries the depth; a centre left unmarked keeps the SMILES's tag for to_rdkit, stereo_report() and sdf() until a wedge or bond change there; not E/Z, and molfile/CDXML carry none); `wedges="exo"` keeps the wedges
  of pinned substituents (the OH or OAc on a pinned cage, as a textbook taxol shows them), `wedges=True` keeps all.
  Pins also fix any conformation `align=` cannot (two rotamers at once, a chelating amide): pin the few atoms that
  set it; an unpinned group that lands on a bond is turned into the free sector beside it.
- `from_molfile(path_or_text, labels=None, align=..., contract=True)` keeps a ChemDraw export's own layout (median
  bond scaled to 1 BU, wedges, charges, abbreviations, V3000 stereo flags, isotopes, R# atoms); a 3D (SDF) or 0D file
  is laid out afresh as from_smiles would, keeping its stereo. `to_molfile(m, path=None)` writes the drawing back out
  (V3000 when it has a dative bond: a label it can't read is then a one-atom SUP group with its text).
  to_rdkit/to_molfile expand labels into their atoms: a P or S label takes valence 5 or 4/6 where its bonds fill it
  (PPh3 with =O: Ph3P=O; SF5), and a label's charge goes on its end O or on B (CO2 with charge -1: C(=O)[O-]; SO3⁻; BF3⁻;
  OPO3 with charge -2: OP(=O)([O-])[O-]); a dative bond uses none of its donor's valence (PPh3->Pd exports as PPh3).
  A lone label written round one atom is that ion or molecule: its O's and halides on the atom, H's typed before it
  on O's, charged O's as the charge takes, the rest oxo (NO3⁻ is [O-][N+](=O)[O-], HSO4⁻, HCO3⁻, ClO4⁻, SO4²⁻, BF4⁻,
  PF6⁻, NO2⁺, HNO3, SO3, CO2; metal centres: MnO4⁻, CrO4²⁻, OsO4, TiCl4); a lone O fills its atom with a triple bond
  (CO is [C-]#[O+], NO⁺ N#[O+]), and with no H typed an atom left short is a radical (CO2⁻, SO3⁻, NO, CF3, NO2); an
  alkali metal before an anion is the salt (LiAlH4, NaBH4, Na2CO3); a lone ion typed leftwards reads anchor-first
  (H3O⁺, TfO⁻, AcO⁻, MeO⁻, Me4N⁺). A bracketed repeat is a chain ((CH2)3OH, (CH2)2CO2Me, CH2(CH2)2OH, (CF2)2CF3);
  a B or Al label taking a dative bond exports as the borate (R3N->BF3: R3N⁺–B⁻F3; the CDXML keeps the dative bond).
  A Newman projection's back carbon is an atom in every export (butane, not ethane + methane).
  Drawn, a lone ion's charge goes after the formula (MeO⊖, NMe4⊕, BF4⊖, MgBr⊕, Base⊖), but one typed with its C, N, O,
  S or P first and a group after it sits by that atom, as textbooks write it (⊖OMe, ⊖OR, ⊖CN).
- `from_cdxml(path_or_text, **kw)` → a list of Mols, one per structure in a ChemDraw document, in its order (1.2.1):
  RDKit reads it, each passes through from_molfile (kw: labels=, align=, contract=...), so layout, wedges, charges and
  labels are kept; a ChemDraw abbreviation node (CO2Me, NHAc) is kept as one label. Molecules only: arrows, text,
  brackets and scheme layout are not read (whole reactions: roadmap). η-bonded metal complexes come through as their
  atoms and may need tidying. ValueError for no readable structure.
- Labels: write them as read (OMe, CO2Me, NHBoc, tBu, t-Bu or Bu-t, R1, Ar); anchoring, flipping (MeO/OMe), subscripts and italic
  prefixes are automatic. Rich text anywhere: `<i>`, `<b>`, `<c=#E8261A>..</c>` (a colour: one word of the
  conditions, the first line of a caption), `_{}`, `^{}`. Abbreviations are single atoms. A metal
  written after its ligands (L2Pd, LnNi^{II}, (PPh3)4Pd^0, L2(Ph)PdII) is anchored on the metal; EtOH, iPr2NEt and
  LnPdX on the atom in the middle; an S, P or Se oxo (Ph2PO, Ph2P(O), PhSO, MeSeO) is read as the oxo and drawn
  P(O)Ph2 / Ph2P(O), never as an ester (POPh2, POMe2); NC on the right of a bond is an isocyanide (write CN for a cyano group there), NCS
  an isothiocyanate (write SCN for a thiocyanate); N2+ a diazonium (ArN₂⁺); an oxidation state in brackets stays after its
  metal read either way (Ni(II), ClPd(II), L2Pd(0)); a mass number before an element is an isotope (13CH3, 18OH), a
  smaller number a coefficient (2NaCl); a sign typed at the end (NMe3+) draws as a superscript, and formula(),
  to_rdkit() and save_cdxml() count it (also where the label is stored with it mid-label: Et3NH+) when the atom has no `.charge`, but check() asks for `.charge` on a bonded atom;
  `\Nuc` prints a label exactly as typed; `a.ldir = "left"` (or "right", "up", "down") sets the side a label's
  other letters take when the automatic one collides (CO2H read as HO2C beside an N-H). A locant can be coloured:
  `a.number = "<c=#00897B>3</c>"`.
- Stereo: `m.stereo(centre, other, "wedge" | "hash" | "wavy" | "bold")`, narrow end on the centre (`"plain"` clears it;
  another kind raises ValueError);
  `stereo_report(m)` reads R/S and E/Z back, labels counted as the atoms they stand for (OTBS, CH2OH, CO2Bn); R counts
  as an alkyl group and X as a halogen, and a descriptor that depends on which is `?`. A stereocentre drawn with no
  wedge or hash prints `=unspecified` and is listed under the key `unspecified` (only when there is one); cumulated
  double bonds (allene, azide) get no E/Z. `m.flip()` mirrors but keeps
  configurations (it swaps wedges, not a perspective ring's), lone pairs, pinned marks and label sides going with the
  atoms; `m.rotate()` turns them too.
- Charges and electrons: `a.charge = -1` (a whole number); `a.radical = True`; `a.lp()` adds a lone pair (dots only where you add
  them; `a.add_lps(n)`; a pair an arrow leaves turns to the arrow's way; of two places equally near, either side of
  its own bond the arrow goes into, it takes the side where the bond's far atom leaves the arrow room to come in (never
  inside a bond angle under 180 deg while a wider side is free), then the one nearer straight up); `a.partial = "+"` (δ+) or `"-"` (None clears it; another value raises ValueError); `a.number = 3` (a locant); `a.charge_at = deg` pins a charge (or,
  with no charge, a δ); `a.ambi = True` the + − of a carbene (empty p, filled sp2; net charge 0).
- Colour: `m.color("#1F4FD1", atoms)` colours a fragment (labels, bonds, marks) through every later step;
  `m.highlight("C=O", c="#E8261A", every=True)` colours what a SMARTS pattern matches (its atoms and the bonds between
  them; a condensed label whole when any atom it stands for matches; aromatic bonds match `:`, not `=`), returns the
  atoms; no match or an unreadable pattern is a ValueError;
  `bond.color = "#E8261A"` one bond (a bond formed, highlighted); `a.color` one atom. `Style(hetero=True)` colours
  heteroatom labels.
- Shapes: `m.chair()` → (atoms, axial angles, equatorial angles), drawn with depth (a crossing axial bond breaks the bond behind); `m.chair_flip()` (atom 0 at lower left, 3 at upper right; flipped: 0 upper left, 3 lower right, 1 and 2 in front), `m.newman(front, back, front_rot=90, back_rot=30, dihedral=None)` → (front C, back C, front
  atoms, back atoms), three labels a side (None: a bare bond); `dihedral=` the angle from the first front to the first back group, degrees (clockwise) or "anti", "gauche", "eclipsed", "fully eclipsed", in place of back_rot; eclipsed (back_rot = front_rot, mod 120), the back
  bonds are turned 25-40 deg so both sets show, at the staggered size; a near-eclipsed back_rot (1-29 deg off) keeps
  its turn, so labelled front bonds lengthen (to 1.9 BU) where it crowds them: give exact eclipse for the compact one. Its C-C bond, end on, is not drawn but takes curly arrows:
  `S.curly((back, H), (front, back))` draws an E2. Metals `m.ligate(M, "sqpl" | "sqplx" | "oct" |
  "tbp" | "tet" | "lin" | "bent", N="PPh3", ...)`, `m.bridge(a, b, k, away=M)` (chelates: bulging away from M, else to
  the roomier side), `m.eta(M, atoms)`, `m.sandwich("Fe", n=5, bend=)`, `m.persp_ring(...)`, `m.deloc(atoms, charge)`
  (Cp⁻, allyl as one hybrid; a ring's bonds become single; to_rdkit/to_molfile write a ring as a Kekulé form, its charge
  on one atom and a neutral odd ring's left-out carbon as a radical, so sandwich("Fe") exports C10H10Fe, as formula() counts).
- `m.numbered(start=1)`: a copy with every visible atom numbered, as a reference drawing for a step list; `m.num(k)` is atom
  k in that molecule and in every step copied from it. `m.map(k)`: the atom with SMILES map number k (`[OH-:1]`; a mapped `[H:3]` is drawn, other H stay implicit) in
  the molecule and every step copied or merged from it (not drawn; the layout is the unmapped SMILES's; a number on two
  atoms, or on none, is a KeyError). `m.copy()` drops lone pairs drawn with lp() (they belong to
  their step) but keeps a carbene's or nitrene's own pairs from from_smiles()/from_molfile(); `keep_lps=True` keeps
  all. `m.move(dx, dy)`, `m.rotate(deg)`, `m.center()`.

## Mechanisms

- `S.mechanism(species, *steps, labels=None, width_cm=16, row_gap=1.3)`: the whole mechanism from its curly arrows.
  `species`: one SMILES, species separated by ".", the substrate first, a map number on every atom an arrow uses
  (`"O=[C:1]=[O:2].[OH2:3].[OH2:4]"`: a second water for the proton transfers, unless one released is used). Each step a
  string of arrows separated by ";", or `(arrows, "text below its reaction arrow")`, or `(arrows, dict(above=, below=,
  kind=))`. An arrow is tail>head:
  `3>1` atom 3's lone pair onto atom 1 (a new bond, or one order more on a bond 3-1) | `1=2>2` the electrons of bond 1-2 onto
  atom 2 (`-`, `=`, `#` read alike) | `2>2-1` a lone pair into the bond 2-1 | `1=2>2-3` a π bond into 2-3 | `2=1>5` a π
  bond attacking 5: the atom next to `>` makes the bond | `H4` an H on atom 4 (the same one all through a step): `5>H4;
  H4-4>4`, `H1-1>1-2` (E2, rearomatisation) | `~>` a fishhook: `2~>2-H1; 1-H1~>2-H1; 1-H1~>1`. A metal-carbon or B-H bond gives
  its electrons to the C or H whichever way it is written. A ring's Kekulé form is turned to suit the first arrow that uses it.
  Steps joined by `kind="<->"` are resonance forms, bracketed. `labels={5: "R"}` renames a numbered atom.
  The engine draws: H atoms only in the step where an arrow uses them (all of an O's then: H–O–H, never H–OH), in the label
  otherwise; the pair an arrow uses, both on a neutral O, S or Se; a small reagent in line with its arrow; a larger partner
  beside the substrate and level with it, in its own pose or the mirror image, reacting end nearest (left where the arrow
  puts it, above or below, when nothing beside is clear); a concerted ring round that ring, the diene left; what leaves after "+", formulas
  condensed. Returns the row's items (`its[0]` the first step, `its[-1]` the last product; `m.map(k)` finds an atom), to
  caption, wedge or adjust before save(); `width_cm=None` lays nothing out: pass them to row() or flow() yourself.
  ValueError: an octet passed, a pair or bond that isn't there, a species no arrow uses, a step without the substrate, a ring
  closure left to you (one end of a chain attacking the other, stereochemistry drawn anywhere in the step, an E alkene that
  the ring would show Z, a bridged product: by hand, below, and example 11). PPh3 is drawn as a label here and in `S.scheme`. Wittig, from the ylene (the drawn form):
  `"C[C:1](C)=[O:2].[CH2:3]=[P:4](c1ccccc1)(c1ccccc1)c1ccccc1"`, `"4=3>1; 1=2>4"`, `"4-3>3-1; 2-1>2-4"`; from the ylide, `"3>1; 1=2>2"`, `"2>4"`, then the same.
- By hand, one Mol per step: `nxt = prev.copy()` then edit; atoms keep uid and position. `Scene.continuity(*steps)` lists any
  that wander (moves by join(), swing(), transfer(), dock() and the placing helpers are deliberate) and steps that share
  no atoms. A Mol belongs to one Scene: give another Scene `m.copy(keep_lps=True)`, which keeps its lone pairs
  (the same Mol raises ValueError).
- Reagents: `hydroxide()`, `water()`, `hydronium()`, `alkoxide("Et")`, `halide("Br")`, `amine("Et3N")`,
  `acid("Cl")` (key atom: its H; hydronium()'s `.key` is the H it gives, `.o` its O; water()'s `.key` its O, `.h` an H), `base("B" | "Base" | "Nu", charge=-1)` (a generic B:⁻, `.key`); `m.merge(other)`
  takes any Mol in. A stock reagent goes into one molecule: make one for each (a later step uses its own atom,
  `s2[oh.key]`); one already merged elsewhere raises ValueError.
- Placing partners (the added species moves): `m.deprotonate(base, H)` (in line with X-H, 2.0 BU beyond H);
  `m.protonate(H, acceptor)` (H: the acid's H atom, a D or T included ([2H]O[2H], [3H]Cl from SMILES), or a reagent
  Mol: water() gives its `.h`, a hand-built acid its one O-H or N-H proton; anything else is refused; a crowded spot turns
  up to 60 deg, as for deprotonate()); `m.attack(nu, E)` (SN2: straight anti to a leaving group, the better one of two (CHFClBr: Br); Bürgi–Dunitz
  to C=O; always where its arrow can run straight in, clear of other groups); `m.dock(atom, target, angle, dist)` for
  anything else (an atom of another Mol is merged in, its molecule moving with it). Partners in one molecule raise
  ValueError (transfer() moves a proton within one). A salt's counter-ion (NaOEt's Na⁺) moves with its ion.
- Bond changes: `m.join(a, b, style=)` (a bond between fragments on standard angles, drawn a→b: `m.join(donor,
  acceptor, style="dative")`; two atoms of one fragment raise ValueError: a ring closure is built product first, see
  swing()); `m.release(atom, partner)` (break, and
  return the leaving fragment as its own Mol; a ring bond raises ValueError: unbond() it (unbond() of a stereocentre's bond plus join() of the nucleophile, either order, draws inversion; a three- or four-ring opened, or a fusion bond broken, has its bonds spread or the merged ring redrawn regular, up to 8 atoms; attach() of the leaving group after unbond() at a ring stereocentre draws a ring-closing SN2's reactant inverted: swing() the chain out first); join() before release() works too, release() then join() is cleanest when the nucleophile is the larger fragment; a leaving group on the centre's
  wedge or hash puts the nucleophile join()ed to that centre in the same step on the other face, inverted: hashed where
  the group was on a ring, wedged on the Walden line in a chain; a later step's join() (an SN1) gets a plain bond; check() notes a wedge or hash still on the planar cation or radical); `bond`/`unbond`, `split(atom)`, `transfer(H, new_parent, angle)` (it and unbond() leave the
  old centre as drawn: where that leaves a T, `m.merge(m.release(H, C)); m.join(base, H)` redraws it; check() says so),
  `remove_frag(atom)`, `swing(atom, pivot, deg)` (open a ring for a ring-forming step: build the product, copy, break,
  swing; a branch in a ring through the pivot raises ValueError). Finish with `tidy()` (folds unused explicit H into OH, NH labels and a lone
  conjugate acid, EtO-H to EtOH, DO-H to HOD, leaving any atom a curly arrow of this step
  uses; check()'s note asking for tidy() names only H atoms it would fold; `carbon=True` also makes spare C-H
  atoms implicit, e.g. a protonated formaldehyde once it is a CH2 in a chain). `unfold(atom)` is the reverse for one
  label (OH → O-H, NH2 → N with two H) when a step needs those bonds. Breaking the bond to one of a gem pair on a ring
  or chain carbon returns the other substituent to the exterior bisector.
- Curly arrows: `S.curly(src, dst)`, `S.fish(src, dst)`; src `atom.lp()`, `(a, b)` or `Mid(a, b)` (a bond's
  electrons), an atom (anion, radical: the arrow leaves its mark) or a point `(x, y)`;
  dst an atom (intermolecular attack: the electrophile), `(a, b)`, or `Mid(a, b)` (a bond forming in
  a concerted step; onto a bond already drawn solid it ends beside it, as `(a, b)`), or a point `(x, y)` in BU for a free end (an arrow drawn wrong on purpose; check() reports it).
  Anything else, or an arrow onto its own atom or bond, raises ValueError, as save() does for an atom not in this
  Scene. A bond's electrons onto an atom bonded to one end of it, `S.curly((C2, R), C1)`, is a 1,2-shift:
  R moves to C1 with them (validate() replays it so; `Mid(R, C1)` says the same); if another arrow takes R (a base
  removing that H), they stay and make the C1=C2 bond (E1 drawn onto the cation). Either way it is drawn as textbooks
  draw it, a short arc from the middle of the C2-R bond onto C1, not into the cramped middle of the forming R-C1 bond. A pi bond onto another atom bonds
  the end the next step bonds to it (the nearer end if that does not tell). Such arrows, and a bond's electrons
  onto its own atom, curl over the outside, leaning away from where they turn back to. Placement is automatic; only if
  `check()` complains, steer with `side="left" | "right"` (the way it bulges),
  `bend=deg` (the total turn, 0-360; check() notes when no clean placement comes within 30 deg), or move the partner.
  Unasked, a clean placement turning less than 225 deg is preferred to a loop (Scene.LOOP_TURN). check() names an arrow
  drawn from one structure across a reaction arrow into the next step's: put the partners in one step (attack(), dock(), '+').
  `color=` for a coloured arrow; `dashed=True` for a step that does not happen
  (or a minor pathway).
- Where curly arrows start and end (house convention, after Clayden and common teaching practice; the engine places
  arrows by it). "Middle" is the middle of the bond's drawn line, as
  the reader sees it, not of the atom-to-atom distance (a label, or a centred C=O where the line stops at its near line, shortens it at that end):
  - Tail on a bond (a bond's electrons moving: onto an atom, into the next bond, to a new partner): from the middle of
    the bond, leaving it at right angles; on a double bond, beside the pair of lines at their middle.
  - Tail from a lone pair: from the pair, along its axis (an automatic pair turns to a free side of its atom); from an
    anion or radical given as an atom, from its charge or dot.
  - Head onto an atom (the electrons end as a lone pair there, or an attack makes a new bond to it): pointing at the
    atom, stopping just short of its label or vertex.
  - Head into a bond (a lone pair or a neighbouring bond's electrons making it double): at the middle of that bond,
    coming in from the side.
  - A bond formed by two arrows at once (a radical pair, a concerted step): the heads meet nose to nose at its middle.
  - Fishhooks follow the same rules; homolysis is two fishhooks from the middle of the bond, one to each atom, drawn
    as mirror-image arches on one side (above a level bond, else the clearer side, or the other side when no clean
    pair fits; side= or bend= on one sets both: the same side of the bond, the same turn). The two are placed together, the same whichever is written first;
    where they share the middle they part as a V.
    check() flags a homolysis pair on opposite sides or unlike, and any curly arrow turning more than 225 deg.
  - Short arrows (a lone pair into its own C-O bond, a C=O onto its own O, a bond into the next one) keep their ends at
    the middles and curl round further instead of sliding towards an atom.
  - Where a middle is blocked (a crossing bond, a label, another arrow), the end moves along the bond only as far as it
    must; like bonds in one figure get like placement.
- Cyclic transition states: build the ring with `m.ring()`, forming and breaking bonds `style="dot"` or `"dash"`;
  `S.brackets([ts], charge="‡")`. The arrows of a cyclic array keep to one side of the ring and turn with the flow
  round it (a 4-centre array has room inside for one: the other runs outside); arrows that are rotated copies of each
  other (benzene's Kekulé arrows) are drawn alike. `count=2` (or `"n"`) sets a subscript at the lower right: a dimer [ ]₂, a polymer;
  the structure's captions go under the brackets, and rows space neighbours from the brackets.
- Bookkeeping: `S.validate(step_k, step_k1)` (each step a Mol, a list of them, or row items without the '+' and arrows)
  replays the arrows and compares bonds, charges and radicals (fix the
  chemistry until `validate: OK`); it reports steps it cannot compare (build each from the last with copy(), and
  split() a by-product off it) and arrows with a free end. A lone pair given to an acceptor that the next step draws as a
  dative bond (`join(donor, acceptor, style="dative")`) makes no charges, and the adduct falling apart takes none back. `S.balance(before, after)` flags atoms gained or lost that no arrow text mentions (conditions and branch() labels; a reagent
  taken in and a by-product given off together count: MeOH above, −H2O below an esterification).
- Chemistry in check() (no call needed): per step (the structures its arrows join), the next step being the structures
  past the reaction arrow pointing away from it in its row()/flow()/via= (an equilibrium read left to right; hand-placed:
  later structures sharing its atoms). Issues: arrow source with no electrons (bare H+, C+), atom over octet/duet after the
  arrows (next step drawn) or saturated sink with nothing to give up (none drawn; H sinks exempt), bond losing more pairs
  than it has, odd fishhook count per bond, validate()-style bond/charge/radical mismatches with the next step, total
  charge changing with the same atoms, SN2 (Nu arrow, from a lone pair or a pi bond, to sp3 C + C-LG bond arrow to LG) shown with retention when wedges
  are drawn on C in both steps (`_handed`), and a cycle's `branch(kind="step")` name vs its two stations' oxidation
  states (`_oxstate`: Pd^0, Pd^{II}, Pd(II), Pd⁰, also after a group: ArPd^{II}X, LPd(0); one metal and one state per station, else skipped; `_step_dox`: OA/RE/
  TM/ligand exchange/insertion/β-H elimination/coordination), and a hand-entered `S.profile()` point of kind "ts" lying
  below a neighbour (profile_calc reports its own); a cycle station Mol (`_metal_count`: one d-block metal, its label
  only the metal, ox state and optional L_k; dative or C=N/C=O/pyridine donor 2 e, X 1 e incl. GROUPS abbreviations and
  Ar/R/X, eta-n n e; dashed/bridging/unread ligand: skipped) over 18 e, or with more X (+charge) than its written state
  (fewer is allowed: ligands left out); E2 (`_geometry`: base arrow to an explicit H from another fragment, (Ca,H) to
  Ca-Cb, (Cb,LG) to LG) not anti-periplanar: Newman (end-on bond) angle < 150 deg, chair with H or LG not axial, or
  wedge/hash on both on one side of Ca-Cb (issue in a ring, note on a chain); otherwise on a chain (`_e2_alkene`) the
  C=C of the next step drawn with the wrong cis/trans for the anti-periplanar loss from the two centres as drawn
  (both wedged/hashed, or a Newman projection); a C=C whose two carbons gain bonds in one
  step from one reagent fragment (an arrow must come back to the C=C, so Br2 drawn as one attack is exempt; the reagent's H
  may be undrawn), its new groups on opposite faces of the C=C as drawn (`_face`: rings, chains, epoxides, cycloadducts);
  `_sn2`: Nu from another molecule and LG leaving in one step at a C=C/aromatic or tertiary C, or HO-/RO- leaving sp3 C with
  only a Nu or nothing driving it (exempt: ring O, an O picking up H, acyl/sulfonyl O, E1cB, a base taking a beta H). Notes
  ("chemistry notes"): fragments gone/new with no arrow
  and not written on a reaction arrow (formulas_in), H+ shorthand (protons folded into labels with no arrow and no H+/H3O+
  text); a scheme arrow with reagents written (text, branch "in", text items left of it) whose product (the structure
  next to it only) holds a non-H element its left side and reagents don't (`_supply`: formulas, `_REAGENT_EL`
  acronyms, `_CONDITIONS` words; conditions alone are a bare arrow; any generic, bold label or unread name skips the step; steps with curly arrows are the
  mechanism rules'); a cycle whose "out" branches hold an element its "in" branches, feeds and stations (read
  leniently) don't. Skipped: stages with an arrow touching a metal ([M], Pd, MgBr...), dashed arrows, free ends, `->>`, `-/->`, `=>`,
  the same structure drawn again, messages at or next to a metal; later checks in a stage after a source/octet fault.
  `S.partial(*steps)`: skip those steps' comparisons with the steps either side (a by-product left out of a product: mark the product) and the octet count at their arrows' ends. `S.override(*steps)`: drop every chemistry finding on
  those steps (Mols of the step or its next one); `S.override()`: the whole figure; `S.override(c)` with what `S.cycle()`/`S.profile()` returned: that cycle's or
  profile's findings only; check() prints the silenced count.
  `S.findings` (after check()): dicts severity ("issue"/"note"), text, step (Mols), atoms, arrows (Curly), for
  highlighting (drawing faults, such as an arrow from a bonded H, are only in check()'s returned list and override() does not silence them). `formula(ms, only=uids)` counts only those atoms.

## Arrows, text and layout

- `S.arrow(above=None, below=None, kind="->", length=None, step=None, dashed=False, vertical=False)`: kinds `->`,
  `<-`, `<=>` (equilibrium; `<=>>`, `<<=>` unequal), `<->` (resonance), `=>`, `<=` (retrosynthesis), `-/->` and
  `<-/-` (no reaction), `->>` (several steps);
  `dashed=True` for a step that does not happen or is only proposed; any kind can be vertical. above/below take a string ("\n" between lines), a
  list of lines, a Mol (a reagent drawn as a structure) or a list mixing them: `above=[catalyst, "(5 mol%)"]`; the arrow
  grows to fit, vertical ones too. `step=n` puts a circled step number on the arrow. `S.branch(arrow, label,
  kind="out")` curves a by-product (text or Mol) out of a horizontal arrow, `kind="in"` a co-reagent into it, on the
  side its text leaves free (`side=`, `at=` to choose), clear of that text; several stand side by side. A vertical arrow sets what it
  carries to its right (a structure, or one side alone, centred on it); `split=True` puts above= on its left and
  below= on its right (a reagent structure on one side, the base and solvent on the other).
- Text typography is automatic, inside <i>, <b> and beside markup too: H2O → H₂O, CH2Cl2, Pd(PPh3)4, LnPd(0), SN2 →
  S_N2 (SRN1, AdE2 as S_RN1, Ad_E2), C6H4-p-OMe with an italic p, Na+ −OEt with the anion's minus raised, pKa′, N3- (azide), Et3N.HCl, ⊕ ⊖ as circled charges (raised when glued to a formula: H3O⊕), a colon against
  a symbol (B:, :NEt3, Nu:−) as lone-pair dots, not after a solvent (THF:) or before a value (R: Me); X2 and FeX3 are
  halogen counts unless the text numbers them (X1, X2 = Cl); numbers, temperatures, equiv. and percentages stay as written. `\word`
  keeps a word literal. Symbols, not words: Δ, hν, −78 °C, ‡, δ+.
- `S.caption(mol, text, color=None)` under a structure; `S.caption([m1, m2], text)` one caption under several (a row
  item, `r1[0]`, stands for its structures; the whole list row() returned does not).
  Declare before layout (check() names a late one where it crowds). Several captions on one structure stack in the order written (a bold number, then the yield);
  a caption under several goes below their own; neighbouring captions in a row keep 1 BU apart. `side="above"` sets a
  heading over the structure; `highlight="#FFFC79"` a fill behind a caption (also `S.text(..., highlight=)`).
  `S.frame(items, label="A")` draws a box round laid-out items (an equation on an exam page; declare it before the
  next row()); `S.frame(size=(w, h),
  at=(x, y), label="B")` an empty answer box. `S.text(s, at)` free text; `S.plus()`; `S.ring_text(ring_atoms, "A")` a letter in a ring.
  A leading multiple in conditions ("2xLDA") prints as 2×.
- `S.row([...], gap=None)`: left to right, structures centred on the arrow line. `S.row(items, under=earlier_items,
  align="center" | "left" | "right", row_gap=1.3)`: a second row of products beneath the first. `align="arrow"` (with
  y= or under=): the row's reaction arrow starts at the same x as those of the earlier rows given align="arrow", one
  column per Scene (rows only move right to line up), as the steps of a radical chain are set one under another. A scheme that turns a
  corner and snakes back: `r1 = S.row([...])`, then `S.row([product, S.arrow(kind="<-"), intermediate], under=r1,
  via=S.arrow(vertical=True))` (the vertical arrow runs down from r1's last item; via= needs under=). `S.flow([...], width_cm=16)` wraps
  at arrows, never ending a row with one. `S.place(item, at)`.
- Schemes: `S.scheme(species, conditions, species, ..., width_cm=16, row_gap=1.3)`. Species: SMILES, `(SMILES, "caption")`,
  a drawn Mol (it keeps its pose and the rest follow it), `S.text()`, or a list of these joined by "+". Conditions: a
  string or list of lines (above the arrow), `(above, below)` with None for neither, or a dict of arrow() options
  (`dict(above="H^+", kind="<=>")`). A list alone as conditions is lines above. The structure with the most rings (then atoms)
  stands in the house pose and the others are drawn like= the one they share most with. Returns the row's items; laid out by flow().
- Substrate-scope tables: `S.scope(entries, core=None, like=None, cols=None, width_cm=16, color=None, under=None,
  footnote=None, abbrev=True)` draws one product per entry in a grid, its bold number and results line under it
  ("85%, 94% ee"). entries: a CSV path, CSV text or a list of dicts (tab- or semicolon-separated text too, as Excel
  pastes or saves it, a semicolon file's 85,5 read as 85.5; blank rows skipped); columns `no`, `R1`, `R2` ... (`R`,
  `Ar` or `X` for a core with one site), `smiles` (the whole product instead), `yield`, `ee`, `er`, `dr`, `note`, `group`;
  headers match without case or units ("Yield (%)"); a bare number is a yield or ee in %, a ratio an er or dr; a
  footnote marker at the end of a value goes after its unit (`76^{b}` → 76%ᵇ; also as a spreadsheet keeps it: 76b, 76ᵇ,
  76[b], 5:1b); with both a Product (compound) and an Entry column, the compound is the number. `group` (or `section`): each run of
  entries with one value starts on a new row under that value as a bold heading, flush left ("Aryl ketones"). `core` is SMILES
  with `[*:1]`, `[*:2]` at the R sites (one site may be `*`); an R value is a label (OMe, CO2Et, tBu, Bpin), a
  scope-table aryl (4-MeOC6H4, 3-BrC6H4, 3,5-(CF3)2C6H3, 4-(MeO2C)C6H4), a name (Ph, Bn, 1-/2-naphthyl, 2-/3-thienyl,
  2-/3-furyl, 2-/3-/4-pyridyl, 3-indolyl, cPr, Cy, vinyl), H, or SMILES with `*`; quote a CSV field with commas
  ("3,5-(CF3)2C6H3"); a ring position (4-OMe) is not an R value: make the aryl the R (4-MeOC6H4) or use a smiles column. Each product is laid out `like=` the core (or a drawn product; of the ways a symmetric part fits, the one putting groups where the drawing has groups, or on its ring, wins; a
  floating R's ring counts as having groups),
  the shared part level across each row and each cell centred in equal columns (as many as fit width_cm, rows kept
  even; `cols=` to fix); with no core, the part all products share is found by MCS. `color=` draws what varies (and
  the bond attaching it) in that colour; `under=` the general scheme's row(): the table goes beneath it, centred;
  `footnote=` (conditions, how yields and ee were found, the ^{b} notes) is wrapped to the table's width in smaller
  type, a number kept with its unit. Returns the
  rows. `scope_product(core, {"R1": "4-FC6H4"})` gives one product's SMILES (stereo kept), `scope_values(entry)` its
  results line.
- Cycles: `cyc = S.cycle([species, ...], radius=4)` (the first at the top, the rest clockwise, evenly) or `[(species, deg), ...]`, `S.branch(cyc, i, "label", kind="in" | "out", at=)`; the
  label may be a structure (a Mol drawn at the branch's end). `kind="step"` names arc i's step beside it ("oxidative
  addition"); `kind="feed"` is a straight arrow from outside into station i (`note="activation"` beside it). The
  radius grows past `radius=` as the stations, branches and step names need.
- Energy profiles: `S.profile([(label, G), ...], style="curve", deltas=[(0, 1), (0, -1)], height=6.0, unit="kJ mol^{−1}",
  ylabel=None, xlabel="reaction coordinate", path2=None, deltas2=(), scale=None, quantity="G", numbers=True)`, points in reaction order, G in
  `unit`. No energies known: leave G out of every point, `S.profile(["reactants", "TS1", "intermediate", "TS2", "products"])`
  (minimum and TS alternate; `(label, "ts")`, `(label, "min")` to say otherwise): the textbook sketch, downhill, the first
  barrier the highest, ΔG‡ and ΔG° marked without values; `path2` the same way (`[None, "TS_{cat}", None]` lower; with a
  product of its own, a higher barrier to a lower product: thermodynamic against kinetic). A different shape (uphill, a later
  step rate-determining): give heights and `numbers=False`. `deltas=[]` leaves the arrows out. label: text, a Mol (a transition state's gets brackets with ‡) or None. A point higher than both neighbours
  is a TS; `(label, G, "ts")` or `"min"` overrides (needed for a TS at either end). `style="curve"`: the textbook curve,
  one stroke with a short flat at each level (y axis *G*); `"levels"`: bold bars joined by dashed links, each G printed
  by its bar (y axis ΔG with the unit). TS labels go above their level, minima below. `deltas`: (i, j) draws a
  double-headed arrow between the two levels with dashed guides, labelled Δ*G*‡ when either point is a TS, else Δ*G*°,
  with the difference (a barrier is G(TS) − G(minimum) whichever end comes first; between two TSs ΔΔG‡, j − i;
  every value to the most decimals any point is given with, at most 2: 90.5 and -12.25 print 90.50 and −12.25; the unit after it only when the axis has none: curve style without scale);
  (i, j, text) sets the label. Heads point in from outside when the levels are too close. Guides keep the same small gap
  (along themselves) from every line they meet, where they start and where they cross, and end on the arrow tip; dashes start and end whole.
  `path2`: a second pathway in grey on the same axes, one entry per point, None where it runs through the main point,
  else (label, G[, kind]): `path2=[None, ("TS_{cat}", 55), None]` (catalysed), `[None, ("TS2", 80), ("thermo", -45)]`
  (kinetic vs thermodynamic); `"skip"` where it has no point, so it runs on to its next one (not at either end):
  SN1 against SN2 on one set of axes, `path2=[None, "skip", ("S_N2 TS", 95), "skip", None]` under the main path's
  R, TS1, intermediate, TS2, P; its text grey; where both paths have a point the labels go apart (curve) or stack past
  the outer bar (levels), each on its own side when one is a TS and the other a minimum. `deltas2` index path2 the same way (grey arrows). `scale=True` (a round step) or a step in
  `unit`: a numbered energy axis, ticks out to the left, the unit on the axis. The spacing grows until labels, lines
  and arrows stand clear (a gap at most 4x its start); check() names a crowded label or an arrow with no clean place
  (raise `height=`; an arrow the spacing can't place stands in its own column past another arrow and its label, else where its guides run through the fewest labels: give that value in a caption). The profile stands with its first point at x = 0 and its lowest level at y = 0 (BU): put other
  items round it with row(y=) or place() (check() names a structure the profile runs into). quantity="H" or "E" puts H or E on the axis and in the arrow labels (ΔH‡, ΔH°;
  ΔE‡, ΔE).
- From quantum-chemistry output: `S.profile_calc(points, energy="G", ref=0, unit="kJ", standard_state=None,
  decimals=1, path2=None, **profile_kw)`. points: `(label, files)` or `(label, files, "ts" | "min")`; files: a path, a
  `read_calc()` result, or a list of them summed (every species present at that stage, so each point has the same
  atoms). label None: "TS"/"TS1"... for a TS, else the formulas with charges ("F^{−} + CH_{3}Cl"). energy "G" | "H" |
  "E" (the axis and arrow symbols follow: ΔH‡, ΔE), relative to point `ref`, unit "kJ" | "kcal", rounded to
  `decimals`. standard_state="1 M" adds RT ln(RT/P°) (7.9 kJ mol⁻¹ at 298 K) per species to G. path2 as in profile()
  but with files, zeroed on the main path's ref. Kinds: from the imaginary frequencies (1 → ts, 0 → min) unless given;
  modes smaller than 50i cm⁻¹ (noise, a loose optimisation) don't count, and check() names them.
  check() lists: a job not terminated normally (ORCA: also an optimisation that did not converge); a TS without exactly
  one imaginary frequency, a minimum with any, a higher-order saddle; atoms or total charge differing from the
  reference; mixed programs, temperatures, pressures or (Gaussian) levels; a submerged TS (below a neighbour: a
  complex is missing); solvent-model G at 1 atm with a changing species count; a later job in a file left unused.
  pf["calc"] holds the energies drawn. `calc_energies(points, ...)` gives `(rows, issues, ref)` without drawing.
- `read_calc(path, sp=None)` → `Calc`: .E .H .G (hartree; H, G None without frequencies), .imag (cm⁻¹, negative; None
  without frequencies), .normal, .T (K), .P (atm), .charge, .atoms {el: n}, .program, .level ("PBE1PBE/def2SVP",
  Gaussian only; "sp//freq" with sp=), .solvent, .notes, .name. Gaussian: G, H from the thermochemistry ("Sum of
  electronic and thermal Free Energies"), E = G − the Gibbs correction (so MP2 freq jobs work), frequencies from the
  last "Harmonic frequencies" block; a file's final energy (for sp=) is the counterpoise-corrected one, CCSD(T), a
  double hybrid, MP2, else SCF, and other correlated energies (QCISD, MP4, CCSD) raise. ORCA: "Final Gibbs free
  energy", "Total Enthalpy", "Electronic energy" (the last temperature of a %freq Temp list, noted), the last
  VIBRATIONAL FREQUENCIES block; final energy "FINAL SINGLE POINT ENERGY". sp= must be the same
  molecule (formula). Other programs raise ValueError (cclib 1.8.1 was tried: it fails on ORCA 6.1 and returns Q-Chem's
  thermal corrections as total H and G).
- `S.orbital(atom, "p" | "s" | "lobe", angle, shade=None | "up" | "down", electrons=0 | 1 | 2, size=, color=, label=)`
  (anything else raises ValueError): `size=1.6` for the larger
  coefficient of a polarised pi bond, `color=` for the outline (a shaded lobe takes a light tint of it). `shade="up"`
  shades the lobe along angle (an s sphere: shaded), `"down"` the other (an s sphere: white), so phases show; a
  `"lobe"` (hybrid) has its small back lobe; `label="n_{N(sp3)}"` names the orbital past its tip. Lobes are soft
  teardrops meeting at a bare atom's nucleus; on a labelled atom they come out from behind the letter, open there. An
  orbital's electrons sit as two dots in the full part of its lobe (an s sphere's inside it, on its angle side: point
  it away from an OH's H). A lone pair `a.lp()` on an atom with an empty lobe
  sits in it; a charge may stand off beside its own atom's lobe (C⊕ by its empty p orbital). A pair of p orbitals is the pi bond,
  so draw the sigma bond alone (check() counts it); a sigma frame drawn with wedges round an orbital atom is read as
  perspective, not stereochemistry.

## Teaching marks (lecture and textbook figures)

- `S.dot(atom, color="#E8261A", label="Nu")`: a site dot on a bare vertex, drawn over the bond ends, its label in the
  widest free gap (red nucleophilic, blue `#1F4FD1` electrophilic). It belongs to its step: `copy()` leaves it behind.
  On a labelled atom (an H marking a C-H position) it is a halo, a disc behind the label: `color="#D9D9D9"`.
- `S.dipole((a, b))`: the crossed dipole arrow beside bond a-b, pointing to its negative end b (`side=` to choose).
- `S.pointer(targets, text, side="below" | "above" | "left" | "right", color=, dashed=True, length=1.2)`: straight
  arrows from one note to one or more atoms or bonds ("2 possible sites for enolate formation"); the note stands
  beyond the molecule. `side=deg, bend=-60` instead draws a curved callout to one target ("C–C bond formed").
  `check()` reports a pointer that runs into a bond or a label: give it another side. Declare pointers, like captions,
  before the row() that places their structure: the row keeps their notes clear (a note above an arrow's conditions
  may reach over the arrow), and the structure's captions go below them. A later pointer's note moves aside from an
  earlier one's; a bond lying along the pointer is met from its side.
- `S.wiggle((a, b), color=)`: the wiggly line across a bond, the disconnection of a retrosynthesis; `at=1` crosses b's
  free end (an attachment point of a fragment; `at` runs 0 to 1); `dashed=True` a straight dashed line (a bond broken).
- Highlights: `bond.color`, `m.color(c, atoms)`. Teaching colours: red #E8261A, blue #1F4FD1,
  green #2E7D32.

## Output and checks

- `S.save("fig.png")` → (width_pt, height_pt) as floats, 1200 ppi of true size (an empty scene raises ValueError, as does a name with no extension or one it cannot write: .png, .svg, .pdf, .cdxml);
  `S.save("fig.svg")` only when asked;
  `S.save_pdf("fig.pdf")` print-ready A4. Insert at natural size (width = w_pt / 72 in).
- `S.save("fig.cdxml")` (or `S.save_cdxml(path=None)`, which also returns the text): the whole figure as an editable
  ChemDraw document at the same size and ACS 1996 settings. Structures are ChemDraw fragments (elements, H counts,
  charges, radicals, wedges, double-bond sides; a contracted label such as CO2Me is a ChemDraw abbreviation with its
  atoms inside, so Check Structure and Structure to Name see them); charges, radicals and lone pairs are ChemDraw
  symbols tied to their atoms; a curly arrow whose shaft is one circular arc is a ChemDraw arc arrow tied to its source
  and target (it follows them when they move), an S-shaped one a free curve with a head; reaction arrows (->, <-,
  <->, <=>, <=>>/<<=>, ->>, -/->, dashed) are ChemDraw arrows; text stays text; everything else (rings' circles,
  brackets, orbitals, => retrosynthesis arrows, boxes) is drawn as ChemDraw curves. Dashed and dotted bonds are
  hydrogen-bond order (not covalent, as in to_molfile). A label bondline can't read (PPh3 on a metal, Pd^0) is a
  ChemDraw nickname with the same text, and a delocalised ring is single bonds plus its circle. The PNG is not affected.
  Offer it when someone wants to finish or restyle a figure in ChemDraw.
- `S.save("fig.png", layout="fig.layout.json")` also writes a layout map: every atom (id `"<mol index>.<name or
  atom index>"`, as `debug=True` labels them, with label and SMILES map number), charge, radical, drawn lone pair, bond
  (`"<id>-<id>"`), curly arrow (index in drawing order, src and dst in those ids), reaction arrow, its conditions, free
  text and caption, an energy profile's lines (`"energy profile"`), its axes (`"energy axes"`) and each of its ΔG arrows (`"energy arrow"`, with
  `points`: [i, j], and `"path": 2` on path2's), each with `left` and `top`: [from, to] as fractions of the saved image from its left and top
  edges (whole pixels and pad included; boxes include line widths). `layout_hits(path_or_dict, left=(40, 53),
  top=(69, 92))` takes a region in percent, as a figure comment gives it, and returns the elements overlapping it,
  each with `inside` (share of its box in the region), most inside first.
- `m.sdf("x.sdf", hydrogens=True, name=None, conformers=None, dihedral=None, ring=None, axial=(), equatorial=())`: a 3D
  model. RDKit ETKDGv3 embeds `conformers` (default 30; 10 above 30 heavy atoms; fixed seed, one thread), each is
  MMFF94-optimised and the lowest-energy one is kept (ties: the first); wedge stereo and E/Z as drawn kept; the same bytes every run;
  the MMFF94 energy (kcal/mol) is the data field `MMFF94_energy_kcal_mol`. Returns the path, or None with nothing
  written for an unread label, a metal, an atom MMFF can't type, separate pieces (a salt), or no conformer (a
  stereoisomer no 3D shape has, such as a wrong diastereomer of a cage, gives up after the first try and prints a note
  to check its stereocentres). `hydrogens=False` drops the H atoms and keeps the 3D coordinates. A chosen conformation, held through the MMFF step (so eclipsed forms, which are
  maxima, stay eclipsed), lowest-energy conformer that has it and keeps every stereocentre:
  `dihedral=((b, c), "anti")` about bond b-c, its ends each side's heaviest other neighbour (lowest index on ties; an
  H when there is none, so `((c1, c2), "eclipsed")` on ethane works), or `((a, b, c, d), 75)`; a list holds several.
  Names: "anti"/"staggered"/"antiperiplanar" 180, "gauche"/"synclinal" ±60, "eclipsed"/"anticlinal" ±120,
  "syn"/"fully eclipsed"/"synperiplanar" 0 (a ± name tries both signs). Not about a bond in a ring of 3-8 atoms: use
  `ring="chair"` or `"boat"` (the structure's one saturated six-membered ring) or `ring=(atom, "boat")`. Not about a
  double bond either: its E/Z fixes it.
  `axial=[atom]`, `equatorial=[atom]`: that ring atom's substituent (heaviest off-ring neighbour, else an H) axial or
  equatorial in a chair of its ring. What can't be had (cis-1,2-dimethylcyclohexane both equatorial, an unknown
  name, atoms not bonded in a row, another structure's atom) is a ValueError that says why. MMFF94 in the gas phase:
  butane gauche +0.8, eclipsed +4.0, fully eclipsed +5.2 kcal/mol over anti; methylcyclohexane axial +1.4, boat +6.8.
- `S.check()`, `S.validate()`, `S.balance()`, `Scene.continuity()`, `stereo_report()`; `S.review("review.png")`
  and `S.zoom("zoom.png")` write close-ups for the visual audit, and the whole figure as `<name>_full.png`. check()
  names two atoms that are not bonded and share no neighbour, one of them a bond's bare end, drawn closer than 0.55 BU:
  'X and Y are not bonded but drawn d BU apart, where they read as touching: turn one of their groups away' (chairs,
  perspective rings, cages and Newman projections are exempt). A text runs into a bond when its glyphs' ink comes
  within 0.6 pt of the bond line, or the bond passes through the text's ink box (a gap between words); the line box's
  leading and the empty corners of the ink box do not count.
- `side_by_side(original, "fig.png", "compare.png", crop=(x0, y0, x1, y1))`: a sketch, photo or slide beside the
  redraw at one height (crop in fractions of the original) for the element-by-element comparison.
- `Style(preset="acs")` strict ACS 0.6 pt lines; `Style(charge="plain")`; `Style(lone_pairs="used")` only the pairs arrows start from (default "full": a neutral O, S or Se with one of its pairs in use shows both); `Style(chemtext=False)` turns text
  typography off; `Style(font="Arial")` one font family (a tuple lists fallbacks); an unknown `charge=`, `preset=` or
  `greek=` raises ValueError.

## Update check (1.2.1, opt-in)

- `check_update(timeout=3.0)` → the notice string (also printed) when the public repo has a release tag vX.Y.Z newer
  than `__version__`, else None. One GET of `github.com/montybwolfe/bondline.git/info/refs?service=git-upload-pack`
  (the request `git clone` starts with, so it passes where cloning from github.com is allowed; no API rate limit),
  answer cached a day in `$XDG_CACHE_HOME` or `~/.cache`, `bondline/update-check.json`, keyed by the installed version;
  a failed request (offline, proxy refusal, timeout, odd reply) is None, silent, and cached too. Never raises.
  Standard library only and outside drawing: renders don't depend on it. Off by default: SKILL.md setup runs it only
  with `BONDLINE_UPDATE_CHECK` set to 1/true/yes/on (`_update.enabled()`), and Claude runs it only when the user has
  asked for update checks in words. The notice lists the update step for the marketplace, the uploaded zip and Claude
  Code.
