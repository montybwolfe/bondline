# bondline API reference

Read the part you need while building; SKILL.md says how to work. Units: positions in bond units (BU, 1 BU = 14.4 pt
bond), angles in degrees counter-clockwise from east. Every script starts `from bondline import *` and draws into one
`S = Scene(Style())`. The ten scripts in `examples/` are complete starting points.

## Structures

- `m = Mol()`; `a = m.atom(label="C", xy=(0, 0), name=None, show=False)`; `m.bond(a, b, order=1, style="plain", free=False)`;
  styles `plain`, `wedge`, `hash`, `bold`, `dash` (partial), `dot` (coordination, forming bonds in a TS), `dative`,
  `wavy`, `partial` (another raises ValueError); `m.bond(a, b, style=)` restyles an existing bond, a wedge's, hash's or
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
  `m.ring_at(a, angle, n)` (a spiro vertex); `m.ring_fuse(a, b, n)` (sharing bond a-b, outside the ring a-b is in, else on the side with more room; `side=1 | -1` for left or right of a->b).
  `kekule=True` (all four) alternates as many double bonds as fit: an even ring whatever its labels (a 6-ring O, NH or
  S makes the -ium ion: set its charge), an odd ring leaving one atom out, a heteroatom if there is one (furan,
  pyrrole, imidazole build with labels=); ring_fuse() makes a single shared bond one of a benzo ring's double bonds.
  Set the orders by hand for a dihydropyridine, pyran or pyridone.
  A floating substituent (any ring position, generic schemes): `m.floating(a, b, "R1")`, its bond across the ring edge a-b.
- `from_smiles(smi, align=(i, j, deg), rotate=0, flip=False, labels=None, explicit_h=False, abbrev="auto",
  like=None)`. Atom names are RDKit indices (`m[3]`). `align` turns the line from atom i to atom j (a bond, or two
  ends of a chain for a level zigzag) to deg; `align=(i, j, deg, k)` also puts atom k on its left (above it when it
  points right), e.g. a ketone's O up. `flip` then mirrors left-right. Ring-fusion stereocentres get their H drawn
  straight up or down on a short wedge or hash (the steroid convention) when the drawing is level. `abbrev="auto"` writes NO2, silyl groups, OTf/OTs/OMs, Ts, CF3, Bpin, OLi, MgBr as labels; `True` also esters,
  ethers (OMOM, OTHP, OPMB too), Boc and Cbz on N or O, NHBoc, NMe2, CN...; a list picks names, alkyl and acyl ones among them (tBu, iPr,
  Et, Bn, Ac, Bz, Piv, PMB, Cy, MOM, THP), `"NMe"` or `"NBoc"` for a ring N-methyl or N-Boc (the N keeps its ring bonds),
  `"CHO"`, `"COOH"` or `"CO2H"` (an unknown name prints a note; a string other than "auto" raises ValueError); `False`
  draws every atom; an atom named in `labels=` or an isotope is never contracted. `like=other` lays the part shared with a
  drawn Mol out exactly as there, so products match starting materials (a cage stays a cage, a group the product adds
  turned out of it or off another new group, a chain the product extends going on in zigzag, also past a
  label such as CHO). `explicit_h=True` keeps [H] atoms. Isotopes become labels (D, T, ^{13}C, ^{18}OH) that to_rdkit,
  to_molfile, formula() and stereo_report() read back. A carbene or nitrene ([CH2], [C], [N]) gets its non-bonding
  pairs drawn: don't add lp() or set radical=False. from_molfile() reads them the same way. Those pairs are the
  carbene's own: copy() keeps them into the next step, and the step that bonds to the carbene (cyclopropanation,
  insertion, an NHC adding to C=O) drops the pair the new bond uses when Mol.bond() makes it; a dative bond the
  carbene donates (`join(C, M, style="dative")`, NHC->Pd) takes its pair too (export and formula() unchanged). An ylide's carbanion pair
  is drawn with lp(), as for any carbanion. Every E/Z of the SMILES is kept (trans-cyclooctene); check() names
  a double bond drawn the other way: pin its atoms with `xy=`. The E/Z record belongs to from_smiles()'s own drawing: a
  copy() (a later step) drops it, so a step redrawn with the other geometry on purpose is not flagged. Where CoordGen's
  layout draws an E/Z the other way, crosses a ring system's bonds or labels, sets an NH between two bonds on another
  label, or leaves a one-bond atom within 0.55 BU of an atom it is neither bonded to nor shares a neighbour with,
  from_smiles() takes RDKit's own layout if that is better and its bonds are as even.
- Curated skeletons (`TEMPLATES`): a molecule containing a penam (penicillins: the beta-lactam square upright, S on
  top), a morphinan (morphine, codeine, dextromethorphan: A/B/C flat, the N-bridge and 4,5-ether in perspective, the
  bridge crossing ring C with the back bond broken), the strychnos ring system (strychnine, brucine: flat, 1 BU bonds),
  a bornane (camphor, borneol, camphorsultam: C7 on top, C2-C3 in front), a norbornane or norbornene with a five- or
  six-ring fused at C5-C6 (cyclopentadiene's Diels-Alder adducts: the bornane's perspective, the C=C in the hashed back
  bridge, the fused ring below, hashed when endo and wedged when exo; a group on the bridge or bridgeheads leaves
  it to RDKit), a gonane (steroids, aza- and oxa-steroids:
  ring A lower left, C18 and C19 up as wedges) or an oleanane (pentacyclic triterpenes: ring A lower left)
  is laid out on the textbook drawing of it, the rest round it (a side chain laid onto C18 flipped or turned to
  check()'s 0.55 BU clear); `xy=` and `like=` take precedence, `align=`, `rotate=`,
  `flip=` still turn it (flip=True on a bornane brings C7 forward instead). On a template its wedges sit on bonds to non-stereocentres where they can; anywhere, a
  stereocentre whose one wedge would leave its other bonds within 180 deg gets it on a bond that leaves them spread.
- Bridged and caged polycycles: `from_smiles` uses RDKit's ring-system template where one exists (norbornane,
  adamantane, cubane) and keeps the cage's perspective; wherever two bonds cross, the
  one behind is broken (depth read from a 3D conformer fitted to the drawing; `bond.behind = True` decides it). For any
  other perspective drawing (a slide's twin chair, taxol, a sketch) pin the atoms where the picture has them:
  `from_smiles(smi, xy={i: (x, y)})` in BU (y up, 1 BU = one bond of the picture), the rest laid out around them;
  bonds inside the pinned part are drawn plain (the perspective carries the depth); `wedges="exo"` keeps the wedges
  of pinned substituents (the OH or OAc on a pinned cage, as a textbook taxol shows them), `wedges=True` keeps all.
  Pins also fix any conformation `align=` cannot (two rotamers at once, a chelating amide): pin the few atoms that
  set it; an unpinned group that lands on a bond is turned into the free sector beside it.
- `from_molfile(path_or_text, labels=None, align=..., contract=True)` keeps a ChemDraw export's own layout (median
  bond scaled to 1 BU, wedges, charges, abbreviations, V3000 stereo flags, isotopes, R# atoms); a 3D (SDF) or 0D file
  is laid out afresh as from_smiles would, keeping its stereo. `to_molfile(m, path=None)` writes the drawing back out.
  to_rdkit/to_molfile expand labels into their atoms: a P or S label takes valence 5 or 4/6 where its bonds fill it
  (PPh3 with =O: Ph3P=O; SF5), and a label's charge goes on its end O or on B (CO2 with charge -1: C(=O)[O-]; SO3⁻; BF3⁻).
- Labels: write them as read (OMe, CO2Me, NHBoc, tBu, R1, Ar); anchoring, flipping (MeO/OMe), subscripts and italic
  prefixes are automatic. Rich text anywhere: `<i>`, `<b>`, `<c=#E8261A>..</c>` (a colour: one word of the
  conditions, the first line of a caption), `_{}`, `^{}`. Abbreviations are single atoms. A metal
  written after its ligands (L2Pd, LnNi^{II}, (PPh3)4Pd^0, L2(Ph)PdII) is anchored on the metal; EtOH, iPr2NEt and
  LnPdX on the atom in the middle; an S, P or Se oxo (Ph2PO, Ph2P(O), PhSO, MeSeO) is read as the oxo and drawn
  P(O)Ph2 / Ph2(O)P, never as an ester (POPh2); NC on the right of a bond is an isocyanide (write CN for a cyano group there), NCS
  an isothiocyanate (write SCN for a thiocyanate); a mass number before an element is an isotope (13CH3, 18OH), a
  smaller number a coefficient (2NaCl); a sign typed at the end (NMe3+) draws as a superscript, but check() asks for
  `.charge` on a bonded atom, and formula() counts only `.charge`: set it for the chemistry;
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
  `bond.color = "#E8261A"` one bond (a bond formed, highlighted); `a.color` one atom. `Style(hetero=True)` colours
  heteroatom labels.
- Shapes: `m.chair()`, `m.chair_flip()`, `m.newman(front, back, front_rot=90, back_rot=30)` → (front C, back C, front
  atoms, back atoms), three labels a side (None: a bare bond); eclipsed (back_rot = front_rot, mod 120), the back
  bonds are turned 25-40 deg so both sets show, at the staggered size; a near-eclipsed back_rot (1-29 deg off) keeps
  its turn, so labelled front bonds lengthen (to 1.9 BU) where it crowds them: give exact eclipse for the compact one. Its C-C bond, end on, is not drawn but takes curly arrows:
  `S.curly((back, H), (front, back))` draws an E2. Metals `m.ligate(M, "sqpl" | "sqplx" | "oct" |
  "tbp" | "tet" | "lin" | "bent", N="PPh3", ...)`, `m.bridge(a, b, k, away=M)` (chelates: bulging away from M, else to
  the roomier side), `m.eta(M, atoms)`, `m.sandwich("Fe", n=5, bend=)`, `m.persp_ring(...)`, `m.deloc(atoms, charge)`
  (Cp⁻, allyl as one hybrid; a ring's bonds become single; to_rdkit/to_molfile write a ring as a Kekulé form, its charge
  on one atom and a neutral odd ring's left-out carbon as a radical, so sandwich("Fe") exports C10H10Fe, as formula() counts).
- `m.numbered(start=1)`: a copy with every visible atom numbered, as a reference drawing for a step list; `m.num(k)` is atom
  k in that molecule and in every step copied from it. `m.copy()` drops lone pairs drawn with lp() (they belong to
  their step) but keeps a carbene's or nitrene's own pairs from from_smiles()/from_molfile(); `keep_lps=True` keeps
  all. `m.move(dx, dy)`, `m.rotate(deg)`, `m.center()`.

## Mechanisms

- One Mol per step: `nxt = prev.copy()` then edit; atoms keep uid and position. `Scene.continuity(*steps)` lists any
  that wander (moves by join(), swing(), transfer(), dock() and the placing helpers are deliberate) and steps that share
  no atoms. A Mol belongs to one Scene: give another Scene `m.copy(keep_lps=True)`, which keeps its lone pairs
  (the same Mol raises ValueError).
- Reagents: `hydroxide()`, `water()`, `hydronium()`, `alkoxide("Et")`, `halide("Br")`, `amine("Et3N")`,
  `acid("Cl")` (key atom: its H), `base("B" | "Base" | "Nu", charge=-1)` (a generic B:⁻, `.key`); `m.merge(other)`
  takes any Mol in. A stock reagent goes into one molecule: make one for each (a later step uses its own atom,
  `s2[oh.key]`); one already merged elsewhere raises ValueError.
- Placing partners (the added species moves): `m.deprotonate(base, H)` (in line with X-H, 2.0 BU beyond H);
  `m.protonate(H, acceptor)` (H: the acid's H atom, a D or T included ([2H]O[2H], [3H]Cl from SMILES), or a reagent
  Mol: water() gives its `.h`, a hand-built acid its one O-H or N-H proton; anything else is refused); `m.attack(nu, E)` (SN2: straight anti to a leaving group; Bürgi–Dunitz
  to C=O; always where its arrow can run straight in, clear of other groups); `m.dock(atom, target, angle, dist)` for
  anything else (an atom of another Mol is merged in, its molecule moving with it). Partners in one molecule raise
  ValueError (transfer() moves a proton within one). A salt's counter-ion (NaOEt's Na⁺) moves with its ion.
- Bond changes: `m.join(a, b, style=)` (a bond between fragments on standard angles, drawn a→b: `m.join(donor,
  acceptor, style="dative")`; two atoms of one fragment raise ValueError: a ring closure is built product first, see
  swing()); `m.release(atom, partner)` (break, and
  return the leaving fragment as its own Mol; a ring bond raises ValueError: unbond() it); `bond`/`unbond`, `split(atom)`, `transfer(H, new_parent, angle)` (it and unbond() leave the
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
  removing that H), they stay and make the C1=C2 bond (E1 drawn onto the cation). A pi bond onto another atom bonds
  the end the next step bonds to it (the nearer end if that does not tell). Such arrows, and a bond's electrons
  onto its own atom, curl over the outside, leaning away from where they turn back to. Placement is automatic; only if
  `check()` complains, steer with `side="left" | "right"` (the way it bulges),
  `bend=deg` (the total turn, 0-360; check() notes when no clean placement comes within 30 deg), or move the partner.
  `color=` for a coloured arrow; `dashed=True` for a step that does not happen
  (or a minor pathway).
- Cyclic transition states: build the ring with `m.ring()`, forming and breaking bonds `style="dot"` or `"dash"`;
  `S.brackets([ts], charge="‡")`. The arrows of a cyclic array keep to one side of the ring and turn with the flow
  round it (a 4-centre array has room inside for one: the other runs outside); arrows that are rotated copies of each
  other (benzene's Kekulé arrows) are drawn alike. `count=2` (or `"n"`) sets a subscript at the lower right: a dimer [ ]₂, a polymer;
  the structure's captions go under the brackets, and rows space neighbours from the brackets.
- Bookkeeping: `S.validate(step_k, step_k1)` replays the arrows and compares bonds, charges and radicals (fix the
  chemistry until `validate: OK`); it reports steps it cannot compare (build each from the last with copy(), and
  split() a by-product off it) and arrows with a free end. A lone pair given to an acceptor that the next step draws as a
  dative bond (`join(donor, acceptor, style="dative")`) makes no charges, and the adduct falling apart takes none back. `S.balance(before, after)` flags atoms gained or lost that no arrow text mentions.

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
  S_N2, pKa′, N3- (azide), Et3N.HCl, ⊕ ⊖ as circled charges (raised when glued to a formula: H3O⊕), a colon against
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
  align="center" | "left" | "right", row_gap=1.3)`: a second row of products beneath the first. A scheme that turns a
  corner and snakes back: `r1 = S.row([...])`, then `S.row([product, S.arrow(kind="<-"), intermediate], under=r1,
  via=S.arrow(vertical=True))` (the vertical arrow runs down from r1's last item; via= needs under=). `S.flow([...], width_cm=16)` wraps
  at arrows, never ending a row with one. `S.place(item, at)`.
- Cycles: `cyc = S.cycle([(species, deg), ...], radius=4)`, `S.branch(cyc, i, "label", kind="in" | "out", at=)`; the
  label may be a structure (a Mol drawn at the branch's end). `kind="step"` names arc i's step beside it ("oxidative
  addition"); `kind="feed"` is a straight arrow from outside into station i (`note="activation"` beside it). The
  radius grows past `radius=` as the stations, branches and step names need.
- `S.orbital(atom, "p" | "s" | "lobe", angle, shade=, electrons=, size=, color=, label=)`: `size=1.6` for the larger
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

- `S.save("fig.png")` → (width_pt, height_pt) as floats, 1200 ppi of true size (an empty scene raises ValueError);
  `S.save("fig.svg")` only when asked;
  `S.save_pdf("fig.pdf")` print-ready A4. Insert at natural size (width = w_pt / 72 in).
- `S.check()`, `S.validate()`, `S.balance()`, `Scene.continuity()`, `stereo_report()`; `S.review("review.png")`
  and `S.zoom("zoom.png")` write close-ups for the visual audit, and the whole figure as `<name>_full.png`. check()
  names two atoms that are not bonded and share no neighbour, one of them a bond's bare end, drawn closer than 0.55 BU:
  'X and Y are not bonded but drawn d BU apart, where they read as touching: turn one of their groups away' (chairs,
  perspective rings, cages and Newman projections are exempt). A text runs into a bond when its glyphs' ink comes
  within 0.6 pt of the bond line, or the bond passes through the text's ink box (a gap between words); the line box's
  leading and the empty corners of the ink box do not count.
- `side_by_side(original, "fig.png", "compare.png", crop=(x0, y0, x1, y1))`: a sketch, photo or slide beside the
  redraw at one height (crop in fractions of the original) for the element-by-element comparison.
- `Style(preset="acs")` strict ACS 0.6 pt lines; `Style(charge="plain")`; `Style(chemtext=False)` turns text
  typography off; `Style(font="Arial")` one font family (a tuple lists fallbacks); an unknown `charge=`, `preset=` or
  `greek=` raises ValueError.
