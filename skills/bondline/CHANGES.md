# bondline changes

## 1.2.12 (2026-12-25)

Ask for the same simple figure in two different chats and you should now get the same drawing. In 1.2.10 the mechanism
for carbonic acid could come out with CO2 upright or level, water as H2O, OH2 or drawn out, and the reactants in
different places. Molecules now stand the way a textbook draws them, and the reactants in a mechanism face each other,
side by side.

This release replaces 1.2.11, which came out earlier the same day and has been withdrawn. It was consistent, but it laid
out longer mechanisms too rigidly, and hydroxide could be written as OH in one step and O–H in the next. Everything
below is a change from 1.2.10.

### Scripts that may need a change

- `from_smiles()` turns a molecule to a standard orientation, so most structures drawn without `align=` stand
  differently from 1.2.10. How the SMILES is written no longer matters: `CC(C)=O` and `O=C(C)C` give the same drawing.
  `align=`, `rotate=`, `flip=`, `xy=` and `like=` still override it. A script that places an arrow by a fixed angle or
  side may need a new value.
- A carbon alone beside one heteroatom is written out: H3C–OH and H3C–Br, where 1.2.10 drew a bare line end.
- A neutral O, S or Se whose lone pair is used by an arrow shows both pairs. `Style(lone_pairs="used")` gives the old
  single pair. Anions, N and the halogens still show only the pair in use.

### Mechanisms

- Two reactants stand beside each other and level, with the ends that react facing. A Michael acceptor used to end up
  below its enolate. One partner still goes above or below where the reacting atom points that way: a base under a C–H
  bond that points down, or hydroxide coming in at the open face of a C=O.
- Each molecule keeps its place from one step to the next, and the chain made by an aldol or Michael addition runs on as
  a level zigzag.
- A species is written the same way in every step. An O–H or N–H bond is drawn out only in the step where an arrow uses
  that hydrogen.
- Claude arranges larger mechanisms by eye, such as one that closes a ring. The arrows and charges are checked as before.

### New in scripts

- `S.mechanism(species, step, step, ...)` draws a short mechanism from its starting materials and its curly arrows,
  written as text: `S.mechanism("C[C:1](=[O:2])[O:3]C.[OH-:4]", "4>1; 1=2>2", "2>2-1; 1-3>3")`. Intermediates, charges,
  lone pairs and by-products follow from the arrows. An arrow whose electrons don't add up raises ValueError and is
  named. Concerted rings (Diels–Alder, Cope, Claisen rearrangement, mCPBA epoxidation, the ene reaction,
  decarboxylation) are drawn round the ring they make. `kind="<->"` gives resonance forms in one pair of brackets.
  A chain that closes on itself, a ring closed with wedges or hashes drawn, and bridged products are built by hand;
  `examples/11_ring_forming.py` shows how.
- `S.scheme("O=Cc1ccccc1", "NaBH4", "OCc1ccccc1")` draws a reaction scheme from SMILES and conditions, with every
  structure turned to match the others.
- `S.profile(["reactants", "TS", "products"])` draws a typical energy profile when you have no numbers. The heights
  are only a sketch, so the ΔG arrows carry no values. `numbers=False` does the same with heights you choose.
- `S.cycle([catalyst, next, ...])` spaces its stations evenly, clockwise from the top. Angles are optional.
- `check()` reads the faces of a C=C in a one-step addition. If hydroboration, OsO4, an epoxidation or a cycloaddition is
  drawn giving the wrong diastereomer, it says so, on open chains as well as rings.
- `check()` points out SN2 drawn at a C=C, aromatic or tertiary carbon, and hydroxide or an alkoxide leaving without
  being protonated first. As before, you still get the drawing you asked for.
- `newman(..., dihedral="anti")` sets the conformation by name (anti, gauche, eclipsed, fully eclipsed) or in degrees.

### In a chat

- With no conditions given, Claude draws the usual textbook route. If a request can be read two ways it draws the
  likelier one and says in a sentence what it assumed. It asks first only when the readings would give different
  chemistry and neither is the obvious one.
- A change to a figure leaves everything else where it was, and a molecule already drawn in the chat keeps its
  orientation in later figures.
- Claude looks at each figure as a chemist would before sending it. If bondline still draws something badly after a
  reasonable try, such as a crowded cage or a large macrocycle, Claude says so.

### Fixes

- A hydroxyl or amine hydrogen drawn out in a step that doesn't use it is always noted by `check()`. It used to be let
  through if another step used that hydrogen.
- `sdf()` writes the same 3D model for a compound however its SMILES is written.
- A carbonyl that is attacked and then re-formed goes back to its original angles.
- Diphosphates and triphosphates (ATP, NAD⁺) run straight through each P, with no labels on top of one another.
- Peptides run level from the N end to the C end, and a sugar on a steroid (digoxin, ouabain) stands with its ring O at
  the top.
- The H on a protonated amine (a drug salt, say) is written clear of the bonds around it.
- A curly arrow no longer loops round an atom to reach a lone pair that its charge has pushed to the far side.
- `read_calc()` no longer takes a Gaussian opt+freq job that stopped during its frequency step as finished, and it finds
  the solvent when Gaussian has split the keyword across two lines.
- `save("fig.cdxml", layout=...)` says that a layout map needs a picture. It used to skip the map without a word.
- A square-planar metal with a methyl group stays square when two of its labels are close.

### Style decisions

- The standard orientation follows ordinary textbook practice: C=O up, chains level, the ring at the left of its chain,
  OH and NH2 to the right, CO2 and other linear molecules level (in mechanisms too), a ring N at the bottom, and a
  sugar's ring O at the top with the anomeric carbon on the right.
- These are defaults, and how the figure looks comes first. Claude departs from one when the drawing is better for it.
- Diels–Alder partners are drawn side by side, the diene on the left.
- Captions and colour are added only when you ask for them, or where structures are being compared.

## 1.2.10 (2026-12-15)

The 1.2 release. It replaces the 1.2.0 to 1.2.3 releases made earlier the same week, which have been withdrawn, and
everything they added is listed here.

Curly arrows now start and end where textbooks put them. There are new helpers for building mechanisms, and bondline
now draws reaction energy profiles and substrate-scope tables, saves ChemDraw files and checks that a mechanism makes
chemical sense. Taxanes, tropanes, morphinans with a 14-OH or a 6,14-bridge, cephalosporins, carbapenems, ergolines, pinanes and lupanes
get their textbook drawings.
Figures made with Claude Science can be commented on part by part and come with 3D models. An audit of the whole
engine for this release fixed the faults listed below. Claude's replies in a chat have been reworked too, and bondline can now tell you when a
new release is out and read molecules from ChemDraw files.

### How Claude replies in a chat

- Every reply with a figure has the same shape: the figure, then a sentence or two on the chemistry that matters, then
  one offer at most. Claude doesn't write a plan before the figure or open with "I've drawn…", and it doesn't repeat an
  offer you passed on. Ask for an explanation ("explain this step by step") and you get it in full.
- A correct single structure comes with no commentary, or one sentence when a drawing choice needs explaining.
- A chemically wrong request is drawn as you asked, as one step from the starting material to the product you named.
  The note says plainly that it doesn't work as drawn, gives the reason and the standard fix, and Claude offers to draw
  the corrected version. A deliberate error, such as a spot-the-error question, gets no note, and a partly right
  outcome gets a gentle "worth noting". Mechanisms and step-by-step schemes keep their intermediates.
- A change to a figure redraws that figure and nothing else. Style tweaks such as bigger reagent text are simply made.
  Claude offers to change bondline itself only when a drawing was actually wrong in a way no setting fixes, or when
  you've made the same tweak a few times. The offer says what you'd see and that you'd get a file to install; say yes
  and you get an updated plugin zip with short install steps.
- With Claude Science on, the 2D figure always comes first. A single structure's 3D model follows in a separate step,
  and schemes and mechanisms get a one-line offer of a model of the product. `sdf()` won't write into `results/` from
  the figure's own run. Claude checks that Science has RDKit and matplotlib before the first figure, so no step fails
  on a missing module.
- Figures are named for what they show, and the drawing script isn't pasted unless you ask. When a new chat has to
  install RDKit or matplotlib first, Claude says so in one line.

### Scripts that may need a change

- `from_smiles(explicit_h=)` takes True, False or "CHO" and raises ValueError for anything else. Other values used to
  count as True or False.
- Common slips now raise ValueError or TypeError before anything changes, and the message says what to give. Before,
  they failed deep inside RDKit, numpy or matplotlib, or drew something wrong. They are: a bond to an atom of another
  molecule or to the atom itself, a bond order other than 1, 2 or 3 (2.0 is stored as 2), a colour matplotlib can't
  read, a label that isn't text, `ring()` with fewer than three atoms, a SMILES that is empty or not a string, a
  malformed `align=`, `rotate=` or `like=`, `row()` or `flow()` without a list, `cycle()` without (species, angle)
  pairs, wrong arguments to `dot()`, `dipole()`, `wiggle()` or `text()`, `save()` to a name with no extension or an
  unknown one, a `layout=` that isn't a path, and `to_molfile()` or `stereo_report()` given something that isn't a
  Mol, `alkoxide()` given a number, `attach(angle=)` given a word, and `halide()` given something that isn't a
  halogen. A SMILES that RDKit refuses now says why ("Explicit valence for atom # 0 C, 5").
- `S.orbital()` raises ValueError for `electrons=` other than 0, 1 or 2 and for an unknown `kind=` or `shade=`. A
  third electron used to be drawn outside the lobe.
- `from_smiles()` draws BINAP, XPhos and Xantphos with PPh2, PCy2 or PtBu2 labels by default (`abbrev="auto"`)
  where the ligand drawn out would be crowded. `abbrev=False` draws every atom, and `abbrev=["PPh2"]` (or "PCy2",
  "PtBu2") asks for the label. PPh3 stays drawn out.
- An SN2 now comes out inverted whichever way the step helpers are called: `unbond()` and `join()` in either order,
  `join()` before `release()`, and a ring-closing SN2 drawn product first (copy, `unbond()`, `attach()` the leaving
  group). These used to keep the starting configuration. Epoxide and bromonium openings give the anti product.
- `unbond()` of a three-membered ring bond spreads the remaining bonds to standard angles, so the substituents move (a
  bromonium opens to two clean gem pairs). Breaking a fusion bond redraws the merged ring regular, and an opened
  four-membered ring keeps no 90° angle. A `swing()` written for the old angles may need changing; check() names the
  turn to give.
- check() has new rules that can flag figures that passed before: a bare carbon between two like single or partial
  bonds in a straight line (an SN2 transition state's CH3 drawn bare reads as one long bond: label it or draw its
  other groups), an energy profile drawn over a structure placed by hand (place it with `row(y=)` or `place()`), and
  a radical dot typed into a label (set `.radical`). It also notes an SN2 whose product loses its stereocentre's wedge.
- A lone label is read as typed, and a reagent acronym (T3P, TBHP, DIPEA, HATU, HFIP, XPhos and the like) as no
  structure: `formula()` counts it as itself and export leaves it unread. T3P used to be read as a tritiated
  phosphine. An adduct written with a dot (BF3·OEt2, Et3N·HCl, LiOH·H2O) exports as two fragments, as PubChem gives it.
- Water, hydronium, hydrogen halides and H2S from SMILES are written H2O, H3O⁺, HCl and H2S, as ChemDraw sets them,
  not OH2, OH3⁺, ClH and SH2; a salt's HCl too, on the line after its cation. Hydroxide and hydrosulfide keep OH⁻ and
  SH⁻. Nitromethane and acetonitrile come out as MeNO2 and MeCN. A script that finds labels by their text needs the
  new spelling.
- `ring_fuse(side=)` pointing into the ring the bond is already in raises ValueError. It used to add nothing.
- A molecule's bonds are now filled as one shape where they meet, so most PNGs differ from 1.1.1 by a grey level along
  their lines. Pixel comparisons against old images need new references.

### New

- Update check, off by default. `check_update()` looks up the newest release on GitHub and, if there is one, says how
  to update for each way of installing bondline: the marketplace on claude.ai and the desktop app, an uploaded zip,
  and Claude Code. It asks GitHub at most once a day per machine, says nothing when offline and never changes a
  figure. In Claude Code, set `BONDLINE_UPDATE_CHECK=1` to turn it on. On claude.ai, ask Claude in a chat to check.
- `from_cdxml()` reads the structures in a ChemDraw `.cdxml` file and returns them as molecules in document order,
  with their layout, wedges, charges and labels such as CO2Me or NHAc. It reads molecules only. Arrows, text and the
  layout of a whole scheme are skipped.
- Atom-map numbers in SMILES are atom handles. In `from_smiles("[OH-:1].[CH3:2]Br")`, `m.map(1)` is the O and
  `m.map(2)` the C, in that molecule and in every step copied or merged from it, so arrows can be written without a
  numbered reference drawing. The numbers aren't drawn and don't change the layout. A group label never takes in a
  mapped atom, though its own atom may carry the map (`[CH3:3][Mg]Br` keeps its C–Mg bond for the arrow). A mapped H
  (`[H:3]`) is drawn so it can carry an arrow, and pinned layouts (`xy=`) keep the numbers.
- `m.highlight("C=O")` colours the atoms and bonds a SMARTS pattern matches (red by default, `c=` for another colour).
  A condensed label such as CO2Me is coloured whole when part of it matches.
- `from_smiles(..., explicit_h="CHO")` draws an aldehyde's H on its own bond, as most textbooks do. The default is
  unchanged.
- Claude Science support. When Science's code tool is available, the finished figure is saved to the Science project,
  where you can draw a box on part of it and comment. bondline looks the box up in the figure's layout map and fixes
  the atoms or arrows inside it. Single structures, and the final products of a scheme, also get a 3D model you can
  turn round in claude.ai's viewer. Everything works as before with Claude Science off.
- `S.save(..., layout="fig.layout.json")` writes that layout map: the box of everything drawn, as fractions of the
  saved image. That covers atoms, bonds, charges, lone pairs, curly and reaction arrows, conditions, captions and
  text, and also site dots, pointers, dipoles, orbitals, brackets, frames, aromatic circles, atom numbers, highlights,
  catalytic cycles and energy-profile axes. `layout_hits()` lists what a region contains.
- `m.sdf("x.sdf")` writes a 3D model (RDKit conformers, MMFF-optimised, wedges and E/Z kept, the same file every run).
  It tries several conformers and keeps the lowest-energy one, whose energy goes in the file. You can also ask for a
  conformation and it stays put, even at an energy maximum: `dihedral=((b, c), "eclipsed")` for staggered, eclipsed,
  anti, gauche or any angle about a single bond, `ring="chair"` or `"boat"`, and `axial=` or `equatorial=` for a
  substituent on a chair. A `dihedral=` about a double bond raises ValueError, since its E/Z fixes it. `sdf()` returns
  None for metal complexes, salts and other structures in more than one piece, and anything else RDKit can't model.
  For a stereoisomer that has no 3D shape it returns None within seconds, with a note to check the stereocentres.
- `S.save("fig.cdxml")` writes the whole figure as a ChemDraw document you can open and edit. Structures arrive as
  ChemDraw structures with their wedges, charges, radicals and lone pairs. A contracted group such as CO2Me becomes a
  ChemDraw abbreviation with its atoms inside, and Check Structure and Structure to Name read it. Generic labels such
  as Ar and Y become ChemDraw generics, and label superscripts (R¹, ¹³C) stay superscripts. A curly arrow drawn as a
  single arc is tied to the atom or bond at each end. Reaction arrows, conditions and text stay editable, and the
  document uses the same ACS 1996 settings as the PNG. Things ChemDraw has no object for, such as the circle in a
  delocalised ring, a retrosynthesis arrow or a Newman projection's back bonds, are drawn as shapes. `S.save_cdxml()`
  returns the same text without writing a file.
- `S.scope()` draws a substrate-scope table. Each product sits in a grid cell with its bold compound number and a
  results line (yield, ee, er, dr, note) under it. Entries can come from a CSV file, CSV text or a list of dicts. The
  CSV can be comma, tab or semicolon separated, so cells pasted from Excel work, and a European 85,5 reads as 85.5.
  Either give a core SMILES with `[*:1]`, `[*:2]` at the R sites plus R1 and R2 columns, or give each product's full
  SMILES. R groups can be labels (OMe, CO2Et), aryls written the way scope tables write them (4-MeOC6H4,
  3,5-(CF3)2C6H3) or names (2-thienyl, 3-pyridyl). An R column the core has no site for is an error. All products are
  laid out like the core or like the general scheme's product (a floating R included), with the shared part level
  across each row and each group on the same ring in every cell. A `group` column splits the table under bold headings
  such as "Aryl ketones". A footnote marker on a value (`76^{b}`, or `76b` and `5:1b` as a spreadsheet keeps them) is
  set after its unit (76%ᵇ, 5:1 drᵇ). With both an Entry and a Product column, the compound number comes from Product.
  `color=` highlights the part that changes, `under=` puts the table below the general scheme and `footnote=` adds the
  conditions.
- `scope_product(core, values)` gives a product's SMILES with its stereochemistry kept. `scope_values(entry)` gives
  its results line.
- Reaction energy profiles. `S.profile([("A", 0), ("TS", 95), ("B", -45)], deltas=[(0, 1), (0, 2)])` draws the
  textbook curve, flat at each level. Transition states are labelled above their level and minima below, and the ΔG‡
  and ΔG° arrows carry their values in kJ mol⁻¹. An arrow from a transition state to a minimum shows the barrier
  whichever point is given first, and one between two transition states is labelled ΔΔG‡. A label can be text or a
  structure; a drawn transition state gets brackets and ‡. `style="levels"` draws the layout used in computational
  papers instead, with bold bars joined by dashed lines and each energy printed by its bar. `path2=` adds a second
  pathway in grey, for a catalysed route or a thermodynamic product, and `scale=True` numbers the energy axis. Points
  are spaced out until no label, line or arrow overlaps another; an arrow that no spacing can clear is drawn at its
  best place without stretching the figure, and check() names it.
- Energy profiles straight from Gaussian or ORCA output. `S.profile_calc()` takes the output files for each point in
  order, reads G (or H, or E), adds up the species present together, and plots the values relative to the first point
  in kJ or kcal mol⁻¹. `standard_state="1 M"` converts the programs' 1 atm free energies to 1 M for reactions in
  solution. A single point at a higher level can be combined with a frequency job:
  `read_calc("ts.log", sp="ts_sp.log")`. Gzipped files work too, as do counterpoise jobs (the corrected energy is
  used); correlated energies bondline doesn't read (CCSD, QCISD, MP4) raise an error. Before drawing, bondline checks
  that every job terminated normally, that a transition state has one imaginary frequency and a minimum none, and that
  every point has the same atoms and total charge. A mode smaller than 50i cm⁻¹ doesn't make a structure a transition
  state; check() names it, and giving the kind as `"ts"` overrides that. bondline also flags mixed programs,
  temperatures or levels of theory, an ORCA file with thermochemistry at several temperatures (the last is used), and
  a transition state lying below its neighbour, which means an intermediate is missing. check() lists anything it
  finds.
- `S.profile(quantity="H")` or `"E"` labels the axis and the arrows with H or E in place of G.
- `profile(path2=[...])` takes "skip" for a point the second pathway doesn't have. Its line runs on to its next
  point, so a one-step SN2 and a two-step SN1 share one set of axes.
- `row(align="arrow")` starts the reaction arrow of every row at the same x, so the steps of a chain line up. Rows
  only move right.
- check() reads the chemistry of a mechanism, step by step, and reports what looks wrong. An arrow has to start at
  electrons (a lone pair, a bond, an anion or a radical). One drawn from H⁺ or a carbocation is flagged. No atom can
  end up over its octet once the arrows have moved, fishhooks come in pairs, and the next step has to show the bonds,
  charges and radicals the arrows give. An SN2 step drawn with wedges in both steps has to invert, whether the
  nucleophile attacks with a lone pair or a π bond. In a catalytic cycle, a named step has to change the oxidation
  states written on its stations (`ArPd^{II}X`, `LnPd(0)`) the right way: oxidative addition up, reductive elimination
  down, transmetalation and insertion not at all. A transition state typed into `S.profile()` that lies below a
  neighbour is reported too. Things where conventions vary, like a by-product or a proton that disappears with nothing
  written on the reaction arrow, are listed separately as chemistry notes. Steps with a metal and dashed arrows are
  left alone.
- These findings are suggestions and never change the drawing. `S.override(step)` silences them for one step and
  `S.override()` for the whole figure. `S.partial(step)` marks a step drawn short on purpose. `S.findings` lists each
  finding with its atoms and arrows, and a figure can colour them from there. `S.override(c)` with what `S.cycle()`
  or `S.profile()` returned silences that cycle's or profile's findings only.
- check() also covers geometry and bookkeeping beyond single arrows. An E2 needs the H and the leaving group
  anti-periplanar: both axial on a chair, 180° apart in a Newman projection, never cis on a ring. On a chain with
  both centres drawn, the alkene has to be the isomer that conformation gives. One reagent adding
  across a ring C=C in a single step has to end up cis. A catalytic-cycle station drawn as a structure can't have
  more than 18 electrons round the metal or more X ligands than its written oxidation state allows. As notes, it
  points out an element in a scheme's product that neither the starting material nor the written reagents supply, and
  an element leaving a catalytic cycle that nothing going in brings. It skips arrows with no reagent written (or only
  heat or light) and reagents it can't read, such as Grubbs II or a generic R or X.
- Eight more skeleton families have a curated textbook drawing, which `from_smiles()` uses automatically, as it does
  for morphine and the steroids. Each is checked on several members of its family, in every way of writing the SMILES
  tried, with `check()` clean and every stereocentre matching its CIP label.
- Taxanes: paclitaxel, docetaxel, cabazitaxel and baccatin III with ring A on the left, ring C and the oxetane on the
  right and ring B in perspective round C15, OAc and OBz contracted or drawn out; taxadiene on the bare skeleton.
- Tropanes: cocaine, hyoscyamine (atropine), tropinone, tropine, ecgonine methyl ester, the nortropanes (nortropinone,
  noratropine, norcocaine) and trospium. The piperidine ring is the outline, with the N-bridge in front on wedges and
  the C6–C7 bridge behind it; scopolamine's epoxide sits inside the cage.
- 14-Hydroxymorphinans: oxycodone, oxymorphone, naloxone, naltrexone and nalbuphine keep rings A–C and the ether as
  morphine has them, with the 14-OH wedged out to the right and the N-bridge drawn wider round it. Butorphanol, which
  has no 4,5-ether, is drawn the same way. Morphine and codeine are unchanged.
- Cephalosporins and carbapenems: cefalexin, cefazolin, ceftriaxone, imipenem, meropenem and ertapenem (and
  loracarbef, latamoxef and clavulanic acid) in the penicillins' orientation: the β-lactam square upright with its C=O
  lower left, the other ring on its right with S or C1 on top, and the bridgehead H shown.
- Orvinols: buprenorphine, etorphine, dihydroetorphine, diprenorphine and thevinone (and norbuprenorphine,
  cyprenorphine and nepenthone) keep rings A–C, the ether and the N as morphine has them. The 6,14-bridge is hashed
  behind ring C with the N-bridge crossing in front of it, and the C7 side chain points down to the right.
  Buprenorphine used to fall back to morphine's drawing and lose a stereocentre.
- Ergolines: lysergic acid, LSD, ergometrine, ergotamine, methysergide, pergolide, cabergoline and other ergot
  alkaloids, flat, as textbooks draw LSD: the benzene ring on the left, the pyrrole below it, ring D up on the right
  with the C8 group standing straight up. RDKit's layout drew them upside down.
- Pinanes: α- and β-pinene, myrtenol, verbenone, nopinone and pinocarvone as the usual skeletal formula. The six-ring
  is a hexagon with the gem-dimethyl carbon (C6) on top, the CH2 bridge (C7) is a plain corner inside it, so the
  four-membered ring is a rhombus, and wedges from the bridgeheads to C6 show their configuration. An epoxide
  (α-pinene oxide) or a fused ring (a pinanediol boronate) on the flat edge is drawn outside it, and a spiro epoxide
  (2,10-epoxypinane) as a regular triangle outside the ring.
- Lupanes and hopanes: betulin, betulinic acid, lupeol and hopane in the triterpene stair with ring E a pentagon.
  They used to land on the steroid template upside down.
- A 7-azanorbornane (epibatidine) takes the norbornane perspective with its NH on top, and four linearly fused
  six-rings (tetracyclines, anthracyclines) are drawn as a straight row of hexagons.
- Larotaxel, whose C19 closes a cyclopropane, takes the taxane drawing with the cyclopropane as a triangle.
- A salt of a templated drug draws every copy on the template (morphine sulfate, atropine sulfate), with the acid set
  beside it, not over it. A molecule with an extra bridge across a templated skeleton (aldrin, ergosterol peroxide)
  is no longer forced onto the template, which lost stereocentres; it gets RDKit's layout.
- Molecules whose bonds cross no longer take seconds to draw when a stereo mark runs from its bond's far atom.
  Buprenorphine took 27 s.
- `like=` carries these drawings over to products. Tropine drawn like tropinone keeps its bridgehead marks, and
  scopolamine drawn like hyoscyamine gets its epoxide inside the cage and the N-bridge wedged.
- `from_smiles()` draws a transition metal with four bonds outside any ring (cisplatin, AuCl4⁻, ArPd(Br)L2) square,
  its bonds 90° apart, and reads a square-planar tag (`Cl[Pt@SP1](Cl)([NH3])[NH3]`) for cis or trans. These used to
  come out as a carbon-like sawhorse, and cisplatin and transplatin looked the same. Where squaring would cross bulky
  ligands (Wilkinson's catalyst) the old layout stays, and chelates are unchanged.
- Chairs from `chair()` are drawn with depth. An axial bond that crosses a ring edge breaks the bond behind it (the
  back edge behind a front axial bond; a back axial bond goes behind the front edge, up to its label), and check() no
  longer reports these as crossings.
- Substituted aryls with locants (4-MeOC6H4, p-ClC6H4, 3,5-(CF3)2C6H3, 2,4,6-Me3C6H2) and heteroaryls by position
  (2-Py, 3-Py, 4-Py, 2-Th, 2-Fur, 1-Naph, 2-Naph) are read in labels and drawn as typed on either side of the bond.
- Many more lone reagents are read as their structures by `formula()`, `balance()` and export: diazo compounds
  (CH2N2, TMSCHN2, N2CHCO2Et), iodine(III) and (V) reagents (PhI(OAc)2, PhI(OCOCF3)2, PhICl2, PhIO2), PhN2⁺, onium
  salts (Bu4NF, NH4Cl, Et3NHCl, Me3OBF4, BnNEt3Cl), metal oxo-anion salts (AgNO3, MgSO4, CuSO4), hydrates and adducts
  (CeCl3·7H2O, whose seven waters `formula()` counts), ketones, aldehydes and condensed reagents (Me2CO, PhCHO, Ph3PO,
  Me2SO, H2O2, N2H4, Pd(OAc)2, Ag2O, PtBu3, P(o-tol)3, TMSN3), deuterated reagents (D2, DCl, C6D6, (CD3)2SO) and small
  molecules (Br2, O2, N2, H2, C6H6, C2H4, CS2, N2O, MeI, AcCl, TsCl, TMSCl, (COCl)2, (Me3Si)3SiH, (Bu3Sn)2, p-TsOH,
  LiEt3BH).

### Fixes

- `save()` creates the folder it saves into, and the layout map's, if they don't exist yet.

#### Curly arrows

- The two fishhooks of a homolysis are placed together, as mirror-image arches on one side of the bond, as Clayden
  draws them. Their tails leave the middle of the bond as a V. When no clean pair fits on one side they go on the
  other, and `side=` or `bend=` on one fishhook sets both. They used to be placed one after the other on opposite
  sides of the bond and curled back past their atoms. A fishhook onto an unlabelled CH3 could loop.
- check() reports a homolysis pair drawn on opposite sides of the bond or with unlike shapes, and any curly arrow that
  turns more than 225°, which reads as a loop.
- Curly arrows no longer turn past 225° when a clean placement that turns less exists. An explicit `bend=` is kept as
  given. A 1,2-shift arrow written into the bond its group forms (`curly((C2, R), Mid(R, C1))`) ends on C1 as a short
  arc instead of looping round R. An arrow into a short bond may end beside that bond's own label, so a lone pair
  curls straight into its own bond instead of going round the label.
- A curly arrow leaves a bond from the middle of its drawn line and ends in a bond at its middle. Most bond ends used
  to sit off the middle, often a third of the way along, and an arrow into a C–O bond could end so close to the C that
  it read as an attack on the C. Across the test figures and a larger set of test mechanisms, 72% of bond ends are now
  at the middle, up from 28%. Where the middle has no room (a crowded label, a four-membered ring of arrows, the tail
  of a short arrow inside a ring) the end still moves along the bond. A single bond beside a ketone's, ester's or
  acid's C=O gets its end at the middle of the line as drawn too; that line stops short at the C=O, and arrows were
  aimed at the middle of the full-length line.
- Benzene's Kekulé arrows stay inside the ring, with their heads at the middles of the single bonds.
- An arrow from one bond of a ring of six or more into the next (resonance round a benzene ring, a Wheland
  intermediate) is drawn inside the ring, as textbooks draw it.
- An arrow from an amide N's lone pair into the N–C bond no longer touches the C=O. Its loop is tighter than check()
  likes, and check() says so.
- A charge on an atom that an arrow curls round stays beside the atom and the arrow goes round it. The charge used to
  be pushed out, sometimes onto a locant. A charge keeps 1 pt clear of a lone pair turned towards its arrow.
- In a β-scission (a radical forming a π bond on its own σ bond while the next bond breaks: Barton–McCombie, alkoxy
  radical fragmentation, cyclopropylcarbinyl opening) the fishhooks end beside the bond's middle, on one side when
  both fit, and the radical's fishhook curls in from its dot instead of looping round it.
- Two fishhooks from one bond that have no clean mirror pair on either side (an aryl C–X) are placed one each side,
  instead of a pair with one arrow looping across the ring.

- A curly arrow that jumps from one group to another keeps a clear gap from the bonds it passes over. In the README's
  Robinson mechanism the Michael arrow used to come within about 1 pt of the ring's methyl.

#### Mechanism helpers

- `join()` after `release()` draws an SN2 product inverted. The new bond takes the line the leaving group left along
  and the other three groups turn over, where before the nucleophile was joined wherever it stood and the drawing
  could keep the starting configuration. When the leaving group was on the centre's wedge or hash, the nucleophile
  takes the other face (it used to come out with the centre unspecified).
- `attack()` on a centre with two possible leaving groups (CHFClBr) comes in anti to the better one (I > Br > Cl,
  sulfonates). It used to go anti to the first one listed, and `join()` then drew retention.
- `protonate()` moves a crowded acid to the nearest clear direction within 60°, as `deprotonate()` does.
- `attach()` with an unknown `style=` raises before it adds anything. It used to leave a stray atom in the molecule.
- An SN2 on an alkoxyphosphonium or other onium oxygen (Mitsunobu, Appel) is drawn with inversion: `attack()` comes
  in anti to the O–P⁺ group, and `join()` keeps the stereocentre in place when the nucleophile is the larger fragment.
  A nucleophile docked anti into a ring no longer turns the ring over on `release()` then `join()`, which flipped the
  ring's other stereocentre.
- `attack()` turns a new electrophile up to 60° off a crowded spot, and `join()` before `release()` lays the
  nucleophile out against the electrophile's groups as they stand after the umbrella, so an enolate alkylation no
  longer stacks the halide on the O⁻ or overlaps. `join()` before `release()` keeps a centre placed by `attack()`
  where it is. An aziridinium opened after `attack()` no longer strikes the docked chloride.
- `join()` opens a linear centre on the fragment that moves (an acylium, CO2, an isocyanate, a ketene) to 120° for its
  new bond, as it did on the fragment that stays. A Friedel–Crafts acylation's Wheland intermediate and a
  carboxylation no longer draw the former sp carbon as a T.
- A methyl split off as a diatomic (methoxide from a methyl ester, chloromethane) is drawn H3C–O⊖, not C–O⊖.
- `ring_fuse()`: a ring fused into a bay shares the atom already there (phenalene, pyrene built by hand), and with
  `kekule=True` only its new bonds alternate. It no longer merges a new vertex into an atom of another part that
  happens to lie there (a chelate's ligand).

#### Structures from SMILES

- `kekule=True` draws 1,4-dihydropyridine and 4H-pyran when the CH2 is labelled
  (`ring(6, labels={0: "NH", 3: "CH2"}, kekule=True)`), and 2-pyridone or 4-pyranone built with `ring_at()` on the C=O
  carbon. A six-membered ring that can alternate all the way round still gives the pyridinium or pyrylium pattern.
- `from_smiles(like=)` keeps a product's groups on the side where the drawing has its groups when the two share a
  symmetric part (a biphenyl). It used to pick either way round. A drawn end atom that gains groups in the product
  (CH3 to CF3) no longer makes `like=` give up.
- `from_smiles()` no longer draws a templated or `like=` molecule upside down when RDKit hands back its fixed atoms
  mirrored.
- A Grignard reagent from SMILES (BuMgBr) meets its bond from above, clear of the g.
- SMILES with dative bonds no longer print RDKit's "unrecognized bond type" warning.
- A salt or mixture has its parts side by side, 2 BU apart, where RDKit's layout set them on one another (amlodipine
  besylate, HATU, Selectfluor, Pd(OAc)2) or packed a polyatomic counter-ion against the cation (BF4⁻, PF6⁻, OTf⁻,
  PCC). A 2:1 salt's second copy no longer sits 3 BU off, and a counter-ion no longer lands on the molecule when the
  charged atom points into it (buprenorphine hydrochloride's Cl⁻, a quaternary morphinan's Br⁻).
- A contracted group (NO2, OTIPS) is laid out as its label, without its hidden atoms, so nifedipine's ester and a
  benzyl TIPS ether no longer have squashed or stretched bonds. Uneven bonds in an acyclic or one-ring molecule get a
  second layout (methyl 2-oxocyclohexanecarboxylate, methadone). A stretched chain bond is set back to 1 BU where that
  crowds nothing (BINAP's biaryl bond); one stretched beside an ortho alkyl group (XPhos, cannabidiol) is set back with
  the alkyl turned 30°, which check() notes. A group set 15° off its ring's bisector, or a chain centre at an uneven
  angle, is squared up where that crowds nothing (methadone's phenyl, nifedipine's ester).
- A label on a nearby chain bond (pregabalin's H2N over its isobutyl) is
  cleared by mirroring that branch. Two terminal labels that crowd each other (a tetracycline's 12-OH and 12a-OH,
  ingenol's OH pair) are turned together, and so is a label a bond runs into (histrionicotoxin's OH by its C≡C) or one
  that reads as one word with its neighbour (HO OH). An acid's OH and C=O swap when the OH label would sit on a bond
  (kainic acid). A direction set with `ldir` is never changed, and pinned and `like=` drawings are left as they are.
- Triptycene, or any layout that put two atoms on one spot, is no longer drawn with one ring stacked on another. The
  1-adamantyl cation's cage crossing is broken like any cage's, and bicyclo[3.2.1]octan-8-one's perspective passes
  check().
- A wedge or hash at a centre with four bonds is no longer drawn in line with another bond there (a gem pair on a
  cyclopentane or cyclobutane, which read as a plus sign). The free groups turn a few degrees, or the mark moves to a
  group that can turn, as IUPAC recommends (ergotamine, cefoxitin, steroid C17). Ring and template atoms stay put, and
  ring-fusion H's keep the steroid convention. An OH or NH2 turned off a crowded label is no longer swung into line
  with a stereobond.
- On the perspective templates (morphinans, orvinols, bornanes, pinanes, tropanes, taxanes) a spiro ring (a
  6-spirohydantoin, a spiro epoxide) is drawn regular outside the cage, a lone atom on a skeleton atom with three
  skeleton bonds (metopon's 5-Me, a calystegine's 1-OH) goes in its widest gap, and a group that lands on another is
  turned clear. Calystegines and taxanes with a 1-OH, 1-OAc or spiro 4,20-epoxide draw that group in the open, not
  inside a ring, and a baccatin with no 1-O (1-dehydroxybaccatin VI) draws as the other baccatins. A stereocentre
  hanging off a template by one bond (an ergopeptide's C2′) is opened out of a Fischer-like cross.
- A centre the SMILES leaves unassigned (common in PubChem) no longer gets a wedge or hash on the strychnos, lupane,
  cephem, carbapenem or taxane template, where the mark could be read as that centre's.
- `like=` keeps a product's alkynes, nitriles and allenes straight and a cyclic allene or alkyne's ring regular. A
  carbon that goes from four bonds to three (an alcohol dehydrated to an alkene) is drawn at 120° instead of keeping
  the cross's T. A core with a label such as Ar keeps its drawing where the label's atoms would otherwise take over
  the match (a benzyl or 2-phenylethyl entry in a scope table was drawn unlike the rest).
- A perspective drawing pinned with `from_smiles(xy=...)` keeps the SMILES's configuration at centres drawn without a
  wedge: `stereo_report()` gives their R/S and `m.sdf()` writes the right stereoisomer (cis-decalin pinned to a twin
  chair exported as trans). A wedge drawn later at the centre, or any bond change there, takes over.
- At a stereocentre whose wedge has to move off a straight line, a branch is no longer turned so that its label runs
  into another on the same line (sofosbuvir's HN and phenoxy O); the wedge goes onto another bond instead.
- A diphosphate drawn with both P's as crosses has a straight P–O–P link, so the two P's groups no longer point into
  each other (NAD⁺).
- An NH or OH with its H stacked above or below it and a ring corner just beyond the H makes the layout try RDKit's
  alternative (Ala-Phe-Gly).

#### Bonds

- Bonds join cleanly at every vertex. A molecule's bonds are filled as one shape, so an upright square's corners
  (β-lactams) show no notch, and no pale speck or darker run appears where bonds meet when zoomed in (PNG, SVG and
  PDF). Bold bonds meeting thinner ones or a wedge's tip, and the double bonds of a perspective ring, meet in clean
  mitred or bevelled corners.
- A C=O nearly in line with a ring bond (a cage's sharp angle) joins cleanly, the bond meeting the C=O's near line
  instead of poking between its two lines. A terminal double bond (C=O, C=CH2, M=C) whose other two bonds stand on one
  side is drawn offset towards them, so both bonds meet it.
- A hashed bond runs all the way to its far atom when every other bond there is hashed too, the last bars meeting tip
  to tip. Each used to stop short, leaving a gap where the atom should be.
- A short dotted bond between two labels (B···O on a Zimmerman–Traxler chair, N···H in a cyclic enolisation) shows
  three dots, since two read as a lone pair. A double bond on a chair or chair TS moves its second line to the other
  side where it would run into a ring label (an aldolate's C=O, an Ireland–Claisen C=C next to the ring O).

#### Labels

- Labels in the CAS suffix spelling (OBu-t, Bu-t, Pr-i, SiMe2Bu-t) export to RDKit and molfiles as their groups (they
  exported as `*`), set their t, i and s in italic on the line, and read t-BuO when drawn to the left of their bond.
- A label typed POMe2 (or POEt2) is the phosphine oxide P(O)Me2 in exports and `formula()`. It was read as a
  pivaloyloxymethyl group.
- A P, S or Se oxo label drawn to the left of its bond reads Me₂P(O), (EtO)₂P(O), PhS(O), with the bond meeting its
  closing bracket. It read Me₂(O)P, (EtO)₂(O)P, Ph(O)S.
- `formula()` counts a sign typed on a label (OH-, Na+, Ca2+) in the net charge when the atom has no `.charge`, as
  `to_rdkit()` already did, so `balance()` reports those ions' charges. A sign stored inside a label (Et3NH+ is stored
  NH⁺Et3) counts in `formula()`, `to_rdkit()`, `to_molfile()` and ChemDraw export, and the ion exports as Et3NH⁺.
- A lone ion label exports its real structure. NO3⁻ is nitrate; it, HSO4⁻ and HCO3⁻ were exported as peroxides. BF4⁻,
  PF6⁻, ClO4⁻, SO4²⁻, CO3²⁻, H2PO4⁻, PO4³⁻, NO2⁺ (nitronium), HNO3 and H2SO4 export as themselves (they were `*` or
  wrong), and a lone SO3 or CO2 is no longer exported with H's. HSO3⁻ has its H on O.
- A lone ion typed with its anchor last (H3O⁺, TfO⁻, AcO⁻, MeO⁻, tBuO⁻), or an onium that fills its atom (Me4N⁺,
  Bu4N⁺, Me3O⁺, Ph3C⁺), exports as itself, not a charged `*`.
- Phosphate and phosphonate labels with their charge (OPO3 2-, PO3 2-) and their acids (PO3H2) export as their atoms.
- A phosphine, amine or other labelled donor joined to a metal by a dative bond exports as its atoms (`to_rdkit()`,
  molfiles and ChemDraw files) instead of `*`. An NHC that leaves a metal (`unbond()` of its dative bond) gets its
  lone pair back, so the free carbene keeps its formula and exports as a carbene.
- A molfile written with a dative bond (V3000) keeps the text of a label it can't read (PdCl2) as a superatom; it came
  back as R. `to_rdkit()` reads a lone Y as a generic group, as `formula()` does, not as yttrium.
- `formula()` no longer counts a metal's oxidation state (PdII, Pd(II), Pd^{II}) as iodine. A bracketed oxidation
  state stays after its metal when the label reads leftwards (Ni(II), ClPd(II), L₂Pd(0)).
- A label N2+ is an aryl diazonium (ArN₂⁺, exported Ar–N⁺≡N), not N²⁺.
- n-C6H13 reads as one block on the left of its bond. MIDA, DMT, DMTr, MMTr, DNB and TDS are read whole (BMIDA on the
  left is MIDAB), and `formula()` and `to_rdkit()` read BMIDA as the MIDA boronate.
- Primes after groups (Ar', R', CO2R', R1') are drawn as ′ in labels and text, and a ′ typed in a text formula is
  typeset. A primed carbon locant in text (C3′-endo, C2'-OH) stays as typed; the number was set as a subscript.
- A one-bond isotope label (¹³CH₃, H¹⁸O) on a bare vertex moves out along its bond instead of leaving a stub.
- A dipole arrow beside a triple bond, or beside a double bond on its second line's side, stands 0.45 BU from that
  outer line rather than from the bond's centre.
- Chain labels with a bracketed repeat ((CH2)3OH, (CH2)2CO2Me, CH2(CH2)2OH, (CF2)2CF3), C6F5, OC6F5, ONO2, CH2NO2
  and CO2-t-Bu export as their atoms (they were `*`). A label that starts with (CH2)n is bonded at its first CH2, so
  (CH2)3OH on the left reads HO(CH2)3. It read (CH2)3HO, bonded at the O. The same holds with subscript markup,
  (CH2)_3OH.
- A lone CO exports as carbon monoxide, and so does a CO ligand (CO→Ni), which came out as formaldehyde. NO⁺ is
  nitrosonium. A lone CO2⁻, SO3⁻, NO, CF3 or NO2 exports as the radical it is; each used to gain an H. MnO4⁻,
  CrO4²⁻, OsO4, TiCl4, FeCl3, PdCl2, AuCl4⁻ and salts written as one label (LiAlH4, NaBH4, KMnO4, Na2CO3) export as
  themselves instead of `*`.
- A B or Al label at the head of a dative bond (R3N→BF3, Et2O→BF3, Me2S→BH3) exports as the ate complex with its
  formal charges, R3N⁺–B⁻F3. It was `*`, and BH3 lost an H. ChemDraw export keeps the dative bond and puts the B and
  its F's inside the label.
- `formula()` counts one S, O or N in SMe2, OMe2 and NHMe2. SMe2 came out as C2H6S2.
- A Newman projection exports its back carbon to `to_rdkit()` and molfiles: butane, not ethane and methane.
- In text, SRN1 is set as S_RN1 and AdE2 as Ad_E2, the p of C6H4-p-OMe is italic, and in "Na+ −OEt" the minus is
  raised as the ethoxide's charge, as it is after a protonated amine (Et3NH+ −OAc). SN2' prints S_N2′ with a prime.
- ChemDraw export no longer marks the bonded atom of NO2, NC, SiMe3, TMS, TBS and similar groups as a radical
  (ChemDraw showed a radical; other readers dropped the molecule). It keeps the isotope of 18OH and 15NH2, gives a lone
  OH⁻, HS⁻, NH2⁻, HO• and H2N• the right H count, and no longer gives a lone Li, Na or Mg hydrogens.
- Labels with a chain double or triple bond (CH=CH2, C≡CH, CH2CH=CH2, CH=NOH), CH2N3, OPO3H2, p-Tol, NO, ONO, BF3K,
  C2F5, C(O)H, Bpin or B(pin), 9-BBN, NHZ (Cbz), CF3CO, HF2C and HMe2Si export as their atoms (they were `*`), and
  SO2⁻ is a sulfinate. Typed leftwards, H2C=CH and HC≡C are bonded at the right end, and CH=CH2 drawn on the left
  reads H2C=CH.
- An onium typed leftwards with its sign (Ph3P⁺, Me3N⁺) is bonded at P or N and keeps its sign, NMe3⁺ drawn on the
  left reads Me3N⁺ (it read Me3⁺N), and an oxo-anion's sign on the left leads its O's (⁻O2C). NaO and NaO3S typed
  leftwards export as themselves.
- Labels typed leftwards with a mass number (N^{13}C, O2^{15}N) are bonded at the right atom (N^{13}C was an
  isonitrile), and 13CO2H, 15NO2 and CO^{18}OH export with the isotope on the right atom.
- A lone label never takes an H it doesn't write (HCHO exported as methanol). Lone NaNO2 is sodium nitrite (it was a
  nitro on Na), PhIO is iodosylbenzene PhI=O (it was a hypoiodite), Ph3PCH3Br is the phosphonium bromide (it was a
  pentavalent P–Br), and Pd/C is left unread (it was methyl-Pd). `balance()` no longer reads Grubbs II as I2 or the C
  of Pd/C.
- DMSO-d6, toluene-d8 and other deuterated solvents are set with an italic d and a lowered count, on arrows and in
  labels. A locant after a bracket is italic ((p-cymene), (o-tolyl), (m-CPBA), RuCl[(S,S)-TsDPEN](p-cymene)), and so
  is the i of Ti(OiPr)4 in a label. (DHQ)2PHAL lowers its 2, and a hydrate's figure stays on the line in a label
  (CeCl3·7H2O).

#### By-products

- A small by-product split off in a mechanism (H–B, H–Cl, H–Br, the methanol lost in an ester hydrolysis) is drawn
  flat, left to right with the H first. It used to keep the angle it left at, so it often stood on end.

#### Schemes and checks

- `S.balance()` no longer flags a reagent taken in and a by-product given off together (MeOH above, −H2O below an
  esterification), and reads the labels of `branch()` co-reagents and by-products as arrow text.
- `branch()` on a reaction arrow already placed by `row()` moves the rest of the row along instead of running the
  arrow into the next structure. check() reports a reaction arrow or its text that comes within 1 pt of a structure.
- `validate()`, `balance()` and `continuity()` accept what `row()` returned (its structures) for a step.
- check() names a curly arrow drawn from one step across a reaction arrow into the next.
- check() checks the valence and drawn lone pairs of Si, Ge, Sn, As, Se and Te as it does for C, N, O, S and P (it
  skipped them). Pentacoordinate silicates and SnCl2 pass; a neutral Si with three bonds or an Se⁺ with two is
  reported.
- check() no longer suggests `join()` for an uneven bond that comes from a molfile's own drawing.
- check() is about 2.5 times faster on a large scope table or a long scheme, with the same findings.
- check() reads NCS, TBHP, CDI, DIC, CSI, HATU, HBTU, BOP, TBAI, TBAB, NHS and DHP on a scheme arrow as the reagents
  they are, so a chlorination with NCS no longer says the Cl came from nowhere.
- check() counts water, ammonia, thioether and ether ligands (OH2, NH3, SMe2, OEt2) on a cycle station as neutral
  donors, as it does a CO drawn M–C≡O, and an alkene drawn with two lines to the metal as η². Such stations used to
  get the wrong oxidation state. Its trans-diaxial E2 test follows a chair turned with `rotate()`.
- check() notes a wedge or hash left on a three-coordinate carbocation or radical carbon, as in an SN1 drawn in
  steps.
- In an energy profile, a transition state of one pathway at the same point as a minimum of the other is labelled on
  its own side. A ΔG arrow with no clean place goes where its guides and label cross the fewest labels.
- check() accepts hypervalent iodine, bromine and chlorine (Dess–Martin periodinane, IBX, PhI(OAc)2, perchlorate drawn
  with bonds) and a lone salt (Bu4NF, NH4Cl) instead of reporting a valence fault.
- check() works out the oxidation state of a catalytic-cycle station drawn as a structure from its ligands, and holds
  the cycle's step names (oxidative addition, reductive elimination, transmetalation) to it, not only to states
  written on stations.
- check() reads a mechanism through a transition state drawn in brackets with ‡, comparing the arrows on the reactant
  with the product after it rather than with the TS. A 1,3-dipole (azide, nitrile oxide, diazo) drawn bent for its
  cycloaddition is no longer told to straighten, a fused epoxide, aziridine or bromonium is no longer called
  stereo-ambiguous, and `continuity()` no longer reports `join()`'s umbrella as drift.
- check() no longer says a carbon radical has no room after a radical takes an H drawn on a carbon from SMILES (NBS
  allylic bromination), or counts 10 electrons on an enolate carbon whose C=C attacks an alkyl halide placed nearer
  the other end of the double bond.
- check()'s advice for a centre left uneven by a ring opened with `unbond()` names `swing()` turns that even it out
  (one branch or two). For labels that meet on neighbouring chair atoms it names the bond to lengthen and the one to
  shorten.
- check()'s reagent rule reads aq., conc. and a molarity (6 M HCl) as water, so a hydrolysis is no longer told that
  its product's O comes from nowhere.
- In a row, a lone ion or radical (Br⁻, Na⁺, H3O⁺, Br•, CH3⁺) and a text item with subscripts or a charge (Br2, H⁺,
  "HA + H2O") sit with their letters on the arrow line, level with the + signs. They used to drop or rise by 1–2 pt.
- `scope_values()` takes an entry with numbers and headers as `scope()` does, and `scope_product()` takes a one-site
  core's group as R, Ar or X. An R value written with its ring position (4-OMe) gets an error saying what to give
  instead: the aryl (4-MeOC6H4) or a smiles column.
- In an energy profile, a ΔG arrow that finds no clean place between the levels (a second pathway's barrier beside two
  main-path arrows, as in the SN1/SN2 example) stands in its own column past another arrow and its label, with its
  guides drawn out to it; arrows that already placed cleanly don't move. A dashed guide that crosses another ΔG arrow
  is broken there instead of running through its head, and a second pathway's guide on a level the main path shares
  is drawn once, not as two dash patterns on one line.
- In the layout map, the boxes of orbital lobes and of a Newman projection's circle include their outline, a second
  pathway's ΔG arrow is marked `"path": 2`, and ring letters and frames carry their text.

### Style decisions

- Style points left open in earlier releases now follow Clayden and textbook practice unless bondline's way is clearly
  neater. The calls made for this release are below. The 1.0.0 entry that put the homolysis fishhooks on opposite
  sides no longer applies.
- The two fishhooks of a homolysis sit on one side of the bond, as Clayden draws them, their tails meeting as a V at
  the bond's middle.
- Reaction and resonance arrowheads keep their size, ChemDraw's default (about 0.76 of a bond long). That is the size
  most figures drawn in ChemDraw have, so Clayden's smaller heads were not followed.
- Equilibrium arrows (⇌, unequal and dashed ones too) are drawn as ChemDraw draws them. The half-head barb reaches as
  far from its shaft as a full head's, the halves are 0.23 of a bond apart and they are staggered; ChemDraw export
  carries the same spacing. bondline's old barbs were 1.6 times taller and crowded the pair.
- H⁺ and H₃O⁺ in conditions keep a plain superscript plus, as textbooks write them. Circled charges are for atoms in
  structures; type ⊕ for Clayden's form.
- δ+ and δ− keep their serif δ with a sans sign, as textbooks set them. The sign is a true minus, neater than the
  hyphen often used.
- A lone anion written with its O, N, S, P or C first (OMe, OR, CN, OAc) carries its charge before the label (⊖OMe,
  ⊖CN), as textbooks draw it; OMe⊖ read as a charge on the methyl. MeO⊖, NMe4⊕, BF4⊖, MgBr⊕ and Base⊖ are unchanged.
- A taxane's C15 methyls are drawn as a wedge (the upper one) and a hash, as textbooks draw them. Drawn plain, the
  pair reads as two more ring bonds crossing at C15. This is the one exception to plain bonds on a non-stereocentre.
- An X2 label with no bonds is the dihalogen X₂, as in text; a bonded X2 is still the numbered substituent X².
- These stay as bondline draws them, as the IUPAC or Clayden form or where textbooks disagree:
  - which bond of a stereocentre carries the wedge (out of a ring where possible, to a non-stereocentre), as textbooks
    wedge different bonds;
  - a wedge's narrow end on the stereocentre, small rings included (IUPAC);
  - gem-dimethyls and other non-stereocentres drawn with plain bonds, since a wedge would read as stereochemistry;
  - depth in a cage (morphinans, bornanes) shown by breaking the back bond rather than by bold wedges on the bridge.
    Both are accepted, and a broken bond claims no stereochemistry;
  - R¹ and R² as superscripts, counter-ions as separate ions with circled charges, and CO with its formal charges
    (⊖C≡O⊕), as in Clayden;
  - full square brackets where some figures use half brackets (ACS typesetting).
- The middle of a bond is the middle of the line as drawn, after it is shortened for labels, not the midpoint between
  the atoms. For a C–O bond the drawn middle sits a little towards the C.
- An arrow from an oxyanion's lone pair into its own C–O bond ends at the middle of that bond, as Clayden and most
  textbooks draw it. Some end it near the C.
- The aldehyde H stays implicit unless `explicit_h="CHO"` is given.
- An energy-profile arrow between two minima is labelled ΔG°, one from a transition state to a minimum ΔG‡, and one
  between two transition states ΔΔG‡. Values are in kJ mol⁻¹ unless `unit=` says otherwise. The energy axis has no
  numbers unless `scale=` is given, as in textbooks. When the axis carries the unit (the levels style, or `scale=`),
  the arrow labels leave it off.
- In energy profiles, a dashed guide ends on its arrow tip and keeps the same small gap from every other line it
  meets, both where it leaves its own curve and where it crosses another line.
- A second pathway in an energy profile is drawn in grey, with its labels and arrows in grey too, so the figure still
  reads in black and white. Computed profiles join the bar ends with dashed lines.

### Known limitations

- A 6,14-bridged morphinan without the 6-O (BU72) falls back to morphine's drawing and comes out badly; only the
  first pinane of Ipc2BH takes the template, and Alpine-Borane's 9-BBN crosses itself. A tropane with a group on C6 or C7 other than an epoxide (anisodamine), an oxetane
  taxane without the 1-OH, 2-O and 4-acyl groups, and a cyclopentadiene Diels–Alder adduct with a group on the bridge
  or a bridgehead get RDKit's layout. Pin such a molecule with `xy=` to match a picture.
- Bridged cages with no curated drawing (lycopodine, longifolene, cedrol, patchoulol, aspidospermine, cephalotaxine,
  ryanodine, batrachotoxin, aconitine) get RDKit's flat layout, which can be cramped or have bonds crossing; RDKit has
  only one layout for them. Hexahelicene and [2.2]paracyclophane need a crossing or two stacked rings, which bondline
  can't draw yet; their flat layouts overlap (check() names them). Large macrocycles (bryostatin, avermectin, humulene) can have long or crowded bonds. Pin them with `xy=`.
- Amlodipine and felodipine put the aryl's Cl 0.66 BU from the ester's C=O (check() reports it); a clean drawing needs
  the dihydropyridine's C4 at the top with the aryl upright.
- In ATP and longer polyphosphates the P–O–P links stay bent, so neighbouring O and OH labels can crowd (check()
  names them).
- A proline iminium drawn `like=` its enamine runs the chain into the acid (check() names it); draw it `like=` proline
  or without `like=`.
- A dative bond between two labels that both have other bonds (Cl–Au←PPh3, PhAu←PMe3) isn't lengthened to clear
  them; check() names it and gives the fix (`length=1.6, free=True`).
- A pinned drawing keeps its R/S for `sdf()` and `stereo_report()` but not its E/Z, and its molfile and ChemDraw export
  carry no stereo at centres drawn without a wedge.
- An oxymorphone or other 14-hydroxymorphinan drawn `like=` morphine keeps morphine's N position, so its 14-OH runs
  into a bond; draw it without `like=`. Fluticasone propionate's two C17 carbonyls come out 0.59 BU long (check()
  reports it); pin them. A linear peptide such as Leu-enkephalin can fold back on itself; `check()`
  reports it, and pins fix it.
- In an SN1 drawn in steps, `release()` leaves a wedge on the planar carbocation, and the next `join()` gives one
  enantiomer. check() notes the wedge; draw the cation's bonds plain.
- Charges aren't placed round a step's curly arrows: an OH₂⁺ with an arrow into its bond can have its ⊕ in the arrow's
  curl (check() reports it). Deprotonate the other H, or change the geometry. A homolysis at a crowded quaternary
  carbon (AIBN's C–N bond) still loops, and a 1,2-shift arrow ends with a tight curl onto its carbon rather than an
  even arch.
- A crowded alkoxy radical fragmentation (tBuO•) and a 5-exo radical cyclisation drawn product first can still have
  a fishhook touching a bond or looping; check() flags them.
- A step where one ring forms beside another that breaks (a Payne rearrangement, an epoxide migration) can't be drawn
  keeping atom identities: `join()` won't close a ring, and drawing it product first leaves the old ring to re-close.
  A ring of more than eight atoms left by breaking a fusion bond (decalin's ten-ring) is not redrawn regular.
- A lone HSO5⁻, IO4⁻ or ClO2 exports with the wrong bonding, because RDKit's valence rules don't allow the
  right one, and a lone C6F5 exports as C6HF5 (as a lone Ph exports as benzene). `formula()` counts them right.
- Some lone reagents are still unread and export as `*`: K2Cr2O7, Na2S2O3, Me2SO4, B2pin2, D2SO4, InCl3, Ba(OH)2,
  Me3S(O)I, Cp2TiCl2 and Pd(PPh3)4.
- `C[Mg:1]Br` is contracted to one MeMgBr label carrying the map number, leaving no C–Mg bond for an arrow. Map the C
  too (`[CH3:2][Mg:1]Br`).
- A Newman projection with bare back bonds turned near the front ones (`back_rot=100`) runs them into the front
  labels; check() names them.
- Two energy profiles in one Scene overlap; draw them side by side, or use `path2=`. A ΔG arrow with no clean place,
  even in a column of its own, still runs its guide through a label: three main ΔG arrows plus a second pathway's, or
  the levels style's guide past TS2 (check() names it; give that value in the caption or drop the arrow). Gaussian
  composite methods (G4, CBS-QB3) aren't read as composites: a frequency file gives the B3LYP step's G. ORCA's level of
  theory isn't read, so mixed ORCA levels aren't flagged.
- ChemDraw export: a 2+ or 2− charge is free text, not tied to its atom; arrows, reactants and products aren't grouped
  as reaction steps, so reaction-aware tools see loose objects; a Newman projection is exported as loose fragments
  (ChemDraw draws a Newman as art, not as atoms). `save("fig.cdxml", layout=...)` writes no layout map. RDKit's
  ChemDraw reader loses a stereocentre next to an abbreviation (CO2Et, OMe, CF3, Bpin) in these files; Indigo reads it.
- In the layout map, a structure drawn over a reaction arrow is boxed with the arrow, not atom by atom.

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
- `kekule=True` can't draw 1,4-dihydropyridine, 4H-pyran or 2-pyridone; set their bond orders by hand. Fixed in
  1.2.0.
- The suffix spellings OBu-t and Bu-t export as `*` (write Ot-Bu, t-Bu). A label typed POMe2 is misread; write Me2PO.
  Fixed in 1.2.0.
- A P(O)R2 label drawn to the left of its bond reads Me₂(O)P, and Ph2PO reads Ph₂(O)P. Fixed in 1.2.0.
- `formula()` counts only `.charge` in the net charge, not a sign typed on a label, while `to_rdkit()` reads that
  sign. Set `.charge` for the chemistry. Fixed in 1.2.0.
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
