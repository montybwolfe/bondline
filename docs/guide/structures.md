# Structures and stereochemistry

- [From a name, SMILES or molfile](#from-a-name-smiles-or-molfile)
- [Stereochemistry](#stereochemistry)
- [Labels and abbreviations](#labels-and-abbreviations)
- [Bridged and caged skeletons](#bridged-and-caged-skeletons)
- [Organometallics](#organometallics)
- [Limits](#limits)

## From a name, SMILES or molfile

> Draw morphine, strychnine, reserpine, quinine, penicillin G and cholesterol.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/structures-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/structures.png" alt="Morphine, strychnine, reserpine, quinine, penicillin G and cholesterol" width="79%">
  </picture>
</p>

Usually the name is all Claude needs. For anything Claude can't write out with certainty (most natural products and drugs), it gets the isomeric SMILES from PubChem or ChEMBL and checks every stereocentre against the known configuration before drawing. You can also give it a SMILES string, or attach a molfile exported from ChemDraw:

> Draw this. Keep the layout from the file.

A ChemDraw molfile keeps its layout, wedges, charges, abbreviations and isotopes. A 3D SDF (from PubChem, say) gets a fresh 2D layout but keeps its stereochemistry. Salts and mixtures have their parts drawn side by side.

Script: [structures.py](../showcase/structures.py)

## Stereochemistry

> Draw the four stereoisomers of threonine, with each one's configuration under it.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/stereo-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/stereo.png" alt="L-threonine (2S,3R), D-threonine (2R,3S), L-allo-threonine (2S,3S) and D-allo-threonine (2R,3R)" width="60%">
  </picture>
</p>

Wedges and hashes come from the structure, and the R/S and E/Z labels are read back off the finished drawing. They describe what's actually on the page. If that isn't what was meant, Claude fixes the drawing.

The conventions are ChemDraw's and IUPAC's: the narrow end of a wedge on the stereocentre, wedges placed on bonds to non-stereocentres where possible, ring-fusion hydrogens on steroids drawn straight up or down. A stereocentre drawn without a wedge counts as unspecified.

Things you can ask for:

- "Draw it as the enantiomer" or "the (Z)-isomer".
- "Show the H at the ring fusion."
- "Use a wavy bond for the undefined centre."
- "Draw the aldehyde H explicitly." (It's implicit by default, as in most papers.)

Script: [stereo.py](../showcase/guide/stereo.py)

## Labels and abbreviations

Write labels the way you'd say them: OMe, CO2Me, NHBoc, tBu, OTBS, Ar, R1. Subscripts, italic prefixes (*t*Bu) and which way a label reads (MeO on the left, OMe on the right) are handled for you. So are charges and lone pairs: "draw the lone pairs on the oxygen" puts them there, and circled charges are the default (ask for plain + and − if you prefer).

Common groups (NO2, CF3, OTf, TMS and other silyl groups, Bpin) are written as labels automatically. Bulky phosphines such as BINAP, XPhos and Xantphos get PPh2, PCy2 or PtBu2 labels where drawing every atom would be crowded, but PPh3 stays drawn out. You can ask for more or fewer:

> Draw it with the esters and the Boc group written as labels.

> Draw every atom, no abbreviations.

Heteroatoms can be coloured ("colour the heteroatoms"), and any part of a structure can be highlighted. See [Highlighting and atom maps](highlighting.md).

## Bridged and caged skeletons

Bridged and caged molecules have a standard textbook drawing, and automatic 2D layout almost never finds it. bondline has hand-made drawings for the families below, and asking for any member by name gives you the usual textbook picture:

| Skeleton | Examples |
| --- | --- |
| Morphinan | morphine, codeine, thebaine, dextromethorphan, butorphanol |
| 14-Hydroxymorphinan | oxycodone, oxymorphone, naloxone, naltrexone, nalbuphine |
| Orvinol | buprenorphine, etorphine, diprenorphine, thevinone |
| Strychnos | strychnine, brucine |
| Penam, cephem, carbapenem | penicillins, cefalexin, ceftriaxone, imipenem, meropenem, all with the β-lactam drawn the same way |
| Tropane and nortropane | cocaine, atropine, scopolamine, tropinone, tropine, trospium |
| Ergoline | LSD, lysergic acid, ergometrine, ergotamine, pergolide, cabergoline |
| Bornane | camphor, borneol, camphorsultam |
| Pinane | α- and β-pinene, verbenone, myrtenol, nopinone |
| Norbornene with a fused ring | cyclopentadiene's *endo* and *exo* Diels–Alder adducts |
| Gonane | steroids, aza- and oxa-steroids |
| Oleanane | pentacyclic triterpenes |
| Lupane and hopane | betulin, betulinic acid, lupeol |
| Taxane | paclitaxel, docetaxel, cabazitaxel, larotaxel, baccatin III, taxadiene |
| 7-Azanorbornane | epibatidine |
| Naphthacene | tetracyclines and anthracyclines, as a straight row of four hexagons |

Norbornane, adamantane and cubane come from RDKit's own templates. Where two bonds cross, the one behind is broken.

> Draw paclitaxel, with the esters written as OAc and OBz.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/taxanes-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/taxanes.png" alt="Paclitaxel drawn the textbook way, ring A on the left, the eight-membered ring B with the C15 gem-dimethyl as a wedge and a hash, ring C on the right with the oxetane below" width="35%">
  </picture>
</p>

Script: [taxanes.py](../showcase/guide/taxanes.py)

> Draw buprenorphine, LSD and betulin.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/templates-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/templates.png" alt="Buprenorphine with its etheno bridge hashed behind ring C and the nitrogen bridge crossing in front, LSD as the flat ergoline, and betulin as a lupane with ring E a pentagon" width="78%">
  </picture>
</p>

Script: [templates.py](../showcase/guide/templates.py)

For a skeleton that isn't on the list yet, you get RDKit's flat layout and Claude will tell you so. Give it a picture or a ChemDraw file and it'll pin the atoms where the picture has them.

## Organometallics

> Draw ferrocene, titanocene dichloride and (benzene)chromium tricarbonyl.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/organometallics-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/organometallics.png" alt="Ferrocene, Cp2TiCl2 and (η6-benzene)Cr(CO)3" width="37%">
  </picture>
</p>

Sandwich and half-sandwich complexes, η-bonding, bent metallocenes and the usual geometries (square planar, octahedral, trigonal bipyramidal, tetrahedral) all work. A four-coordinate metal that isn't in a ring is drawn square planar, and the square-planar SMILES tag picks *cis* or *trans* (cisplatin is `Cl[Pt@SP1](Cl)([NH3])[NH3]`). Write ligands the way you normally would: PPh3, L2Pd, LnNi(II).

Script: [organometallics.py](../showcase/guide/organometallics.py)

## Limits

- Macrocycles use RDKit's layout. It's correct, but often not how you'd draw them by hand.
- Bridged skeletons without a template are drawn flat (see above).

---

Previous: [Asking for figures](asking.md) · [Contents](../../README.md#contents) · Next: [Mechanisms](mechanisms.md)
