# Importing and exporting

- [Image formats](#image-formats)
- [ChemDraw documents (CDXML)](#chemdraw-documents-cdxml)
  - [Reading ChemDraw files](#reading-chemdraw-files)
- [Molfiles](#molfiles)
- [3D models](#3d-models)

## Image formats

By default you get a PNG at 1200 ppi of its true size. Bonds are 14.4 pt long, as in ChemDraw's ACS 1996 settings. If you put several figures in one document at their natural size, they all match and nothing needs rescaling. SVG and PDF are there if you need them:

> Give me that as an SVG.

> Make a print-ready PDF.

The PDF is A4.

## ChemDraw documents (CDXML)

> Export that mechanism to ChemDraw so I can tweak it.

You get a `.cdxml` file alongside the PNG: the whole figure as an editable ChemDraw document, at the same size and with the same ACS 1996 settings.

- Structures are real ChemDraw structures with their wedges, charges, radicals and double-bond positions. A label such as CO2Me becomes a ChemDraw abbreviation with its atoms inside, and Check Structure and Structure to Name see the full molecule.
- Charges, radicals and lone pairs are ChemDraw symbols attached to their atoms.
- A curly arrow that's a single arc becomes a ChemDraw arc arrow tied to its start and end, and it follows them when you move things around. S-shaped arrows and most fishhooks are free curves with heads.
- Reaction arrows (including equilibrium, resonance, crossed and multistep arrows), conditions and captions stay editable.
- Things ChemDraw has no object for, such as a delocalised ring's circle, brackets, orbitals and retrosynthetic arrows, come across as drawn shapes.

> [!NOTE]
> The CDXML export hasn't been checked in ChemDraw itself yet. Every test figure exports, validates against the CDXML specification, and reads back correctly in RDKit's and Indigo's ChemDraw readers. A few details may look slightly different when ChemDraw opens the file: a charge might show twice, and some half-arrowheads or the side a double bond is drawn on could be flipped. If you see anything like that, please [open an issue](https://github.com/montybwolfe/bondline/issues).

### Reading ChemDraw files

> Here's my ChemDraw file. Draw the second structure with its ester highlighted.

Claude can read the molecules in a `.cdxml` file you give it. Each structure keeps the layout, wedges, charges and abbreviations (CO2Me, NHAc) you drew. For now only molecules are read: reaction arrows, curly arrows, text and the layout of a whole scheme aren't. Reading whole reactions is planned. Metal complexes drawn with η bonds may need tidying after import.

## Molfiles

Molfiles work both ways, one structure at a time:

> Give me a molfile of the product.

> Draw the structure in this molfile.

An exported molfile expands labels into their atoms (OMe becomes O and C) and uses V3000 where it needs dative bonds. An imported ChemDraw molfile keeps its own layout, wedges, charges, abbreviations and isotopes.

## 3D models

> Give me a 3D model of strychnine.

You get an SDF file with hydrogens and full stereochemistry, optimised with MMFF94. It opens in Avogadro, PyMOL, ChimeraX and most other molecular viewers, and in claude.ai's 3D viewer with [Claude Science](claude-science.md#3d-models) turned on. You can ask for a particular conformation too.

---

← [Highlighting and atom maps](highlighting.md) · [Contents](../../README.md#contents) · [Claude Science](claude-science.md) →
