# Limits and troubleshooting

- [Known limits](#known-limits)
- [Troubleshooting](#troubleshooting)
- [Reporting a problem](#reporting-a-problem)

## Known limits

- Bridged skeletons without a hand-made drawing come out flat. [The list of ones that have it](structures.md#bridged-and-caged-skeletons) keeps growing, and in the meantime you can give Claude a picture or a ChemDraw file to match.
- Macrocycles get RDKit's layout. It's correct, but large ones (bryostatin, avermectin) can have long or crowded bonds. Hexahelicene and [2.2]paracyclophane need stacked rings, which bondline can't draw yet. Claude can pin any of these to a picture you give it.
- ChemDraw export hasn't been checked in ChemDraw itself yet. ChemDraw files can be read for their molecules only, not yet for arrows, text or whole schemes. Molfiles work both ways. See [ChemDraw documents](import-export.md#chemdraw-documents-cdxml).
- Mechanism checks skip steps where an arrow touches a metal. See [What isn't checked](checks.md#what-isnt-checked).
- 3D models can't be made for metal complexes, salts, hydrates or anything else in more than one piece, or for anything MMFF94 has no parameters for. For the models it does make, the energy in the file is an MMFF94 force-field value in the gas phase.
- Computed energy profiles read Gaussian and ORCA output only. Free energies are used as the program reports them, without a quasi-harmonic correction.
- Box comments and the 3D viewer need [Claude Science](claude-science.md). Without it, describe the part of the figure in words, and open SDF files in your own viewer.

## Troubleshooting

### Claude says the installed copy looks out of date or incomplete

The installed files don't match the version they claim to be, usually because an update or upload stopped part way. Reinstall the plugin (see [Installation](../../README.md#installation)). If you're on the latest version and Claude is still using an older one, see the next entry.

### A new release is out but Claude still uses the old one

Sync automatically can lag by a few hours. Update by hand as described in [Updates](../../README.md#updates). To see which version a chat is using, ask Claude for `bondline.__version__`.

### The first figure in a chat is slow

The first run installs RDKit and matplotlib with pip if they're missing. After that everything runs offline.

### pip can't install RDKit

Some managed machines block it. Install `rdkit` and `matplotlib` yourself in the Python that Claude uses, or ask your IT team to allow them.

### A named compound has the wrong stereochemistry

Claude checks every stereocentre against PubChem or ChEMBL where it can reach them. If it can't, or the name is ambiguous, give a SMILES string or a molfile.

### The figure is crowded

Ask for it spread out: "two rows", "more space between the steps", "make the profile taller".

### Figures come out different sizes in Word or PowerPoint

Insert each one at its natural size instead of stretching it to fit. Every figure uses the same bond length and font size, and at natural size they all match.

### Something in a figure is wrong

Tell Claude what's wrong and where it is, and it redraws the figure. If the fault would turn up in other figures too, it offers to fix bondline itself. See [Fixing a figure](asking.md#fixing-a-figure).

## Reporting a problem

Bug reports and suggestions are welcome as [issues](https://github.com/montybwolfe/bondline/issues). The most useful ones include the request you gave Claude, the figure you got, and what you expected instead. Release notes and known issues are in [CHANGES.md](../../skills/bondline/CHANGES.md).

---

← [Chemistry checks](checks.md) · [Contents](../../README.md#contents)
