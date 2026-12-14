# <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/icon.png" alt="" width="40" align="top"> bondline

A natural-language chemistry engine for Claude.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/named-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/named.png" alt="Paclitaxel, imipenem and cocaine, each drawn from its name" width="560">
  </picture>
</p>

Ask Claude for a molecule, a mechanism or a whole synthesis and bondline draws it in one consistent style, much like ChemDraw with its ACS 1996 settings. Every figure is checked before you see it: valences and charges, stereocentres against their CIP labels, and whether each curly arrow moves electrons from somewhere sensible to somewhere else sensible.

It works best with Claude Science turned on, but can be used fine without it (Claude Science requires a paid plan).

## Installation

### claude.ai and the desktop app

On the Plugins page (claude.ai/plugins), choose Add › Add marketplace, enter `montybwolfe/bondline` and add bondline. With Sync automatically turned on, you'll get new releases as they come out. It works in Cowork too, and in Claude Code when you're signed in with the same account.

If your organisation doesn't let you add marketplaces, or you'd rather stay on one version, download `bondline-<version>.zip` from [Releases](https://github.com/montybwolfe/bondline/releases) and use Add › Upload plugin instead. Uploaded copies don't update. You'll need to upload each new zip yourself.

### Claude Code

```
/plugin install bondline --marketplace montybwolfe/bondline
```

On older versions of Claude Code:

```
/plugin marketplace add montybwolfe/bondline
/plugin install bondline@bondline
```

Or clone the repo and run `claude --plugin-dir path/to/bondline`.

## Quick start

Once it's installed, ask Claude in plain words. For example:

- "Draw morphine"
- "Show the mechanism of the Robinson annulation"
- "Draw the catalytic cycle for a Suzuki coupling"
- "Make a scope table from this CSV"
- "Plot the free-energy profile from these Gaussian logs"
- "Export that to ChemDraw"

[Asking for figures](docs/guide/asking.md) has tips on getting what you want first time, giving your own mechanism step by step, and fixing a figure you don't like.

## Contents

<!-- contents -->
- [Asking for figures](docs/guide/asking.md)
  - [Describing what you want](docs/guide/asking.md#describing-what-you-want)
  - [Redrawing a sketch, photo or slide](docs/guide/asking.md#redrawing-a-sketch-photo-or-slide)
  - [Giving your own mechanism step by step](docs/guide/asking.md#giving-your-own-mechanism-step-by-step)
  - [Fixing a figure](docs/guide/asking.md#fixing-a-figure)
  - [Getting the script](docs/guide/asking.md#getting-the-script)
- [Structures and stereochemistry](docs/guide/structures.md)
  - [From a name, SMILES or molfile](docs/guide/structures.md#from-a-name-smiles-or-molfile)
  - [Stereochemistry](docs/guide/structures.md#stereochemistry)
  - [Labels and abbreviations](docs/guide/structures.md#labels-and-abbreviations)
  - [Bridged and caged skeletons](docs/guide/structures.md#bridged-and-caged-skeletons)
  - [Organometallics](docs/guide/structures.md#organometallics)
  - [Limits](docs/guide/structures.md#limits)
- [Mechanisms](docs/guide/mechanisms.md)
  - [Polar mechanisms](docs/guide/mechanisms.md#polar-mechanisms)
  - [Stereospecific steps](docs/guide/mechanisms.md#stereospecific-steps)
  - [Pericyclic reactions](docs/guide/mechanisms.md#pericyclic-reactions)
  - [Radical reactions](docs/guide/mechanisms.md#radical-reactions)
  - [Resonance](docs/guide/mechanisms.md#resonance)
  - [Where arrows start and end](docs/guide/mechanisms.md#where-arrows-start-and-end)
  - [What gets checked](docs/guide/mechanisms.md#what-gets-checked)
- [Schemes and syntheses](docs/guide/schemes.md)
  - [Multistep syntheses](docs/guide/schemes.md#multistep-syntheses)
  - [Reagents and conditions](docs/guide/schemes.md#reagents-and-conditions)
  - [Layout](docs/guide/schemes.md#layout)
  - [Retrosynthesis](docs/guide/schemes.md#retrosynthesis)
- [Catalytic cycles](docs/guide/cycles.md)
  - [Drawing a cycle](docs/guide/cycles.md#drawing-a-cycle)
  - [Options](docs/guide/cycles.md#options)
- [Substrate-scope tables](docs/guide/scope-tables.md)
  - [From a CSV or a list](docs/guide/scope-tables.md#from-a-csv-or-a-list)
  - [Columns](docs/guide/scope-tables.md#columns)
  - [R groups](docs/guide/scope-tables.md#r-groups)
  - [Options](docs/guide/scope-tables.md#options)
- [Energy profiles](docs/guide/energy-profiles.md)
  - [Textbook profiles](docs/guide/energy-profiles.md#textbook-profiles)
  - [Two pathways on one set of axes](docs/guide/energy-profiles.md#two-pathways-on-one-set-of-axes)
  - [From Gaussian or ORCA output](docs/guide/energy-profiles.md#from-gaussian-or-orca-output)
  - [Options](docs/guide/energy-profiles.md#options)
  - [What gets checked](docs/guide/energy-profiles.md#what-gets-checked)
- [Conformations, orbitals and teaching marks](docs/guide/teaching.md)
  - [Chairs and Newman projections](docs/guide/teaching.md#chairs-and-newman-projections)
  - [Orbitals](docs/guide/teaching.md#orbitals)
  - [Teaching marks](docs/guide/teaching.md#teaching-marks)
- [Highlighting and atom maps](docs/guide/highlighting.md)
  - [Highlighting by substructure](docs/guide/highlighting.md#highlighting-by-substructure)
  - [Atom-map numbers](docs/guide/highlighting.md#atom-map-numbers)
- [Exporting to ChemDraw and other formats](docs/guide/export.md)
  - [Image formats](docs/guide/export.md#image-formats)
  - [ChemDraw documents (CDXML)](docs/guide/export.md#chemdraw-documents-cdxml)
  - [Molfiles](docs/guide/export.md#molfiles)
  - [3D models](docs/guide/export.md#3d-models)
- [Claude Science](docs/guide/claude-science.md)
  - [Commenting on part of a figure](docs/guide/claude-science.md#commenting-on-part-of-a-figure)
  - [3D models](docs/guide/claude-science.md#3d-models)
  - [Conformations](docs/guide/claude-science.md#conformations)
  - [Without Claude Science](docs/guide/claude-science.md#without-claude-science)
- [Chemistry checks](docs/guide/checks.md)
  - [An example](docs/guide/checks.md#an-example)
  - [What's checked](docs/guide/checks.md#whats-checked)
  - [Drawing it your way](docs/guide/checks.md#drawing-it-your-way)
  - [What isn't checked](docs/guide/checks.md#what-isnt-checked)
- [Limits and troubleshooting](docs/guide/limits.md)
  - [Known limits](docs/guide/limits.md#known-limits)
  - [Troubleshooting](docs/guide/limits.md#troubleshooting)
  - [Reporting a problem](docs/guide/limits.md#reporting-a-problem)
<!-- /contents -->

## Gallery

Each of these came from the request above it. The scripts behind them are in [docs/showcase](docs/showcase).

### Mechanisms

> Show the mechanism of the Robinson annulation of 2-methylcyclohexane-1,3-dione with methyl vinyl ketone, hydroxide in water, every step including the proton transfers.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/mechanism-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/mechanism.png" alt="Robinson annulation mechanism to the Wieland–Miescher ketone" width="85%">
  </picture>
</p>

Curly arrows start and finish where Clayden draws them: from the middle of a bond or from a lone pair, and into the middle of the new bond. More in [Mechanisms](docs/guide/mechanisms.md).

### Syntheses

> Draw the Takasago synthesis of (−)-menthol from myrcene, with the reagents and conditions on each arrow.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/synthesis-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/synthesis.png" alt="Takasago synthesis of (−)-menthol" width="80%">
  </picture>
</p>

More in [Schemes and syntheses](docs/guide/schemes.md).

### Catalytic cycles

> Draw the catalytic cycle for the Suzuki coupling of 4-bromoanisole with phenylboronic acid, Pd(PPh3)2 as the catalyst, with every PPh3 drawn out and each step named.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/cycle-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/cycle.png" alt="Suzuki coupling of 4-bromoanisole and phenylboronic acid, catalysed by Pd(PPh3)2, each PPh3 drawn in full" width="72%">
  </picture>
</p>

More in [Catalytic cycles](docs/guide/cycles.md).

### Substrate-scope tables

> Make a scope table from this CSV, under the general scheme for the transfer hydrogenation. Group it into aryl and heteroaryl ketones and put the conditions in a footnote.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/scope-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/scope.png" alt="Substrate-scope table for the asymmetric transfer hydrogenation of aryl and heteroaryl methyl ketones" width="88%">
  </picture>
</p>

The yields and ee values are made up for the example. More in [Substrate-scope tables](docs/guide/scope-tables.md).

### Energy profiles

> Draw a free-energy profile for the SN1 solvolysis of *tert*-butyl bromide in ethanol, with both transition states drawn out and the barriers marked. Make up sensible energies.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/profile-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/profile.png" alt="Free-energy profile for the SN1 solvolysis of tert-butyl bromide in ethanol, with both transition states drawn and the barriers labelled" width="88%">
  </picture>
</p>

Or straight from Gaussian or ORCA output:

> Plot the free-energy profile for F⁻ + CH3Cl in water from these Gaussian logs. Use the def2-TZVP single points for the electronic energies, and give G at 1 M.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gaussian-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gaussian.png" alt="Computed free-energy profile for F⁻ + CH₃Cl → CH₃F + Cl⁻ in water, read from Gaussian output, with a barrier of 63.8 and a reaction free energy of −53.5 kJ/mol" width="52%">
  </picture>
</p>

More, including the log lines this one was read from, in [Energy profiles](docs/guide/energy-profiles.md).

### Chemistry checks

> Draw the protonation of acetone, with the curly arrow going from the H⁺ to the oxygen.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/check-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/check.png" alt="A protonation of acetone drawn with the arrow from H+, flagged by the check, and the corrected version" width="58%">
  </picture>
</p>

Anything the checker finds is a suggestion. If you meant the step to look that way, say so and Claude will draw it as you asked. More in [Chemistry checks](docs/guide/checks.md).

### Highlighting and atom maps

> Draw aspirin, benzocaine and coumarin with every ester picked out in red, lactones included.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/highlight-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/highlight.png" alt="Aspirin, benzocaine and coumarin with each ester's C(=O)O drawn in red" width="55%">
  </picture>
</p>

You can describe what to highlight in words or give a SMARTS pattern. Put atom-map numbers in a SMILES and you can write steps like "lp on 1 → C2" straight away, with no numbered drawing first. More in [Highlighting and atom maps](docs/guide/highlighting.md).

### 3D models and conformations

> Show me butane anti, gauche, eclipsed and fully eclipsed as 3D models.

<p align="center">
  <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/butane-3d.png" alt="Butane viewed down the C2–C3 bond in the anti, gauche, eclipsed and fully eclipsed conformations" width="66%">
</p>

With Claude Science on, single structures and the final products of a scheme also come as 3D models you can turn round in the chat. You can comment on part of a figure by drawing a box round it, too. More in [Claude Science](docs/guide/claude-science.md).

### Orbitals, conformations and organometallics

> Draw the p orbitals of a C=O π bond, the empty p orbital of the *tert*-butyl cation, singlet dichlorocarbene and the nitrogen lone pair of methylamine. Add a chair, a Newman projection and (benzene)chromium tricarbonyl.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gallery-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gallery.png" alt="p orbitals of a C=O pi bond, the tert-butyl cation, singlet dichlorocarbene and methylamine's lone pair; a chair, a Newman projection and (benzene)chromium tricarbonyl" width="52%">
  </picture>
</p>

More in [Conformations, orbitals and teaching marks](docs/guide/teaching.md) and [Structures and stereochemistry](docs/guide/structures.md#organometallics).

### Teaching marks

> Mark the nucleophilic carbon of cyclohexanone's enolate and the electrophilic sites of methyl vinyl ketone, and point out where the enolate adds in a Michael addition.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/teaching-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/teaching.png" alt="Cyclohexanone enolate with a red Nu dot and methyl vinyl ketone with blue E dots and a pointer to the beta carbon" width="44%">
  </picture>
</p>

### ChemDraw export

> Export that mechanism to ChemDraw so I can tweak it.

Any figure can be saved as a ChemDraw file you can edit. The structures are real structures, the arrows stay attached to their atoms, and the text and conditions can be changed. It hasn't been tested in ChemDraw itself yet. If something comes out wrong, please [open an issue](https://github.com/montybwolfe/bondline/issues). More in [Exporting to ChemDraw and other formats](docs/guide/export.md).

## New in 1.2.0

- Curly arrows start and end where textbooks put them ([Mechanisms](docs/guide/mechanisms.md#where-arrows-start-and-end)).
- Chemistry checks on every mechanism, as suggestions you can override ([Chemistry checks](docs/guide/checks.md)).
- Energy profiles, as textbook curves or computed levels, and straight from Gaussian or ORCA output ([Energy profiles](docs/guide/energy-profiles.md)).
- Substrate-scope tables from a CSV or a list ([Substrate-scope tables](docs/guide/scope-tables.md)).
- ChemDraw (CDXML) export of whole figures ([Exporting](docs/guide/export.md#chemdraw-documents-cdxml)).
- Claude Science: comment on part of a figure, and 3D models with a choice of conformation ([Claude Science](docs/guide/claude-science.md)).
- Atom-map numbers as atom handles, and highlighting by SMARTS pattern ([Highlighting and atom maps](docs/guide/highlighting.md)).
- Textbook drawings for more bridged skeletons: taxanes, tropanes, cephems and carbapenems, orvinols, ergolines, pinanes, lupanes, epibatidine and the tetracyclines ([Structures](docs/guide/structures.md#bridged-and-caged-skeletons)).
- SN2 steps drawn with the inversion, and homolysis fishhooks as mirror-image arches.

The full list is in [CHANGES.md](https://github.com/montybwolfe/bondline/blob/main/skills/bondline/CHANGES.md).

## Requirements

Python 3 with matplotlib and RDKit. If either is missing, the plugin installs it with pip the first time it runs. It also puts a `bondline.pth` file in site-packages, and after that `import bondline` works from any script. Everything is drawn offline. The only network use is Claude looking a compound up on PubChem or ChEMBL to check its structure.

## Tests

```
python3 skills/bondline/tests/run.py
```

This redraws about 200 reference figures and compares them with the stored output.

## Licence

MIT
