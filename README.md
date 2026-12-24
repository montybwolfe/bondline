# <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/icon.png" alt="" width="40" align="top"> bondline

A natural-language chemistry engine for Claude.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/named-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/named.png" alt="Paclitaxel, imipenem and cocaine, each drawn from its name" width="570">
  </picture>
</p>

Ask Claude for a molecule, a mechanism or a whole synthesis, and it draws it with bondline in one consistent style, much like ChemDraw with its ACS 1996 settings. It also does catalytic cycles, substrate-scope tables and reaction energy profiles, which it can build straight from Gaussian or ORCA output, and it reads and writes ChemDraw files. Every figure is checked before you see it: valences and charges, stereocentres against their CIP labels, and whether each curly arrow moves electrons from somewhere sensible to somewhere else sensible.

It works best with Claude Science\* turned on, but everything except the Claude Science extras works without it.

<sub>\*Claude Science needs a paid plan.</sub>

## Installation

### claude.ai and the desktop app

On the Plugins page (claude.ai/plugins), choose Add › Add marketplace, enter `montybwolfe/bondline` and add bondline. With Sync automatically turned on, new releases reach you on their own, though it can take a few hours (see [Updates](#updates)). It works in Cowork too, and in Claude Code when you're signed in with the same account.

bondline runs code, so Claude needs code execution. It's on by default. If Claude says it can't run code, turn on Code execution and file creation (Create and edit files in newer settings) under Settings › Capabilities.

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

Updating, update notices, using your own changed copy and uninstalling are covered under [Updates](#updates).

## Quick start

Once it's installed, ask Claude in plain words. For example:

- "Draw morphine"
- "Show the mechanism of the Robinson annulation"
- "Draw the catalytic cycle for a Suzuki coupling"
- "Make a scope table from this CSV"
- "Plot the free-energy profile from these Gaussian logs"
- "Export that to ChemDraw"

You get the figure first, then a sentence or two on the chemistry that matters, and at most one offer. Ask Claude to explain a mechanism step by step and it will, in as much detail as you want. If you ask for something that's chemically wrong, Claude draws it your way, says briefly what's wrong and offers the corrected version. Small changes to a figure ("move the base closer") are just redrawn.

[Asking for figures](docs/guide/asking.md) has tips on getting what you want first time, giving your own mechanism step by step, and fixing a figure you don't like.

## Contents

<!-- contents -->
<details>
<summary><a href="docs/guide/asking.md">Asking for figures</a></summary>

- [Describing what you want](docs/guide/asking.md#describing-what-you-want)
- [Redrawing a sketch, photo or slide](docs/guide/asking.md#redrawing-a-sketch-photo-or-slide)
- [Giving your own mechanism step by step](docs/guide/asking.md#giving-your-own-mechanism-step-by-step)
- [Fixing a figure](docs/guide/asking.md#fixing-a-figure)
- [Getting the script](docs/guide/asking.md#getting-the-script)

</details>
<details>
<summary><a href="docs/guide/structures.md">Structures and stereochemistry</a></summary>

- [From a name, SMILES or molfile](docs/guide/structures.md#from-a-name-smiles-or-molfile)
- [Stereochemistry](docs/guide/structures.md#stereochemistry)
- [Labels and abbreviations](docs/guide/structures.md#labels-and-abbreviations)
- [Bridged and caged skeletons](docs/guide/structures.md#bridged-and-caged-skeletons)
- [Organometallics](docs/guide/structures.md#organometallics)
- [Limits](docs/guide/structures.md#limits)

</details>
<details>
<summary><a href="docs/guide/mechanisms.md">Mechanisms</a></summary>

- [Polar mechanisms](docs/guide/mechanisms.md#polar-mechanisms)
- [Stereospecific steps](docs/guide/mechanisms.md#stereospecific-steps)
- [Pericyclic reactions](docs/guide/mechanisms.md#pericyclic-reactions)
- [Radical reactions](docs/guide/mechanisms.md#radical-reactions)
- [Resonance](docs/guide/mechanisms.md#resonance)
- [Where arrows start and end](docs/guide/mechanisms.md#where-arrows-start-and-end)
- [What gets checked](docs/guide/mechanisms.md#what-gets-checked)

</details>
<details>
<summary><a href="docs/guide/schemes.md">Schemes and syntheses</a></summary>

- [Multistep syntheses](docs/guide/schemes.md#multistep-syntheses)
- [Reagents and conditions](docs/guide/schemes.md#reagents-and-conditions)
- [Layout](docs/guide/schemes.md#layout)
- [Retrosynthesis](docs/guide/schemes.md#retrosynthesis)

</details>
<details>
<summary><a href="docs/guide/cycles.md">Catalytic cycles</a></summary>

- [Drawing a cycle](docs/guide/cycles.md#drawing-a-cycle)
- [Options](docs/guide/cycles.md#options)

</details>
<details>
<summary><a href="docs/guide/scope-tables.md">Substrate-scope tables</a></summary>

- [From a CSV or a list](docs/guide/scope-tables.md#from-a-csv-or-a-list)
- [Columns](docs/guide/scope-tables.md#columns)
- [R groups](docs/guide/scope-tables.md#r-groups)
- [Options](docs/guide/scope-tables.md#options)

</details>
<details>
<summary><a href="docs/guide/energy-profiles.md">Energy profiles</a></summary>

- [Textbook profiles](docs/guide/energy-profiles.md#textbook-profiles)
- [Two pathways on one set of axes](docs/guide/energy-profiles.md#two-pathways-on-one-set-of-axes)
- [From Gaussian or ORCA output](docs/guide/energy-profiles.md#from-gaussian-or-orca-output)
- [Options](docs/guide/energy-profiles.md#options)
- [What gets checked](docs/guide/energy-profiles.md#what-gets-checked)

</details>
<details>
<summary><a href="docs/guide/conformations.md">Conformations and orbitals</a></summary>

- [Chairs and Newman projections](docs/guide/conformations.md#chairs-and-newman-projections)
- [Orbitals](docs/guide/conformations.md#orbitals)

</details>
<details>
<summary><a href="docs/guide/highlighting.md">Highlighting and atom maps</a></summary>

- [Highlighting by substructure](docs/guide/highlighting.md#highlighting-by-substructure)
- [Atom-map numbers](docs/guide/highlighting.md#atom-map-numbers)

</details>
<details>
<summary><a href="docs/guide/import-export.md">Importing and exporting</a></summary>

- [Image formats](docs/guide/import-export.md#image-formats)
- [ChemDraw documents (CDXML)](docs/guide/import-export.md#chemdraw-documents-cdxml)
  - [Reading ChemDraw files](docs/guide/import-export.md#reading-chemdraw-files)
- [Molfiles](docs/guide/import-export.md#molfiles)
- [3D models](docs/guide/import-export.md#3d-models)

</details>
<details>
<summary><a href="docs/guide/claude-science.md">Claude Science</a></summary>

- [Commenting on part of a figure](docs/guide/claude-science.md#commenting-on-part-of-a-figure)
- [3D models](docs/guide/claude-science.md#3d-models)
- [Conformations](docs/guide/claude-science.md#conformations)
- [Without Claude Science](docs/guide/claude-science.md#without-claude-science)

</details>
<details>
<summary><a href="docs/guide/checks.md">Chemistry checks</a></summary>

- [An example](docs/guide/checks.md#an-example)
- [What's checked](docs/guide/checks.md#whats-checked)
- [Drawing it your way](docs/guide/checks.md#drawing-it-your-way)
- [What isn't checked](docs/guide/checks.md#what-isnt-checked)

</details>
<details>
<summary><a href="docs/guide/limits.md">Limits and troubleshooting</a></summary>

- [Known limits](docs/guide/limits.md#known-limits)
- [Troubleshooting](docs/guide/limits.md#troubleshooting)
- [Reporting a problem](docs/guide/limits.md#reporting-a-problem)

</details>
<!-- /contents -->

## Gallery

Each figure is shown with the prompt that asks for it.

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
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/cycle.png" alt="Suzuki coupling of 4-bromoanisole and phenylboronic acid, catalysed by Pd(PPh3)2, each PPh3 drawn in full" width="75%">
  </picture>
</p>

More in [Catalytic cycles](docs/guide/cycles.md).

### Substrate-scope tables

> Make a scope table from this CSV, under the general scheme for the transfer hydrogenation. Group it into aryl and heteroaryl ketones and put the conditions in a footnote.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/scope-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/scope.png" alt="Substrate-scope table for the asymmetric transfer hydrogenation of aryl and heteroaryl methyl ketones" width="79%">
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

With Claude Science on, single structures also come as 3D models you can turn round in the chat, and for a scheme Claude offers a model of the product. You can comment on part of a figure by drawing a box round it, too. More in [Claude Science](docs/guide/claude-science.md).

### Orbitals, conformations and organometallics

> Draw the p orbitals of a C=O π bond, the empty p orbital of the *tert*-butyl cation, singlet dichlorocarbene and the nitrogen lone pair of methylamine. Add a chair, a Newman projection and (benzene)chromium tricarbonyl.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gallery-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gallery.png" alt="p orbitals of a C=O pi bond, the tert-butyl cation, singlet dichlorocarbene and methylamine's lone pair; a chair, a Newman projection and (benzene)chromium tricarbonyl" width="52%">
  </picture>
</p>

More in [Conformations and orbitals](docs/guide/conformations.md) and [Structures and stereochemistry](docs/guide/structures.md#organometallics).

### ChemDraw export

> Export that mechanism to ChemDraw so I can tweak it.

Any figure can be saved as a ChemDraw file you can edit. The structures are real structures, the arrows stay attached to their atoms, and the text and conditions can be changed.

It works the other way too, for molecules: give Claude a ChemDraw file and it reads each structure in it, keeping your layout, wedges and abbreviations. Only the molecules are read for now. Arrows, text and whole reaction schemes aren't, and are planned for a later release.

I haven't been able to test these files in ChemDraw itself yet, since my licence expired. They're checked with RDKit and Indigo instead. If you use ChemDraw, I'd like to hear how they open: please [open an issue](https://github.com/montybwolfe/bondline/issues). More in [Importing and exporting](docs/guide/import-export.md).

## ✨ New in 1.2.12

- Ask for the same simple figure in two different chats and you should get the same drawing. Molecules stand the way a textbook draws them.
- The two reactants in a mechanism sit side by side, with the ends that react facing each other ([Mechanisms](docs/guide/mechanisms.md)).
- Water, hydroxide and OH groups are written the same way all through a mechanism.
- If you don't give conditions, you get the usual textbook route, and Claude tells you if it had to assume something ([Asking for figures](docs/guide/asking.md)).
- When you change part of a figure, everything else stays where it was.
- You can ask for a typical energy profile without giving any numbers ([Energy profiles](docs/guide/energy-profiles.md)).
- Claude points out two more kinds of mistake: an addition to an alkene drawn with the wrong stereochemistry, and SN2 at a carbon where it doesn't happen ([Chemistry checks](docs/guide/checks.md)).
- ATP, peptides and steroid glycosides are easier to read.

<details>
<summary>1.2.10</summary>

- Every reply has the same shape: the figure, a sentence or two on the chemistry that matters, and one offer at most ([What Claude says back](docs/guide/asking.md#what-claude-says-back)).
- A chemically wrong request is drawn as asked, with a short note and an offer of the corrected version.
- A change to a figure is just redrawn. Claude offers to change bondline itself only when a drawing was actually wrong, or when you keep making the same tweak.
- Curly arrows start and end where textbooks put them ([Mechanisms](docs/guide/mechanisms.md#where-arrows-start-and-end)).
- Chemistry checks on every mechanism, as suggestions you can override ([Chemistry checks](docs/guide/checks.md)).
- Energy profiles, as textbook curves or computed levels, and straight from Gaussian or ORCA output ([Energy profiles](docs/guide/energy-profiles.md)).
- Substrate-scope tables from a CSV or a list ([Substrate-scope tables](docs/guide/scope-tables.md)).
- ChemDraw (CDXML) export of whole figures, and molecules read from ChemDraw files ([Importing and exporting](docs/guide/import-export.md)).
- Claude Science: comment on part of a figure, and 3D models with a choice of conformation. The drawing always comes first ([Claude Science](docs/guide/claude-science.md)).
- Atom-map numbers as atom handles, and highlighting by SMARTS pattern ([Highlighting and atom maps](docs/guide/highlighting.md)).
- Textbook drawings for more bridged skeletons: taxanes, tropanes, cephems and carbapenems, orvinols, ergolines, pinanes, lupanes, epibatidine and the tetracyclines ([Structures](docs/guide/structures.md#bridged-and-caged-skeletons)).
- SN2 steps drawn with the inversion, homolysis fishhooks as mirror-image arches, and small by-products such as H–B drawn flat.
- Optional update notices ([Update notices](#update-notices)).

</details>

<details>
<summary>1.1.1</summary>

- A full bug-fix and consistency pass over every part of the engine.
- Common mistakes in a script now stop with a clear message instead of drawing something wrong.
- Carbenes and nitrenes drawn from SMILES get their non-bonding pairs.

</details>

<details>
<summary>1.1.0</summary>

- Curly arrows that can't fit as a simple arc swing round whatever is in the way.
- Bonds between two labels (O–H, H–Cl) are the same length everywhere, and text is drawn at its true weight in PNGs.
- Rows of a scheme sit further apart, so captions no longer crowd the conditions below.
- New figures: ferrocene, a Suzuki cycle with real aryl groups, and a gallery of orbitals, chairs and Newman projections.

</details>

<details>
<summary>1.0.0</summary>

- First release: structures, curly-arrow mechanisms, schemes, catalytic cycles and stereochemistry in one house style, each checked before you see it.

</details>

The full list is in [CHANGES.md](https://github.com/montybwolfe/bondline/blob/main/skills/bondline/CHANGES.md).

## Requirements

On claude.ai and in the desktop app there's nothing to set up: Claude installs what bondline needs in its own sandbox the first time you ask for a figure.

In Claude Code, bondline runs on your machine. It needs Python 3 with matplotlib and RDKit, and installs them with pip the first time if they're missing. It also puts a `bondline.pth` file in site-packages so `import bondline` works from your own scripts too.

Drawing happens offline. Claude goes online only to look a compound up on PubChem or ChEMBL when it wants to confirm a structure, and for the update check if you've turned it on. See [PRIVACY.md](PRIVACY.md).

## Updates

Sync automatically can take a few hours to pick up a new release. To update straight away:

- claude.ai and the desktop app: on the Plugins page, update (sync) the bondline marketplace.
- Uploaded zip: download the new zip from [Releases](https://github.com/montybwolfe/bondline/releases) and upload it again.
- Claude Code: run `claude plugin marketplace update bondline`, then `claude plugin update bondline@bondline`, then `/reload-plugins`.

To see which version you have, ask Claude which version of bondline it's using. In Claude Code, `claude plugin list` shows it too. If a new release breaks something for you, you can upload an older zip from [Releases](https://github.com/montybwolfe/bondline/releases) instead.

### Update notices

bondline can tell you when a new release is out. This is off by default.

- claude.ai and the desktop app: ask Claude to check for bondline updates. It checks once in that chat and tells you if there's a newer version. claude.ai doesn't keep plugin settings between chats, so ask again whenever you want to check.
- Claude Code: set `BONDLINE_UPDATE_CHECK=1` and Claude checks at the start of every session. Put it in `~/.claude/settings.json`:

  ```json
  { "env": { "BONDLINE_UPDATE_CHECK": "1" } }
  ```

  or add `export BONDLINE_UPDATE_CHECK=1` to your shell profile (`~/.zshrc` or `~/.bashrc`).

The check asks GitHub for bondline's list of releases, at most once a day on the same machine. Nothing about you or your figures is sent.

### If you change bondline yourself

Claude fixes a figure you're unhappy with by redrawing it. If the fault would come back in other figures, it offers once to fix bondline itself, and if you say yes it makes a new copy with a higher version number and gives it to you as a zip. Only keep one copy installed, or Claude will see two bondline skills:

- claude.ai and the desktop app: upload the zip under Plugins, then turn off or remove the marketplace copy. Your copy stops getting updates. When a later release comes out, switch back to the marketplace copy (and check your fix made it in).
- Claude Code: an update replaces the installed files, so edits made inside the plugin folder are lost. Keep your copy in its own folder and run `claude --plugin-dir path/to/bondline`, or fork the repo and add your fork as the marketplace.

Fixes that would help everyone are welcome as an [issue or pull request](https://github.com/montybwolfe/bondline/issues), so they end up in the next release.

### Uninstalling

Remove bondline on the Plugins page, or with `claude plugin uninstall bondline@bondline` in Claude Code. In Claude Code, also delete the `bondline.pth` file it left in your Python's site-packages (`python3 -c "import site; print(site.getsitepackages()[0])"` prints where that is).

## Planned

- Textbook drawings for more bridged and caged skeletons, so more natural products draw cleanly from their names.
- Reading whole reactions from ChemDraw files: arrows, conditions and the layout of the scheme.
- More chemistry checks, such as arrows onto metals.

## Tests

```
python3 skills/bondline/tests/run.py
```

This redraws about 200 reference figures and compares them with the stored output.

## Reporting problems

Open an [issue](https://github.com/montybwolfe/bondline/issues) with what you asked Claude for and the figure you got. The script helps too: ask Claude for it ([Getting the script](docs/guide/asking.md#getting-the-script)).

## Licence

The code is MIT licensed. Figures you make with bondline are yours to use however you like.
