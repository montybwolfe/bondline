# Claude Science

bondline works best with Claude Science\* turned on, but everything except these extras works without it. Claude Science adds two things: you can comment on part of a figure by drawing a box on it, and structures come with 3D models you can rotate in the chat.

<sub>\*Claude Science needs a paid plan.</sub>

- [Commenting on part of a figure](#commenting-on-part-of-a-figure)
- [3D models](#3d-models)
- [Conformations](#conformations)
- [Without Claude Science](#without-claude-science)

## Commenting on part of a figure

With Claude Science on, Claude renders the final figure through Claude Science, so it shows up in the chat as a Claude Science result with a Details panel and a comment box. Drag a box over the part you mean and say what's wrong:

> This arrow should start on the C=C.

> Too cramped here.

Claude gets the box's position along with your comment. Claude keeps a map of where every atom, bond, charge, curly arrow, reaction arrow and caption sits in the image, and that tells Claude exactly what's inside your box. Before changing anything, it says what it found ("the arrow from the C3–C4 bond into the C=O").

A plain click on the figure comments on the whole thing.

## 3D models

> Draw strychnine.

<p align="center">
  <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/strychnine-3d.png" alt="Ball-and-stick 3D model of strychnine with hydrogens, from the SDF file bondline writes" width="50%">
</p>

With Claude Science on, a single structure also gets a 3D model, shown after the drawing. For a scheme or mechanism, Claude offers a model of the final product once you have the figure, and makes it if you say yes. Intermediates, transition states and charged fragments don't get one. The model opens in claude.ai's 3D viewer as ball and stick, where you can rotate it, change the style and compare structures.

The model is an SDF file with hydrogens, and every stereocentre and double-bond geometry as drawn. Claude generates several conformers, optimises them with MMFF94 and keeps the lowest in energy (its energy goes in the file). The same structure always gives the same file. Metal complexes, salts, hydrates and anything MMFF94 can't handle don't get a model.

Ask for "no hydrogens" for a cleaner model of something large.

Files: [strychnine.sdf](../images/guide/strychnine.sdf) · Script: [models3d.py](../showcase/guide/models3d.py)

## Conformations

Ask for a conformation by name and the model stays in it, even if that's an energy maximum:

> Show me butane anti, gauche, eclipsed and fully eclipsed as 3D models.

<p align="center">
  <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/butane-3d.png" alt="Butane viewed down the C2–C3 bond in the anti, gauche, eclipsed and fully eclipsed conformations" width="66%">
</p>

| | anti | gauche | eclipsed | fully eclipsed |
| --- | --- | --- | --- | --- |
| MMFF94 energy relative to anti (kcal mol⁻¹) | 0 | +0.8 | +4.0 | +5.2 |

> And methylcyclohexane with the methyl axial, then equatorial.

<p align="center">
  <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/methylcyclohexane-3d.png" alt="Methylcyclohexane chairs with the methyl group axial (left) and equatorial (right)" width="48%">
</p>

The axial chair comes out 1.4 kcal mol⁻¹ above the equatorial one.

What you can ask for:

- About a bond: anti or staggered, gauche, eclipsed, fully eclipsed or syn, or an angle in degrees ("the C2–C3 dihedral at 75°").
- Rings: chair or boat, for a saturated six-membered ring.
- Substituents on a chair: axial or equatorial, for each one you name.

If the stereochemistry rules a conformation out (*cis*-1,2-dimethylcyclohexane with both methyls equatorial, say), Claude tells you why instead of making it. The energies are gas-phase MMFF94 values. They're fine for comparing conformers of one molecule, but use a proper calculation for anything you'd publish.

Files: [butane-anti.sdf](../images/guide/butane-anti.sdf), [butane-gauche.sdf](../images/guide/butane-gauche.sdf), [butane-eclipsed.sdf](../images/guide/butane-eclipsed.sdf), [butane-fully-eclipsed.sdf](../images/guide/butane-fully-eclipsed.sdf), [methylcyclohexane-axial.sdf](../images/guide/methylcyclohexane-axial.sdf), [methylcyclohexane-equatorial.sdf](../images/guide/methylcyclohexane-equatorial.sdf)

## Without Claude Science

Everything else in this guide works the same with Claude Science off. You can still ask for a 3D model or a conformation and you'll get the SDF file to open in any molecular viewer. For feedback on a figure, describe the part you mean in words ("the arrow on the left", "the OMe at the top").

---

← [Importing and exporting](import-export.md) · [Contents](../../README.md#contents) · [Chemistry checks](checks.md) →
