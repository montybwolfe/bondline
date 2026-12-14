# Conformations, orbitals and teaching marks

- [Chairs and Newman projections](#chairs-and-newman-projections)
- [Orbitals](#orbitals)
- [Teaching marks](#teaching-marks)

## Chairs and Newman projections

> Draw methylcyclohexane's ring flip and butane's anti and gauche Newman projections.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/conformations-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/conformations.png" alt="Methylcyclohexane ring flip from equatorial to axial methyl, and anti and gauche butane as Newman projections" width="33%">
  </picture>
</p>

Chairs have proper axial and equatorial bonds, and a ring flip swaps each substituent between them without changing its face. Newman projections take three groups on each carbon, staggered or eclipsed. In an eclipsed one the back groups are turned slightly so you can see both sets, as textbooks do it. A curly arrow can also run along the hidden C–C bond. That's how an E2 is usually shown in a Newman projection.

For the same conformations as rotatable 3D models, see [3D models](claude-science.md#3d-models).

Script: [conformations.py](../showcase/guide/conformations.py)

## Orbitals

> Draw the p orbitals of a C=O π bond, the empty p orbital of the *tert*-butyl cation, singlet dichlorocarbene and the nitrogen lone pair of methylamine. Add a chair, a Newman projection and (benzene)chromium tricarbonyl.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gallery-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gallery.png" alt="p orbitals of a C=O pi bond, the tert-butyl cation, singlet dichlorocarbene and methylamine's lone pair; a chair, a Newman projection and (benzene)chromium tricarbonyl" width="52%">
  </picture>
</p>

You can put p orbitals, s orbitals and hybrid lobes on any atom, shaded to show phase and holding zero, one or two electrons. A polarised π bond can have a bigger lobe on one atom (the O above), and a lone pair sits inside its lobe. Orbital labels ("label it n(N, sp3)") go just past the tip.

Script: [gallery.py](../showcase/gallery.py)

## Teaching marks

> Mark the nucleophilic carbon of cyclohexanone's enolate and the electrophilic sites of methyl vinyl ketone, and point out where the enolate adds in a Michael addition.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/teaching-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/teaching.png" alt="Cyclohexanone enolate with a red Nu dot on the alpha carbon, and methyl vinyl ketone with blue E dots on the carbonyl and beta carbons and a pointer to the beta carbon reading &quot;the enolate adds here (1,4-addition)&quot;" width="44%">
  </picture>
</p>

You can add the kinds of marks you'd see on a lecture slide or in a textbook:

- Site dots with labels: red for nucleophilic, blue for electrophilic.
- Pointers: straight arrows from a note to one or more atoms or bonds, solid or dashed, or a curved callout ("C–C bond formed").
- Dipole arrows beside a bond, crossed at the positive end.
- Coloured bonds and fragments that stay coloured through every step of a mechanism.
- Locants beside atoms, coloured if you like.
- Boxes round part of a figure, labelled A, B, C, and empty answer boxes for a problem sheet.
- Ring letters (A, B, C, D on a steroid).

Script: [teaching.py](../showcase/guide/teaching.py)

---

Previous: [Energy profiles](energy-profiles.md) · [Contents](../../README.md#contents) · Next: [Highlighting and atom maps](highlighting.md)
