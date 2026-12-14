# Conformations and orbitals

- [Chairs and Newman projections](#chairs-and-newman-projections)
- [Orbitals](#orbitals)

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

---

← [Energy profiles](energy-profiles.md) · [Contents](../../README.md#contents) · [Highlighting and atom maps](highlighting.md) →
