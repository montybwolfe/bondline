# Schemes and syntheses

- [Multistep syntheses](#multistep-syntheses)
- [Reagents and conditions](#reagents-and-conditions)
- [Layout](#layout)
- [Retrosynthesis](#retrosynthesis)

## Multistep syntheses

> Draw the Takasago synthesis of (−)-menthol from myrcene, with the reagents and conditions on each arrow.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/synthesis-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/synthesis.png" alt="Takasago synthesis of (−)-menthol: hydroamination of myrcene, Rh-BINAP isomerisation, hydrolysis, ZnBr2 cyclisation and hydrogenation" width="80%">
  </picture>
</p>

Each product is laid out to match its starting material. A ring on the left in one structure stays on the left in the next, and a growing chain carries on in the same zigzag. Compound numbers and names go underneath.

> Draw the synthesis of ferrocene from cyclopentadiene, then its Friedel–Crafts acetylation.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/ferrocene-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/ferrocene.png" alt="Cyclopentadiene to potassium cyclopentadienide to ferrocene, then acetylation to acetylferrocene" width="81%">
  </picture>
</p>

Scripts: [synthesis.py](../showcase/synthesis.py), [ferrocene.py](../showcase/ferrocene.py)

## Reagents and conditions

Write conditions the way you would by hand. All of this gets typeset properly without you asking:

- Formulas get their subscripts and superscripts: H2O, CH2Cl2, Pd(PPh3)4, Et3N·HCl.
- Symbols rather than words: Δ, hν, −78 °C, ‡, δ+.
- Numbered steps stack in order: "1. LDA, THF, −78 °C" above "2. MeI".
- Equivalents, mol% and percentages stay as you wrote them.

A reagent can be drawn as a structure on the arrow ("draw the catalyst as a structure above the arrow"). By-products and co-reagents can come off or join the arrow on a curved branch ("show the loss of water on a branch"). Besides the plain arrow there are equilibrium, resonance, retrosynthetic, "no reaction" (crossed out), several-step (double head) and dashed arrows for proposed or failed steps. Any of them can carry a circled step number.

Claude also checks that atoms balance across each arrow: anything gained or lost has to appear in the conditions or on a branch.

## Layout

Short schemes go in one row. Longer ones either wrap onto a new line (never leaving an arrow dangling at the end of one) or turn a corner and snake back:

> Draw it in two rows, with the second row running right to left.

> Put the two products one above the other.

If rows are stacked, you can have their reaction arrows lined up one under another ("line up the arrows").

You can also put a box round part of a scheme ("box the key intermediate") or label boxes A, B and C for a problem sheet.

## Retrosynthesis

> Draw a retrosynthesis of 1-phenylpentan-1-ol: disconnect next to the alcohol, show the synthons and what you'd actually use for each.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/retro-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/retro.png" alt="1-Phenylpentan-1-ol with a wiggly disconnection line, a retrosynthetic arrow to the hydroxybenzyl cation and butyl anion synthons, with PhCHO and n-BuMgBr as their equivalents" width="53%">
  </picture>
</p>

You get retrosynthetic arrows, wiggly disconnection lines, synthons with their charges, and the real reagents that stand in for them.

Script: [retro.py](../showcase/guide/retro.py)

---

Previous: [Mechanisms](mechanisms.md) · [Contents](../../README.md#contents) · Next: [Catalytic cycles](cycles.md)
