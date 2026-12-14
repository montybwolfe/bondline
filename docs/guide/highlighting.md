# Highlighting and atom maps

- [Highlighting by substructure](#highlighting-by-substructure)
- [Atom-map numbers](#atom-map-numbers)

## Highlighting by substructure

> Draw aspirin, benzocaine and coumarin with every ester picked out in red, lactones included.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/highlight-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/highlight.png" alt="Aspirin, benzocaine and coumarin with each ester's C(=O)O drawn in red; aspirin's carboxylic acid stays black" width="55%">
  </picture>
</p>

Describe what to highlight in words ("the esters", "every carbonyl", "the amide bonds") and Claude turns it into a SMARTS pattern. You can also give the SMARTS yourself if you want something exact. Here it's `[#6](=O)~[#8;D2]`. That's a carbonyl carbon bonded to an oxygen with two heavy-atom neighbours. The oxygen condition leaves out aspirin's acid, and `~` (any bond) lets coumarin's aromatic ring bond count.

Matched atoms and the bonds between them are coloured, red unless you say otherwise. A label like CO2Me is coloured as a whole if any atom inside it matches. If a pattern matches nothing, Claude tells you.

Script: [highlight.py](../showcase/guide/highlight.py)

## Atom-map numbers

If you write SMILES with atom-map numbers, you can refer to atoms by those numbers when describing arrows. It's quicker than asking for a [numbered reference drawing](asking.md#giving-your-own-mechanism-step-by-step) first.

> `[OH-:1]` attacks C2 of `C[C@@H:2]([Br:3])CC`. Arrows: lp on 1 → C2, C2–Br3 → Br3. Show the product with the inversion.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/sn2-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/sn2.png" alt="Hydroxide attacking (R)-2-bromobutane from the back, giving (S)-butan-2-ol and bromide" width="45%">
  </picture>
</p>

The map numbers aren't drawn and don't change the layout at all. A mapped SMILES gives exactly the same picture as the unmapped one. The numbers stay with their atoms through every later step, even when reagents join in, and "step 3: lp on O1 → H5" still finds the right atoms.

Script: [sn2.py](../showcase/guide/sn2.py)

---

Previous: [Conformations, orbitals and teaching marks](teaching.md) · [Contents](../../README.md#contents) · Next: [Exporting to ChemDraw and other formats](export.md)
