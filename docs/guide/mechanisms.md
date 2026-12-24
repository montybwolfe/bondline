# Mechanisms

- [Polar mechanisms](#polar-mechanisms)
- [Stereospecific steps](#stereospecific-steps)
- [Pericyclic reactions](#pericyclic-reactions)
- [Radical reactions](#radical-reactions)
- [Resonance](#resonance)
- [Where arrows start and end](#where-arrows-start-and-end)
- [What gets checked](#what-gets-checked)

## Polar mechanisms

> Show the mechanism of the Robinson annulation of 2-methylcyclohexane-1,3-dione with methyl vinyl ketone, hydroxide in water, every step including the proton transfers.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/mechanism-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/mechanism.png" alt="Robinson annulation mechanism to the Wieland–Miescher ketone, eight steps from enolate formation to E1cB dehydration" width="85%">
  </picture>
</p>

Each step is drawn from the one before it by moving the electrons exactly as its arrows say. Atoms that aren't reacting stay where they were, and that makes it easy to see what's changed. Two larger partners are drawn side by side and level, with the ends that react facing each other. Reagents come in from where they really would: a nucleophile at the Bürgi–Dunitz angle to a carbonyl, a base in line with the C–H it's removing, an SN2 nucleophile straight in from the back.

Things you can ask for:

- "Label each arrow with the step name" (as above), or "number the steps".
- "Show only the lone pair that reacts", or "all lone pairs on the oxygens". A neutral oxygen that uses a pair normally shows both.
- "Use B:⁻ for the base" or "use H–A for the acid", for a generic mechanism.
- "Put the by-product on a curved arrow off the reaction arrow."
- "Draw the minor pathway dashed."

Script: [mechanism.py](../showcase/mechanism.py)

## Stereospecific steps

> Show the SN2 reaction of hydroxide with (R)-2-bromobutane, with the inversion.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/sn2-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/sn2.png" alt="Hydroxide attacking (R)-2-bromobutane from the back, giving (S)-butan-2-ol and bromide" width="45%">
  </picture>
</p>

The nucleophile comes in anti to the leaving group (the better one, if there are two). The product is drawn inverted the way textbooks draw the Walden inversion, with the nucleophile on the line the leaving group left along and the other three groups flipped over. The (*R*) and (*S*) captions are read off the drawn structures themselves. Epoxide and bromonium openings give the *anti* product, and a Mitsunobu or Appel reaction gets the inversion too. An SN1 step gives the new group a plain bond.

Script: [sn2.py](../showcase/guide/sn2.py)

## Pericyclic reactions

> Show the Diels–Alder reaction of butadiene with methyl acrylate, with curly arrows.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/diels-alder-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/diels-alder.png" alt="Butadiene and methyl acrylate with three curly arrows going round in a ring, giving methyl cyclohex-3-enecarboxylate" width="38%">
  </picture>
</p>

All the arrows in a cyclic array go the same way round the ring. If you ask for the transition state, you get dotted partial bonds in brackets with a ‡. Electrocyclic reactions, sigmatropic shifts and ene reactions work the same way.

Script: [diels-alder.py](../showcase/guide/diels-alder.py)

## Radical reactions

> Draw the radical chain bromination of methane: initiation and both propagation steps.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/radical-chain-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/radical-chain.png" alt="Initiation by homolysis of Br2, then hydrogen abstraction from methane and bromine abstraction by the methyl radical" width="51%">
  </picture>
</p>

Single electrons move with fishhook arrows. A homolysis is two fishhooks from the middle of the bond, one to each atom, drawn as mirror-image arches on the same side. A radical pulling off an atom is lined up with the bond it's attacking.

Script: [radical-chain.py](../showcase/guide/radical-chain.py)

## Resonance

> Draw the two resonance forms of acetone's enolate.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/resonance-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/resonance.png" alt="The enolate of acetone as the carbanion and the oxyanion, in brackets with a double-headed arrow" width="24%">
  </picture>
</p>

The resonance forms go in one set of brackets with double-headed arrows between them, and each is made from the one before by its curly arrows. Benzene's Kekulé arrows stay inside the ring, and so do the ones in a Wheland intermediate.

Script: [resonance.py](../showcase/guide/resonance.py)

## Where arrows start and end

Curly arrows follow the convention in Clayden and most lecture notes:

- From a bond: the tail leaves the middle of the bond at right angles. On a double bond it starts beside the pair of lines.
- From a lone pair: from the pair itself, along its axis. An anion or radical given as an atom starts at its charge or dot.
- Onto an atom: the head points at the atom and stops just short of it.
- Into a bond: the head lands at the middle of the bond being formed or made double.
- Two arrows making one bond (a radical pair, a concerted step) meet nose to nose at its middle.

"Middle" means the middle of the line as drawn, after it's shortened for its labels. If a label or another arrow is in the way, the end slides along the bond just far enough to clear it. Within one figure, arrows on similar bonds are drawn the same way.

## What gets checked

Before you see a mechanism, Claude replays its arrows and compares the result with the next step: bonds made and broken, charges, radicals, by-products. Things like an arrow from an atom with no electrons to give, an atom pushed past its octet or a charge out of nowhere get caught here. See [Chemistry checks](checks.md).

---

← [Structures and stereochemistry](structures.md) · [Contents](../../README.md#contents) · [Schemes and syntheses](schemes.md) →
