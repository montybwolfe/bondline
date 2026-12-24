# Asking for figures

You don't need to call bondline yourself. Ask Claude for a chemistry figure in plain words and it does the drawing. Here's how to ask so you get what you want first time, and what to do when you don't.

- [Describing what you want](#describing-what-you-want)
- [Getting the same figure each time](#getting-the-same-figure-each-time)
- [What Claude says back](#what-claude-says-back)
- [Redrawing a sketch, photo or slide](#redrawing-a-sketch-photo-or-slide)
- [Giving your own mechanism step by step](#giving-your-own-mechanism-step-by-step)
- [Fixing a figure](#fixing-a-figure)
- [Getting the script](#getting-the-script)

## Describing what you want

For most requests you don't need to spell out the steps, especially for simple or well-known reactions. Ask for the reaction or the compound by name and Claude works out the species, arrows and conditions itself. For a less familiar reaction, or one you want drawn a particular way, give the steps (see [Giving your own mechanism step by step](#giving-your-own-mechanism-step-by-step)). All of these work as they are:

> Draw morphine.

> Show the mechanism of the Robinson annulation with hydroxide in water.

> Draw a three-step synthesis of (−)-menthol from myrcene with the reagents on the arrows.

If there's something you care about, mention it. Otherwise Claude makes a sensible choice. The things people most often specify are:

- Stereochemistry or a specific isomer: "(*S*)-ibuprofen", "the *endo* adduct", "*trans*-decalin".
- Reagents and conditions if you have particular ones in mind: "LDA in THF at −78 °C, then MeI".
- Which steps to show: "just the rate-determining step", "include the proton transfers".
- The layout: "put the products underneath", "draw it as a cycle", "one row per step".
- What it's for: a lecture slide, a thesis or a journal. For a journal, ask for strict ACS line weights (0.6 pt).

For named compounds, Claude looks the structure up on PubChem or ChEMBL where it can, then checks every stereocentre against the known configuration before drawing. If you already have a SMILES or a molfile, give it that and it'll skip the lookup.

## Getting the same figure each time

The same request should give you the same figure, in any chat and on anyone's account. Every structure has one standard orientation, the one you'd expect in a textbook: C=O pointing up, CO2 lying flat, chains level. Mechanisms, schemes, energy profiles and catalytic cycles have standard layouts too. Claude still writes the script fresh each time, so expect the odd small difference.

If you don't give conditions, you get the usual textbook route. If your request could mean two things, Claude draws the likelier one and tells you what it assumed. It asks first only when the chemistry would be different and neither reading is the obvious one.

None of this is fixed. Say "turn the ring so the nitrogen is at the top", "show only the lone pair that reacts" or "put the nucleophile on the right" and Claude does it that way. Later figures in the same chat keep the orientation you chose.

## What Claude says back

Each reply starts with the figure. After it comes a sentence or two on the chemistry that matters, such as the product and the step that decides the outcome, rather than a walk through every step you can see. If something needs your attention, such as a reaction that wouldn't go the way you drew it or an assumption Claude made, you get one short note. A reply ends with one offer at most, and Claude doesn't repeat an offer you passed on.

The short replies only cover what Claude adds unprompted. Ask for more and you get it:

> Explain this mechanism step by step.

> Why does it eliminate instead of substituting?

If you ask for something that's chemically wrong, Claude still draws exactly what you asked. It says what's wrong and what happens instead, and offers to draw the corrected version. It doesn't refuse or quietly fix your chemistry.

## Redrawing a sketch, photo or slide

Attach the image and ask:

> Redraw this in proper house style. Keep the layout.

Claude reads the image region by region and writes down every species, arrow, charge, lone pair and annotation before drawing anything. It only asks you about something when there are two readings that would change the chemistry, such as an arrow that could start at either of two bonds. Obvious slips (a five-bonded carbon, an arrow starting on an H atom instead of its bond, a missing charge) get fixed, and Claude tells you which. It keeps the original's arrangement where that reads well, but hand-drawn angles become proper ones.

Then it puts the redraw beside the original at the same height and goes through them piece by piece to make sure nothing has quietly gone missing.

The same works for a textbook page, a journal figure or a lecture slide.

## Giving your own mechanism step by step

If you want a mechanism drawn exactly your way, ask for a numbered reference drawing first:

> Number the atoms of ethyl propanoate and a generic base, so I can give you my own mechanism.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/numbered-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/numbered.png" alt="Ethyl propanoate with every atom numbered 1 to 6 and a generic base numbered 7" width="19%">
  </picture>
</p>

Then write the arrows using the numbers:

> lp on 7 → H6; C1–H6 bond → C1–C2; C2=O3 → O3.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/numbered-steps-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/numbered-steps.png" alt="Enolate formation drawn from the step list: the base takes H6, the C1–H6 bond becomes the C1=C2 bond and the C=O electrons go onto O3" width="39%">
  </picture>
</p>

Claude follows your list exactly, even where it would have drawn the step differently. If it disagrees, it says so once, in chemical terms. The numbers stay with the atoms through every later step, and you can carry straight on ("step 2: lp on O3 → …") without a new reference drawing. They don't appear in the finished figure.

If you'd rather write SMILES, put atom-map numbers in it and refer to those instead: `[OH-:1]` and `C[C@@H:2]([Br:3])CC`, then "lp on 1 → C2, C2–Br3 → Br3". See [Atom-map numbers](highlighting.md#atom-map-numbers).

Script: [numbered.py](../showcase/guide/numbered.py)

## Fixing a figure

If something is wrong, say so in a sentence:

> The arrow from the enolate should start on the C=C, not the oxygen.

> The OMe is crowding the ring. Can it point the other way?

> That's the wrong diastereomer: the two Me groups should be *cis*.

Claude redraws the figure with the change and tells you what it changed. Style tweaks such as bigger text or more space are simply made. Claude offers to change bondline itself only in two cases: the drawing was actually wrong (a clash, an arrow ending in the wrong place) in a way that would turn up in other figures too, or you've made the same tweak a few times and it could become the default. Say yes and you get an updated plugin zip with the steps to install it.

With [Claude Science](claude-science.md) turned on you can draw a box on the part of the figure you mean instead of describing where it is.

## Getting the script

Every figure is a short Python script. Ask for it if you want to keep it, rerun it or change it yourself:

> Give me the script for that figure.

The same script always gives the same image. The scripts behind every figure in this guide are in [docs/showcase](../showcase).

---

[Contents](../../README.md#contents) · [Structures and stereochemistry](structures.md) →
