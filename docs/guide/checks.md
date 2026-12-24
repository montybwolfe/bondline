# Chemistry checks

Before you see a figure, Claude checks the chemistry as well as the drawing. Anything it finds is a suggestion. If you ask for something that's chemically wrong, Claude draws it the way you asked, tells you once in a sentence what's wrong, and offers to draw the corrected version. It never blocks a figure or changes it behind your back.

- [An example](#an-example)
- [What's checked](#whats-checked)
- [Drawing it your way](#drawing-it-your-way)
- [What isn't checked](#what-isnt-checked)

## An example

> Draw the protonation of acetone, with the curly arrow going from the H⁺ to the oxygen.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/check-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/check.png" alt="A protonation of acetone drawn with the arrow from H+, flagged by the check in blue, and the corrected version with the arrow from the oxygen lone pair to H+" width="58%">
  </picture>
</p>

The top row is what was asked for. The arrow and the atom in question are shown in blue, with the checker's message beside them: H⁺ has no electrons, so the arrow has to run from the oxygen's lone pair to the proton. The bottom row is the corrected version Claude offers, drawn only if you ask for it.

Script: [check.py](../showcase/check.py)

## What's checked

In a mechanism, Claude replays each step's arrows and compares the result with the next step. It reads cycles and schemes too. These count as errors:

- An arrow starting from something with no electrons to give, such as a bare H⁺ or a carbocation.
- An atom that ends up over its octet, or an H with more than two electrons, once the arrows have moved.
- An arrow into a saturated atom when nothing leaves it.
- A bond losing more electron pairs than it has.
- Fishhooks that don't pair up.
- A next step whose bonds, charges or radicals aren't what the arrows give.
- A total charge that changes from one step to the next.
- An SN2 step drawn with retention of configuration.
- In a [catalytic cycle](cycles.md) with named steps, oxidation states on the metal that move the wrong way: up for an oxidative addition, down for a reductive elimination, unchanged for transmetallation, migratory insertion and β-hydride elimination.
- A cycle station drawn as a structure with more than 18 electrons round its metal, or more X-type ligands than its written oxidation state allows.
- An E2 whose H and leaving group aren't anti-periplanar: less than 150° apart in a Newman projection, either one equatorial on a chair, or *cis* on a ring. On a chain with both centres wedged, or drawn as a Newman projection, a product alkene of the wrong geometry is caught too.
- A one-step (concerted) addition to a C=C that gives the wrong diastereomer. Both new bonds form on the same face, so on a ring the new groups are *cis*, and on a chain the *E* and *Z* alkenes give different products.
- SN2 at a C=C, aromatic or tertiary carbon, and hydroxide or an alkoxide leaving without being protonated first.

These are only notes, because conventions vary:

- A fragment or proton that appears or disappears with no arrow and nothing written on the reaction arrow.
- An element in a product that neither the starting material nor the reagents on the arrow could have brought, such as bromobenzene from benzene with Cl2 and AlCl3. The same goes for an element leaving a catalytic cycle that nothing going in brings.
- An E2 drawn *syn* on an open chain. It can happen, but usually isn't what was meant.

The drawing is checked too: clashes, crowded labels, arrows that loop or touch something, bond angles that are off, a bare CH3 in an SN2 transition state (it reads as one long bond) and a radical dot typed into a label. Claude also reads R/S and E/Z back from the finished drawing and compares them with what was meant.

[Energy profiles from computed output](energy-profiles.md#what-gets-checked) have their own checks.

## Drawing it your way

Mechanisms in papers and lecture notes are sometimes drawn in shorthand on purpose. You still get exactly what you asked for, with the one-line note. If the note doesn't apply, ignore it or say so:

> That step is deliberately abbreviated. Leave it.

Claude won't bring it up again in that chat. Nothing is ever corrected unless you ask.

## What isn't checked

- Steps where an arrow touches a metal. Organometallic electron counting is too varied for a rule-based check.
- Dashed arrows (steps that don't happen) and multistep arrows.
- For the element check: arrows with no reagents or only conditions (Δ, hν), and reagents it can't read as a formula (Grubbs II, a generic R or X).
- Whether a reaction is plausible in general. Apart from the SN2, E2 and addition rules above, the checks cover electron bookkeeping, so a step can pass them and still never happen in a flask.

---

← [Claude Science](claude-science.md) · [Contents](../../README.md#contents) · [Limits and troubleshooting](limits.md) →
