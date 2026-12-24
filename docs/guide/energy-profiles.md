# Energy profiles

- [Textbook profiles](#textbook-profiles)
- [Two pathways on one set of axes](#two-pathways-on-one-set-of-axes)
- [From Gaussian or ORCA output](#from-gaussian-or-orca-output)
- [Options](#options)
- [What gets checked](#what-gets-checked)

## Textbook profiles

> Draw a free-energy profile for the SN1 solvolysis of *tert*-butyl bromide in ethanol, with both transition states drawn out and the barriers marked. Make up sensible energies.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/profile-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/profile.png" alt="Free-energy profile for the SN1 solvolysis of tert-butyl bromide in ethanol, with both transition states drawn and the barriers labelled" width="88%">
  </picture>
</p>

By default you get the textbook curve: one smooth line with a short flat at each stationary point, and *G* up the side with no numbers. Any point higher than both its neighbours is a transition state. Its label goes above, and if it's drawn as a structure it gets brackets and a ‡. Minima are labelled underneath. The ΔG‡ and ΔG° arrows are double-headed, sit between dashed guide lines and carry their values in kJ mol⁻¹. Points are spaced out until nothing overlaps.

Labels can be text ("TS1", "Int") or structures, as here.

You don't need numbers. Ask for "an energy profile for an SN1 reaction" and you get the shape with ΔG‡ and ΔG° marked but no values, since Claude won't make any up unless you ask it to.

Script: [profile.py](../showcase/profile.py)

## Two pathways on one set of axes

> Show the Claisen rearrangement of allyl vinyl ether with and without a Lewis acid on the same profile.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/pathways-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/pathways.png" alt="Energy profile for the Claisen rearrangement of allyl vinyl ether to pent-4-enal, with a lower catalysed pathway drawn in grey and both barriers labelled" width="78%">
  </picture>
</p>

The second pathway is drawn in grey, labels and arrows included. That way the figure still works in black and white. You can do the same for kinetic versus thermodynamic control ("show the kinetic and thermodynamic products from the same intermediate") or for pathways with different numbers of steps, like SN1 against SN2.

Script: [pathways.py](../showcase/pathways.py)

## From Gaussian or ORCA output

Attach the output files and say which point is which:

> Plot the free-energy profile for F⁻ + CH3Cl in water from these Gaussian logs. Use the def2-TZVP single points for the electronic energies, and give G at 1 M.

This example is the Gaussian 09 run from [autodE](https://github.com/duartegroup/autodE)'s test data (MIT licence; PBE0-D3BJ/def2-TZVP//def2-SVP, SMD water), with a frequency job and a single point for each of the five species. Here are the lines that matter from the transition state's frequency job:

```text
 # PBE1PBE Def2SVP Freq EmpiricalDispersion=GD3BJ integral=ultrafinegri
 d scrf=(smd,solvent=Water)
 …
 Charge = -1 Multiplicity = 1
 Stoichiometry    CH3ClF(1-)
 …
 ******    1 imaginary frequencies (negative Signs) ******
 …
 Frequencies --   -552.4294               228.1507               229.9001
 …
 Temperature   298.150 Kelvin.  Pressure   1.00000 Atm.
 …
 Sum of electronic and thermal Free Energies=         -599.467186
 …
 Normal termination of Gaussian 09 at Wed Jan 27 17:14:41 2021.
```

<p align="center"><img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/guide/down-arrow.svg" alt="" width="36"></p>

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gaussian-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/gaussian.png" alt="Computed free-energy profile for F⁻ + CH₃Cl → CH₃F + Cl⁻ in water, read from Gaussian output, with a barrier of 63.8 and a reaction free energy of −53.5 kJ/mol" width="52%">
  </picture>
</p>

The electronic energies come from the single points and the thermal corrections from the frequency jobs. Reactant and product pairs are added together, and the free energies are converted to a 1 M standard state (that adds 7.9 kJ mol⁻¹ per species at 298 K).

Computed profiles get the layout you see in computational papers: bold bars joined by dashed lines, each energy printed by its bar, and ΔG on a labelled axis. Ask for the curve if you'd rather have that.

What it reads:

- Gaussian (.log or .out, gzipped or not): G and H from the thermochemistry, E from the final energy (counterpoise-corrected where there is one, else CCSD(T), a double hybrid, MP2 or SCF), the imaginary frequencies, temperature, pressure, charge, formula, level of theory and solvent model.
- ORCA: the final Gibbs free energy, total enthalpy and electronic energy, the last frequency block, and FINAL SINGLE POINT ENERGY for a single point.

You can plot G, H or E, in kJ or kcal mol⁻¹, relative to any point. A species that's around at a stage without reacting (a spectator, a released ligand) gets added to that stage. That keeps the same atoms at every point.

Script: [gaussian.py](../showcase/gaussian.py)

## Options

- Curve or levels: "draw it as levels" or "as a smooth curve".
- A numbered energy axis: "add a scale", or "ticks every 20 kJ".
- Units: kJ mol⁻¹ by default; "in kcal" switches.
- Enthalpy or electronic energy: "plot ΔH" or "ΔE" changes the axis and the arrow labels.
- Which differences to mark: "show the barrier for the second step and the overall ΔG°". A barrier is always measured up from the minimum, whichever side it's on, and an arrow between two transition states is labelled ΔΔG‡.
- Taller or shorter: if labels are crowded, ask for it taller.

## What gets checked

For computed profiles, Claude reads the files before drawing and tells you about:

- a job that didn't terminate normally, or an ORCA optimisation that didn't converge;
- a transition state without exactly one imaginary frequency, or a minimum with any (modes smaller than 50i cm⁻¹ are treated as noise and listed separately);
- points with different atoms or total charge from the first;
- mixed programs, temperatures, pressures or levels of theory;
- a transition state lying below one of its neighbours (usually a sign that a complex is missing);
- solvent-model free energies left at 1 atm when the number of species changes along the profile.

You still get the figure, with anything like this listed for you to look at. A profile with typed-in numbers gets one check of its own: a transition state drawn lower than a neighbouring minimum.

---

← [Substrate-scope tables](scope-tables.md) · [Contents](../../README.md#contents) · [Conformations and orbitals](conformations.md) →
