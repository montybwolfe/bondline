# Catalytic cycles

- [Drawing a cycle](#drawing-a-cycle)
- [Options](#options)

## Drawing a cycle

> Draw the catalytic cycle for the Suzuki coupling of 4-bromoanisole with phenylboronic acid, Pd(PPh3)2 as the catalyst, with every PPh3 drawn out and each step named.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/cycle-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/cycle.png" alt="Suzuki cycle: Pd(0) undergoes oxidative addition of 4-bromoanisole, transmetallation with phenylboronic acid and K2CO3, and reductive elimination of 4-methoxybiphenyl" width="72%">
  </picture>
</p>

The catalyst species go round a circle in order. Substrates come in and products go out on curved branches, and each arc can carry the name of its step. A branch can hold text ("K2CO3") or a drawn structure. The circle grows to fit whatever is round it.

Script: [cycle.py](../showcase/cycle.py)

## Options

Things you can ask for:

- Where each species sits: "put Pd(0) at the top" or "start at the bottom and go anticlockwise".
- Ligands as labels or drawn: "write the ligands as L" keeps the cycle compact, while "draw the phosphines" gives the figure above.
- Oxidation states: Pd^0, Pd^II and LnNi(II) are typeset as written.
- An activation step: a straight arrow from outside into the cycle for precatalyst activation, with a note beside it.
- Step names inside or outside the circle, wherever there's room.

If you name the steps, Claude checks the oxidation states on the metal against them: an oxidative addition has to raise the oxidation state, a reductive elimination lower it, and a transmetallation leave it alone. See [Chemistry checks](checks.md).

---

Previous: [Schemes and syntheses](schemes.md) · [Contents](../../README.md#contents) · Next: [Substrate-scope tables](scope-tables.md)
