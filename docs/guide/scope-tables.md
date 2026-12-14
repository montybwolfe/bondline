# Substrate-scope tables

- [From a CSV or a list](#from-a-csv-or-a-list)
- [Columns](#columns)
- [R groups](#r-groups)
- [Options](#options)

## From a CSV or a list

> Make a scope table from this CSV, under the general scheme for the transfer hydrogenation. Group it into aryl and heteroaryl ketones and put the conditions in a footnote.

```text
group,no,Ar,yield,ee
Aryl ketones,2a,Ph,95,97
Aryl ketones,2b,4-MeOC6H4,92,96
Aryl ketones,2c,4-ClC6H4,96,95
Aryl ketones,2d,3-BrC6H4,94,96^{b}
Aryl ketones,2e,2-naphthyl,90,97
Heteroaryl ketones,2f,2-furyl,88,93
Heteroaryl ketones,2g,2-thienyl,91,95
Heteroaryl ketones,2h,3-pyridyl,85,94^{c}
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/scope-dark.png">
    <img src="https://raw.githubusercontent.com/montybwolfe/bondline/main/docs/images/scope.png" alt="Substrate-scope table for the asymmetric transfer hydrogenation of aryl and heteroaryl methyl ketones, eight products in two groups with yields and ee under each" width="88%">
  </picture>
</p>

The yields and ee values here are made up for the example.

Every product is drawn the same way round as the general scheme's product, with the common part level across each row. The compound number goes under each product in bold, with its results underneath. A CSV saved from Excel works as it is, including the semicolon-separated kind with decimal commas (85,5). So do cells pasted straight from a spreadsheet, a table typed into the chat, or a plain list ("2a: Ph, 95%, 97% ee; 2b: …").

Script: [scope.py](../showcase/scope.py)

## Columns

Column headers can be in any case and include units. "Yield (%)" works fine.

| Column | What it holds |
| --- | --- |
| `no` | the compound number (a Product column wins over an Entry column) |
| `R1`, `R2`, … | the group at each R site of the core (`R`, `Ar` or `X` for a core with one site) |
| `smiles` | the whole product, instead of a core and R groups |
| `yield`, `ee`, `er`, `dr` | results; a bare number is a yield or ee in %, a ratio an er or dr |
| `note` | anything else for the results line |
| `group` | starts a new row under a bold heading each time its value changes |

Footnote markers can be written `76^{b}`, or however the spreadsheet kept them (76b, 76ᵇ, 76[b]). They're printed after the unit: 76%ᵇ.

## R groups

An R value can be:

- a label: OMe, CO2Et, tBu, Bpin;
- an aryl written the way scope tables write them: 4-MeOC6H4, *p*-ClC6H4, 3,5-(CF3)2C6H3, 4-(MeO2C)C6H4;
- a name: Ph, Bn, 1- or 2-naphthyl, 2- or 3-thienyl, 2- or 3-furyl, 2-, 3- or 4-pyridyl, 3-indolyl, cPr, Cy, vinyl, or short forms such as 2-Py, 2-Th, 2-Fur and 1-Naph;
- H, or a SMILES fragment with `*` where it attaches.

Quote a CSV field that contains commas: `"3,5-(CF3)2C6H3"`. A ring position on its own (4-OMe) isn't an R value: write the whole aryl as the R (4-MeOC6H4) or use a `smiles` column. Stereochemistry in the core carries through to every product.

## Options

- Colour the part that varies: "draw the aryl groups in blue", as above.
- Columns: as many as fit across, with the rows kept even. Say "five per row" to fix the number.
- No core given: Claude finds the part all the products share and lines them up on it.
- Footnote: conditions, how yields and ee were measured, and the lettered notes, wrapped to the table's width in smaller type.

---

Previous: [Catalytic cycles](cycles.md) · [Contents](../../README.md#contents) · Next: [Energy profiles](energy-profiles.md)
