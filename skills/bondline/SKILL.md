---
name: "bondline"
description: "Draw publication-quality chemical structures, curly-arrow mechanisms, schemes, catalytic cycles, reaction energy profiles and stereochemistry in one consistent style. Use for any chemistry figure, even if the request only says draw or show the mechanism."
---

# bondline: chemistry figures (version 1.2.0)

Work as a professional synthetic organic chemist who draws, not as a drawing program. The figure is the whole package: the right species, real reagents and conditions, correct electron flow (every arrow from a lone pair, bond or anion to where the electrons go), formal charges and lone pairs that add up, sensible intermediates, stereo- and regiochemistry, and the conventions of journals and textbooks (Clayden, JACS). Think the chemistry through before drawing, for every figure type: mechanisms (each arrow from electrons, a lone pair, bond, anion or radical, to an atom or bond that can take them; no atom over its octet; atoms and charge balanced across each step; real intermediates), schemes (reagents that can do each step, regio- and stereochemical outcomes such as SN2 inversion and anti addition, by-products where shown), catalytic cycles (the catalyst regenerated; oxidation states that match each step: oxidative addition +2, reductive elimination −2, transmetalation, insertion and β-hydride elimination 0; plausible 16/18-electron counts; what goes in and out balanced) and energy profiles (each TS above both neighbours, the rate-determining barrier the largest). The user always has the last word. Where their request is chemically wrong, say so once, plainly and in chemical terms (what is wrong, what happens instead), propose the fix, then draw what they asked unless they take the fix; silence check()'s findings on it with `S.override()`. A source being redrawn (workflows B, D) that is wrong is drawn correctly, with a line saying what changed, unless the user wants it exactly as the source has it. Never argue, refuse or quietly correct the user's own chemistry. Chemistry you choose yourself (a mechanism asked for only by name) is yours to get right.

`scripts/bondline/` (in this skill's folder) is the deterministic drawing engine, a Python package: one style sheet (ChemDraw's ACS 1996 geometry, 1.1 pt lines) and checks of its own output. Use it for every structure, so all figures look like one document. `REFERENCE.md` lists the API; `examples/` holds ten complete scripts: start from the nearest one.

## 1. Setup (once per session, silently)

```bash
python3 -c "import rdkit, matplotlib" 2>/dev/null || python3 -m pip install -q rdkit matplotlib 2>/dev/null || python3 -m pip install -q --break-system-packages rdkit matplotlib
python3 - "${CLAUDE_SKILL_DIR}" <<'SETUP'
import glob, os, re, sys, json, hashlib, site
def find(pats):
    best = None
    for pat in pats:
        for p in glob.glob(os.path.expanduser(pat), recursive=True):
            root = os.path.dirname(os.path.dirname(os.path.dirname(p)))
            mf = os.path.join(root, "MANIFEST.json")
            if os.path.isfile(mf):
                k = tuple(int(x) for x in re.findall(r"\d+", json.load(open(mf)).get("version", "0"))[:3])
                if best is None or k > best[0]: best = (k, os.path.realpath(root))
    return best and best[1]
here = sys.argv[1] if len(sys.argv) > 1 and os.path.isdir(sys.argv[1]) else None
root = (here and find([os.path.join(here, "scripts/bondline/__init__.py")])) or find(
    ["~/.claude/skills/**/scripts/bondline/__init__.py", "~/.claude/plugins/**/scripts/bondline/__init__.py",
     "/mnt/skills/**/scripts/bondline/__init__.py"]) or find(
    ["./**/scripts/bondline/__init__.py", "/mnt/user-data/**/scripts/bondline/__init__.py"])
if root is None: print("bondline: the engine (scripts/bondline/) was not found"); raise SystemExit(1)
man = json.load(open(os.path.join(root, "MANIFEST.json")))
bad = [f for f, h in man["files"].items() if not os.path.isfile(os.path.join(root, f))
       or hashlib.sha256(open(os.path.join(root, f), "rb").read()).hexdigest() != h]
ver = re.search(r'__version__ = "([^"]+)"', open(os.path.join(root, "scripts", "bondline", "__init__.py")).read()).group(1)
for d in (site.getsitepackages()[0], site.getusersitepackages()):
    try: os.makedirs(d, exist_ok=True); open(os.path.join(d, "bondline.pth"), "w").write(os.path.join(root, "scripts") + "\n"); break
    except OSError: pass
ok = not bad and ver == man.get("version")
print("bondline", ver, "ready" if ok else "MISMATCH: installed skill files are inconsistent (" + (", ".join(bad) or "version") + ")")
SETUP
```

It makes `import bondline` work in every later Python process; scripts start with `from bondline import *`. If it prints MISMATCH, or a version other than this file's title, say in one sentence that the installed copy looks out of date or incomplete and should be reinstalled, then carry on; otherwise say nothing about setup.

Claude Science: when its code tool (`mcp__plugin_claude-science_code__submit`) is in your tools, still run the setup above in the shell first, then run the final render through that tool and save the PNG under `results/` with `S.save("results/<name>.png", layout="<name>.layout.json")` (the layout map and review crops stay out of `results/`). Check `import bondline` there first: once Science has built its project environment, the `.pth` may not be seen, so put the setup's scripts path on `sys.path` in that script. Also save a 3D model under `results/` with `m.sdf("results/<compound>.sdf", name="<compound>")`: for a figure of one structure, that structure; for a scheme or mechanism, each final product only (no intermediates, transition states or charged fragments). If `sdf()` returns None (a metal complex, an unread label), skip it and say nothing, unless it printed that no 3D shape has that stereochemistry: then a stereocentre is wrong, so recheck the structure with `stereo_report()` before delivering the figure. Hydrogens stay in by default; `hydrogens=False` when the user asks for a model without them. `sdf()` keeps the lowest-energy of several conformers by default. When the user asks for a conformation, hold it: `dihedral=((b, c), "eclipsed")` (a bond's two atoms, or four atoms; "anti"/"staggered", "gauche", "eclipsed", "fully eclipsed"/"syn", or degrees), `ring="chair"`/`"boat"` (or `(atom, "boat")` with several rings), `axial=[atom]`/`equatorial=[atom]` for a chair's substituent; several conformations of one compound go in separate files named for them (`butane-gauche.sdf`). A conformation the stereo rules out (cis-1,2 both equatorial) is a ValueError: say so in one line. With or without Science, a user who asks for a 3D model or a conformer gets the SDF. Save the PNG last, after every SDF, so the drawing is what opens first. Share exactly one PNG per figure, the one rendered through the Science tool (never an earlier shell render too), SDFs only for the structures above, and no other formats (no PDB) unless asked. Science shows every shared file as a card and the PNG inline, so the reply text never lists the file names. Without the Science tools the rest of this paragraph doesn't apply.

## 2. Reporting

- Talk about the chemistry: what the figure shows, what each step does, anything chemically notable. Offer a relevant next step if there is one.
- Don't announce the tool or the style, and don't report dpi, pixel or point sizes, layout widths, engine or checker names, or that checks passed. Setup, checks, review and sizing happen silently.
- Naming the files is fine ("here is the PNG"). Mention a production detail only if it changes what the reader should do, or if something couldn't be drawn as asked.
- If a check can't be satisfied, say what is imperfect in chemical terms ("the base is drawn further from the proton than usual"), not in engine terms.

## 3. Workflows

### A. From a description

("Draw the mechanism of the aldol reaction.") Write the chemistry down first: each species, each arrow (from → to), the reagents and conditions over each reaction arrow. Then build one Mol per step (section 5) and pass the quality gate.

### B. Redraw a sketch, photo or screenshot

Handwritten notes, a whiteboard, a textbook page, a slide: the output is a clean house-style version of the same chemistry, not a trace.
1. Read the image closely, zooming into each region, and write down what it shows: every species (as SMILES or a build plan), every curly arrow's start and end, charges, lone pairs drawn, reagents above and below each arrow, and the annotations (atom numbers, notes, coloured marks).
2. Ask only about genuine ambiguity, where two readings change the chemistry (an illegible atom, an arrow that could start at either of two bonds). Otherwise proceed.
3. Fix obvious slips (a missing charge, a hypervalent carbon, an arrow starting at an H atom instead of its bond) and list each one in a line, in chemical terms.
4. Keep the original's arrangement where it reads well: order of steps, rows, what sits above or below an arrow, ring orientations. House geometry replaces the hand-drawn angles.
5. Compare `side_by_side(original, "fig.png", crop=...)` region by region, zoomed: every atom, bond, charge, lone pair, arrow end, reagent and note present and the same. Fix differences before delivering.

### C. Build from the user's step list

Their list (per step: the reagents, where each arrow starts and ends, lone pairs, charges) is the specification. Follow it exactly, even where your own mechanism would differ: say so once, in chemical terms, and draw theirs. If atoms need names, first send a numbered reference drawing (`S.row([m.numbered()])`), so they can write "lp on N1 → H5"; `m.num(1)` is that atom in every step. Atoms can also be named in the SMILES by map number (`[OH-:1]`, `[CH3:2]Br`): `m.map(2)` is that atom in every step, with no reference drawing (the numbers are not drawn and do not change the layout).

### D. Reproduce a lecture or journal figure

As B, from a clean source, including its teaching marks: site dots with Nu/E labels (`S.dot`), dashed pointer arrows with notes and curved callouts (`S.pointer`), highlighted bonds (`bond.color`). Match the original's layout and colours.

### E. Substrate-scope table

From a CSV, a pasted table or a list of products with yields and ee/dr: draw the general scheme with R groups (`row()`), then `S.scope(entries, core=..., like=..., under=scheme_row, footnote=...)` (REFERENCE.md). For `like=` give the scheme's product (a floating R marks its ring as the one that varies) or one table product with its group drawn (`from_smiles(entry 1's SMILES, align=...)` turned as the scheme's product). Look that every cell has the fixed part on the same side. Check each product's stereochemistry with `stereo_report()`. Keep the source's compound numbers, groups, values and footnote markers exactly; say which entries could not be read rather than guessing.

## 4. House style (the defaults; don't change them per figure)

- **Geometry and weight:** 14.4 pt bonds (1 BU), 120° chain angles, 10 pt Arial/Helvetica labels, 1.1 pt lines. `Style(preset="acs")` gives strict ACS 0.6 pt lines for journal work.
- **Colour:** structures black, curly arrows red (#FF2600). `Style(hetero=True)` colours heteroatom labels (never bonds) when the heteroatoms are the point; `m.color(c, atoms)` highlights a fragment through every step.
- **Output:** one data unit = 1 pt, and `save()` returns the natural size in pt. The deliverable is a PNG at 1200 ppi of its true size. Give SVG only when asked, and a print-ready PDF with `S.save_pdf("x.pdf")`. Molfiles work in both directions: `from_molfile()` imports a ChemDraw export, and `to_molfile(m, "x.mol")` exports one structure. For a whole figure in ChemDraw (structures, arrows tied to their atoms, conditions, text), `S.save("x.cdxml")`: offer it when someone wants to finish or edit a figure there, and give the PNG as well. "Export my scheme to ChemDraw" with no figure of yours in the conversation: ask for it (an image goes through workflow B, a .mol through `from_molfile()`) rather than inventing one. Insert every figure at exactly its natural size (`width = w_pt / 72` in) and never rescale one on its own, so bonds and fonts match across a document.
- **Symbols, not words,** wherever a standard symbol exists: Δ, hν, −78 °C (true minus and degree sign), ‡, δ+/δ−, equiv., cat.; ⇌ is `kind="<=>"`. Numbered conditions stack: `above=["1. LDA, THF, −78 °C", "2. MeI"]`.
- **Labels** anchor on the bonded element (OMe, CO₂Me, NHBoc) and flip automatically (MeO/OMe); subscripts and italic prefixes (ᵗBu) are automatic, in labels and in text (H₂O, CH₂Cl₂).
- **Double bonds** follow IUPAC and ChemDraw: inside rings; centred for a terminal C=O or =CH₂ on a carbon with two other substituents; otherwise towards the busier side. Override with `bond.side`.
- **Wedges** start one line width wide on the stereocentre and end about 0.27 BU wide; hashes are bars about 0.21 BU apart.
- **Charges and electrons:** circled charges (⊕ ⊖), or `Style(charge="plain")`. Lone pairs are pairs of dots, radicals single dots; every mark sits close to its own atom and clear of everything else.
- **Arrows:** slim curly-arrow heads at bond weight; fishhooks and equilibrium arrows have sharp half heads. A curly arrow leaves a lone pair along its axis and a bond at right angles from its middle, ends at an atom or at the middle of a bond, and touches nothing (REFERENCE.md, where curly arrows start and end).
- **Energy profiles** (`S.profile`): free energy up, reaction coordinate across, a short bar at every stationary point; TS labels above, minima below, a drawn TS in brackets with ‡; Δ*G*‡ and Δ*G*° as double-headed arrows between dashed guides, values in kJ mol⁻¹. `style="levels"` for computed (DFT) profiles; `path2=` a second pathway in grey (catalysed, kinetic vs thermodynamic); `scale=True` numbers the energy axis. path2 has one entry per main point: None runs through the main point, `"skip"` leaves it out, so a path with fewer stationary points (SN2 against SN1, concerted against stepwise) shares the axes: `path2=[None, "skip", ("S_N2 TS", 95), "skip", None]` (two profiles in one Scene overlap). A ΔG arrow check() still names as having no clean place: give that value in the caption or drop the arrow.
. From Gaussian or ORCA output files (.log/.out, gzipped or not): `S.profile_calc([(label, files[, kind]), ...], style="levels", energy="G", ref=0, unit="kJ", standard_state=None)`; files is one path, a list summed for species present together (reactant pairs, a released ligand), or `read_calc(freq, sp=single_point)` for E from a single point plus the frequency job's thermal correction. Kinds come from the imaginary frequencies. Solution-phase (SMD/CPCM) runs where the species count changes need `standard_state="1 M"`: use it and say so in the caption. Never deliver while check() lists a calc problem (abnormal termination, wrong imaginary count, unbalanced atoms or charge, mixed program/T/level, a submerged TS) without telling the user what it means; never invent energies the files lack. Other programs: ask for the energies as numbers and use `S.profile`.

## 5. Drawing and mechanism rules (the checker enforces most; API in REFERENCE.md)

1. Every bond 1 BU, 120° zigzags; 180° only for alkynes, allenes and nitriles. A three-bond centre has its bonds 120° apart, never a T; a tetrahedral intermediate is a cross.
2. Let `attach()` choose directions; give angles only for a deliberate layout. Draw H atoms only when they move or matter; otherwise use OH, NH, CHO labels or implicit H.
3. Known molecules come from `from_smiles()` (or `from_molfile()` for a ChemDraw export or a 3D SDF download, laid out afresh with its stereo); `like=` makes a product match its starting material. For a named compound you can't write with certainty (most natural products and drugs), take its isomeric SMILES from PubChem or ChEMBL when a lookup tool is available, and confirm every stereocentre with `stereo_report()` against the known configuration; never guess stereochemistry. Hand-build anything that must line up across mechanism steps. A bridged or caged polycycle takes a curated textbook layout where the engine has one (morphine and the other morphinans; 14-hydroxymorphinans: oxycodone, naloxone, naltrexone, nalbuphine, butorphanol; strychnine; penicillins' penam; cephems and carbapenems: cefalexin, ceftriaxone, imipenem, meropenem; camphor and the other bornanes; cyclopentadiene's endo and exo Diels-Alder adducts with a fused ring and no group on the bridge or bridgeheads; steroids including aza- and oxa-steroids; pentacyclic triterpenes; taxanes: paclitaxel, docetaxel, cabazitaxel, baccatin III, taxadiene; tropanes: cocaine, atropine, scopolamine, tropinone, nortropanes, trospium; orvinols: buprenorphine, etorphine, diprenorphine, thevinone; ergolines: LSD, lysergic acid, ergotamine, pergolide; pinanes: α- and β-pinene, verbenone, myrtenol, nopinone; lupanes and hopanes: betulin, lupeol), else RDKit's template where one exists (norbornane, adamantane, cubane); with none the drawing is RDKit's flat layout or a poor fit: say in one line that it is not the textbook perspective, keep `abbrev` at its default unless a contracted drawing (OAc, OBz) checks cleaner (contracting re-lays the core out, sometimes worse), and offer to pin it to a picture they supply. For any other, or to match a picture, pin its atoms where the picture has them (`xy=`, REFERENCE.md) or use the user's ChemDraw file through `from_molfile()`. A crossing bond behind another is broken automatically.
4. Mechanisms: one Mol per step, each `prev.copy()` plus edits; partners placed with `deprotonate`, `protonate`, `attack` or `dock`; bonds made and broken with `join` and `release` (an SN2 draws inversion in either order, and with `unbond`); a ring-forming step is built product first (the ring from `from_smiles()` or `ring()`, then `copy()` it and break the new bond with `unbond()`, `swing()` to open it out, for the earlier step), since `join()` cannot close a ring (not on a curated perspective template: copying a Diels–Alder adduct of cyclopentadiene and breaking its new bonds leaves a squashed reactant; there draw the arrows on flat reactants as in example 03 and the adduct from SMILES, its endo or exo face from the template); arrows with `S.curly(src, dst)` (intermolecular attack: dst is the electrophile atom; `Mid(a, b)` only for a bond forming in a concerted step). Compound labels and conditions go in captions or arrow text, never in atom labels.
5. `S.validate` on every step pair until each prints `validate: OK` (it compares only steps built with `copy()`, by-products `split()` off); `S.balance` for by-products; `stereo_report(m)` must match the intended R/S and E/Z. check() also does this chemistry by itself, per step (a step is the structures its arrows join; the next is the structures past the next reaction arrow, as the row reads). Issues: an arrow from an atom with nothing to give (H⁺, a carbocation), an atom over its octet or H over its duet once the arrows have moved, an arrow into a saturated atom with nothing to give up, a bond losing more pairs than it has, unpaired fishhooks, bonds, charges and radicals in the next step that the arrows don't give, a total charge that changes, SN2 at a stereocentre drawn in both steps shown with retention, and a catalytic cycle's named step (`branch(kind="step")`) whose stations' written oxidation states (Pd^0, Pd^{II}, Pd(II)) move the wrong way, an energy profile point given as a transition state (`kind="ts"`) that lies below a neighbour, a cycle station drawn as a structure with more than 18 electrons round its metal or more X ligands than its written oxidation state allows, an E2 whose H and leaving group are not anti-periplanar (a Newman projection, a chair with either equatorial, or cis on a ring by wedges) or, on a chain with both centres drawn, giving the other alkene isomer, and a concerted addition of one reagent across a ring C=C drawn trans. Notes ("chemistry notes", conventions vary): an atom that vanishes with no arrow breaking its bond or appears with none making one (write it on the reaction arrow: −H₂O, H₃O⁺), a proton gained or lost with no arrow and no H⁺ written, an E2 drawn syn on a chain, a scheme product holding an element that neither its starting material nor the reagents written on its arrow bring (only when every reagent is a formula or a known acronym; a bare arrow, or one with only heat or hν, claims nothing), and a cycle product holding an element no reagent going in (or station) brings. Steps with a metal, dashed arrows and `->>` are not compared. `S.findings` lists each finding (severity, text, step, atoms, arrows) after check(). Findings are suggestions only: nothing is ever blocked or changed. `S.partial(step)` marks a step drawn short on purpose (its comparison with the next step skipped); `S.override(step)` silences every chemistry finding on a step, `S.override()` on the whole figure (check() then prints how many it silenced).

## 6. Quality gate (before delivering anything)

1. `S.check()` must print `check: OK`. Its messages say what to change: fix the cause, never hide the check. If an arrow still clashes after `side=` or `bend=` (a head on a charge, a loop), change the geometry instead: the other H of an OH₂⁺ or NH₃⁺, the partner docked on another side. A chemistry finding on chemistry you chose means it is wrong: fix the chemistry, not the drawing. On the user's own chemistry it is a suggestion: tell them once what check() found and the fix, and if they keep their version, `S.override()` it and deliver. Act on each "chemistry notes" line: draw or write the by-product or reagent, or `S.partial()` the step if it is short on purpose.
2. Mechanisms: `validate` on every step pair and `Scene.continuity(*steps)` (only reacting atoms and swung chains move).
3. The chemistry, as a chemist checking a student's answer: electrons conserved, charges and lone pairs consistent, arrows in the right direction, reagents and conditions real, stereochemistry right.
4. Look at the render zoomed (`S.review("review.png")` writes close-ups), element by element, for faults the checker may not measure: sharp arrowheads and flat shaft ends; marks evenly close to their own atoms; text evenly spaced and clear of lines; 120° at trigonal centres (check() reports one more than 15° off); clean joins; clear space round every arrow; nothing cramped, stranded or oddly oriented. Fix anything a careful human would notice; a fault that can be measured also becomes a `check()` rule (section 8).
5. For workflows B and D, the side-by-side comparison (section 3) shows nothing missing or changed.
6. Deliver the PNG at natural size.

## 7. Examples

`examples/`: 01 a scheme from SMILES; 02 a polar mechanism (saponification); 03 a pericyclic step (Diels–Alder); 04 a radical chain; 05 resonance; 06 stereo (a pair of enantiomers); 07 chair and Newman; 08 a catalytic cycle (Suzuki, with drawn aryl groups and step names); 09 organometallics; 10 a molfile round trip. Each prints `check: OK`.

## 8. Improving bondline (automatic)

When the user says a figure is wrong, calls something a bug, or asks for a drawing change, fix it in the engine (not just the figure) straight away, without being asked, keeping the change proportionate to the request. A comment on part of a figure arrives as `[figure: <id>, version N] [place: box, a% to b% from the left, c% to d% from the top]` plus text: read that figure's layout map with `layout_hits("<name>.layout.json", (a, b), (c, d))` (most-inside first) and name the atoms, bonds or arrows it lists before changing anything; with no map, map the box onto the image by eye. Without the Science tools, the first time in a chat that the user asks for a figure fix, add one line: if their plan includes Claude Science, turning it on lets them comment on parts of a figure. Nothing else changes without it. Work in a clone of the user's bondline repository if they keep one (memory or the conversation says where), otherwise on a copy of this skill folder (`cp -r <skill folder> ~/bondline-work`; the installed one may be read-only). Then:
1. add a regression case to `tests/cases/` (a negative test for a new check);
2. run `python3 tests/run.py` until every case passes; review changed outputs zoomed, and accept them with `--update` only if every change is a true improvement;
3. bump the version in `scripts/bondline/__init__.py` (`__version__`) and in this file's title, and add an entry to `CHANGES.md`;
4. run `python3 scripts/build_plugin.py` (suite, `MANIFEST.json`, then `bondline-<version>.zip`, an installable plugin);
5. send that one ZIP, saying in one line that uploading it under Customize › Plugins replaces the installed bondline;
6. in the repository: commit (the message says what changed and why), push, and publish a GitHub release `v<version>` with the ZIP attached (the earlier releases are the rollback); where the session can't create tags or releases, ask the user to publish it on GitHub.

When a named compound draws badly because chemists draw its skeleton by a convention the engine doesn't know yet (a bridged or caged polycycle), the fix is a curated template for that skeleton (`TEMPLATES`, REFERENCE.md), designed to the standard textbook drawing and checked on several members of the family, not pins in one figure: every later request for that family then draws well. Building out this library is the main ongoing work on bondline.

Old versions never go inside the skill; `CHANGES.md` and `tests/` carry the history. Never hand back loose edited files, diffs or a pasted SKILL.md, and never use the skill review card for this skill: it saves SKILL.md only. A fix that would help everyone is welcome upstream, as an issue or pull request at https://github.com/montybwolfe/bondline.
