# Lewis Structures, Chirality & Orbitals

Interactive chemistry lessons with 3D molecular models. They are built the same way as the
[Interactive Group Theory](https://sunitathyagarajan.github.io/interactive-group-theory/) lessons:
a three.js model on the left that students rotate and test, and the explanation on the right.

## Lessons

**[Chirality](chirality.html)**: 14 steps in three parts.

- **A · Concepts**: what chirality is; why it is not limited to carbon (Si, N, P, S, allenes,
  H₂O₂); the geometry a stereocentre needs; stereocentre vs chiral molecule; enantiomers and R/S;
  molecules with several stereocentres.
- **B · Recognizing chirality**: a 16-molecule quiz; an interactive flowchart for
  finding stereocentres and deciding whether a molecule is chiral; meso compounds (tartaric acid, with
  bond rotation); optical rotation in a 3D polarimeter.
- **C · Transition-metal complexes**: tetrahedral, square planar and octahedral
  (Δ/Λ-[Co(en)₃]³⁺, cis/trans-[CoCl₂(en)₂]⁺, [Ma₂b₂c₂]); then a summary.

The symmetry elements, the chiral/achiral verdicts, the R/S labels and the "Try to superimpose"
results are all computed from the 3D coordinates. Nothing is hard-coded.

## Files

| File | Purpose |
| --- | --- |
| `index.html` | Landing page |
| `chirality.html` | Chirality lesson: page layout and styles |
| `assets/chirality-engine.js` | Molecule builder, symmetry analysis, CIP R/S, 3D viewer |
| `assets/chirality-molecules.js` | Molecule definitions |
| `assets/chirality-lesson.js` | Step content, quiz, flowchart, polarimeter |
| `assets/site.css`, `assets/site.js` | Shared theme, dark mode and phone layout (copied from Interactive Group Theory) |

## Running locally

Browsers block the scripts when a page is opened as a file, so serve the folder:

```bash
python3 -m http.server 8000
```

Then open <http://localhost:8000/>.

## Self-check

Open `chirality.html?check` and look at the browser console. The page compares every claim the
lesson makes (chiral or not, number of stereocentres, R/S labels) with what the geometry gives,
then prints a table. The result is also stored in `window.__check`.
