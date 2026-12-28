# linalg-visuals

Draws linear algebra calculations step by step as SVG, with exact fractions and roots. One JavaScript file, no dependencies, typeset like LaTeX. Works in any web page, including embedded widgets and slides.

```html
<pre class="rb">gauss "4 -1; 2 3" "5 13"</pre>
<script src="https://cdn.jsdelivr.net/gh/DavidFrings/linalg-visuals@c792a759e2b239fef2d70bf971f254c45cf11ad1/linalg-visuals.js"></script>
```

Every element with the class `rb` holds one command and is replaced by the picture. Open results show as `?`, and a button reveals them. Pictures with several steps get buttons to go back and forward.

From 520 px width on (tablets, computers), the parts of a step are placed side by side and the previous step stays visible above.

The labels inside the pictures, the command names and the option names are German. The tables below explain them in English.

## Commands

Matrices: separate rows with `;` and entries with spaces, for example `"1 -1/2; 0 3"`. Entries are integers or fractions.

| Command | Input | Shows |
|---|---|---|
| `lgs` | A b | Linear system as equations and as augmented matrix |
| `gauss` | A [b] | Gaussian elimination, with b up to the solution; `--rref` for the reduced form |
| `rechenweg` | A b | Complete solution of A x = b as written in an exam, with equations and check; `--methode lu` goes through P A = L U |
| `matvec` | A x | Matrix times vector; `--sicht spalte` for the column view |
| `matmul` | A B | Matrix times matrix |
| `inverse` | A | Inverse from (A \| I), with check |
| `probe` | A x b | Check a solution by substitution |
| `lu` | A | LU decomposition, with row swaps if needed |
| `nullraum` | A | Null space |
| `raeume` | A | The four fundamental subspaces |
| `skalar` | a b | Dot product, lengths and angle |
| `projektion` | a b | Projection of b onto a |
| `quadrate` | A b | Least squares |
| `qr` | A | Gram-Schmidt and QR decomposition |
| `det` | A | Determinant; `--methode gauss`, `kofaktor` (cofactors, `--zeile 2` picks the row) or `formel` (formula) |
| `eigen` | A | Eigenvalues and eigenvectors; `--diag` adds the diagonalization |
| `definit` | A | Definiteness from the pivots |
| `komplex` | "2,3" "1,-1" | Arithmetic with 2+3i and 1−i |
| `svd` | A | Singular value decomposition |
| `zeilenbild` | A b | Row picture: lines in 2D |
| `vektoren` | v w … | Arrows in 2D; `--ziel "1 5"` shows a linear combination that reaches this target |
| `frei` | lines | Free picture, calculates nothing |

## Options for all commands

| Option | Meaning |
|---|---|
| `--schritt 2`, `--schritt 1-3` | Show only this step or range; 0 is the task itself |
| `--offen` | Keep results hidden, without a reveal button |
| `--fertig` | Show the results right away |
| `--selbst` | Practice mode: type in your own results, the next step opens once they are correct. After two wrong tries there is a button that shows the solution |
| `--alles` | Show all steps below each other |
| `--titel "…"` | Set your own title |

## Free pictures

Use `frei` for your own content in any language. `?2/3` first shows `?` and then reveals 2/3.

```html
<pre class="rb">frei
# Title
M = [5 0; ?2/3 7]
blau: Text in a box
> small note
---
# Next step
x = [4; 9]</pre>
```

Lines that start with `&` are equations, aligned at `=`. A name before a colon and a note after `|` are optional:

```
& Row 2: x₂ + 2 · 1 = 3 | − 2
& x₂ = ?1
```

`---` starts the next step. Box colors are written as `blau:` and so on, with German color names.

## Styling

The pictures look like LaTeX: Computer Modern type, square matrix brackets, italic variables. The fonts are embedded in the file as subsets of CMU Serif and KaTeX_Main under the SIL Open Font License, see [`fonts/OFL.txt`](fonts/OFL.txt).

Colors come from the surrounding page:

- Boxes: classes `c-blue`, `c-teal`, `c-purple`, `c-pink`, `c-amber`, `c-coral`, `c-gray`
- Text: classes `t`, `th`, `ts`
- Lines: class `arr`
- CSS variables such as `--text-primary`, `--text-accent` and `--border`

## Overview as PDF

[`overview/overview.js`](overview/overview.js) turns a list of commands and short notes into a PDF with all steps solved, for revising. It needs Node.js and Playwright:

```sh
npm install playwright
node overview/overview.js overview/example.json overview.pdf
```

## Printable worksheets

The folder [`worksheet`](worksheet) contains a Python script that creates A4 PDFs with exercises and grid space for handwriting.
