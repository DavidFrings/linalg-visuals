# rechenbild

Zeichnet Rechnungen der Linearen Algebra Schritt für Schritt als SVG, mit exakten Brüchen und Wurzeln. Eine Datei, keine Abhängigkeiten.

```html
<pre class="rb">gauss "2 1; 1 1" "3 2"</pre>
<script src="https://cdn.jsdelivr.net/gh/DavidFrings/rechenbild@b52d365f75d05a55f4e549b9a6d8b30de5fe069c/rechenbild.js"></script>
```

Jedes Element mit der Klasse `rb` enthält einen Befehl und wird durch das Bild ersetzt. Offene Ergebnisse stehen als `?`, der Knopf „Ergebnis“ deckt sie auf.

Matrizen: Zeilen mit `;` trennen, Einträge mit Leerzeichen, zum Beispiel `"1 -1/2; 0 3"`.

| Befehl | Angaben | Zeigt |
|---|---|---|
| `lgs` | A b | Gleichungen und erweiterte Matrix |
| `gauss` | A [b] | Zeilenschritte, mit b bis zur Lösung; `--rref` reduzierte Form |
| `matvec` | A x | Matrix mal Vektor; `--sicht spalte` |
| `matmul` | A B | Matrix mal Matrix |
| `inverse` | A | Inverse mit (A \| I) und Probe |
| `probe` | A x b | Einsetzen |
| `lu` | A | LU-Zerlegung, bei Bedarf mit Zeilentausch |
| `nullraum`, `raeume` | A | Nullraum, vier Unterräume |
| `skalar`, `projektion` | a b | Skalarprodukt, Länge, Winkel; Projektion von b auf a |
| `quadrate` | A b | Kleinste Quadrate |
| `qr` | A | Gram-Schmidt und QR |
| `det` | A | `--methode gauss`, `kofaktor` (`--zeile 2`) oder `formel` |
| `eigen` | A | Eigenwerte und Eigenvektoren; `--diag` Diagonalisierung |
| `definit` | A | Definitheit über Pivots |
| `komplex` | "2,3" "1,-1" | Rechnen mit 2+3i und 1−i |
| `svd` | A | Singulärwertzerlegung |
| `zeilenbild` | A b | Geraden in 2D |
| `vektoren` | v w … | Pfeile in 2D; `--ziel "1 5"` Linearkombination |
| `frei` | Zeilen | Freies Bild, rechnet nicht |

Optionen für alle Befehle: `--schritt 2` oder `--schritt 1-3` (0 ist die Aufgabe), `--offen` (ohne Aufdecken), `--fertig` (gleich gelöst), `--titel "…"`.

Freies Bild, `?1/2` zeigt erst `?` und nach dem Aufdecken 1/2:

```html
<pre class="rb">frei
# Titel
L = [1 0; ?1/2 1]
blau: Text im Kasten
> kleine Notiz
---
# nächster Schritt
x = [1; 2]</pre>
```

Die Farben kommen von der umgebenden Seite: Klassen `c-blue`, `c-teal`, `c-purple`, `c-pink`, `c-amber`, `c-coral`, `c-gray` für Kästen, `t`, `th`, `ts` für Text, `arr` für Linien, dazu CSS-Variablen wie `--text-primary`, `--text-accent` und `--border`.

## Aufgabenblätter als PDF

Im Ordner [`aufgabenblatt`](aufgabenblatt) liegt ein Python-Skript, das A4-Blätter mit Aufgaben und Platz zum Rechnen erstellt.
