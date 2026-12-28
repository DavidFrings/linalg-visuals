# aufgabenblatt

Erstellt ein A4-PDF mit Rechenaufgaben und kariertem Platz zum Schreiben, zum Ausdrucken oder für eine Notiz-App mit Stift. Jede Aufgabe bekommt eine eigene Seite.

```sh
pip install matplotlib
python3 aufgabenblatt.py beispiel.json beispiel.pdf
```

Die Aufgaben stehen in einer JSON-Datei, siehe `beispiel.json`:

| Feld | Bedeutung |
|---|---|
| `title` | Kopfzeile auf jeder Seite |
| `subtitle` | Hinweis auf der ersten Seite (kann fehlen) |
| `start` | Nummer der ersten Aufgabe (Standard: 1) |
| `tasks` | Liste der Aufgaben mit `text` und `math` |

- Lange Texte werden nicht automatisch umgebrochen. Setze `\n` an die Stelle, an der eine neue Zeile beginnen soll.
- `math` ist eine Liste von Formelzeilen. Eine Zeile ist entweder ein Text in [Mathtext](https://matplotlib.org/stable/users/explain/text/mathtext.html), zum Beispiel `"$\\frac{1}{2} + x$"`, oder eine Liste aus Texten und Matrizen.
- Eine Matrix ist eine Liste von Zeilen: `[["1", "2"], ["3", "4"]]`. Ein Vektor ist `[["1"], ["2"]]`.
- In JSON wird jeder Backslash doppelt geschrieben.
- Lösungen gehören nicht in die Datei, wenn das Blatt zum Üben ist.
