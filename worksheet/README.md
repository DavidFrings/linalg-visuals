# worksheet

Creates an A4 PDF with exercises and grid space for handwriting, for printing or for a note app with a pen. Each task gets its own page.

```sh
pip install matplotlib
python3 worksheet.py example.json example.pdf
```

The tasks are in a JSON file, see `example.json`:

| Field | Meaning |
|---|---|
| `title` | Header on every page |
| `subtitle` | Note on the first page (optional) |
| `start` | Number of the first task (default: 1) |
| `task_label` | Heading of each task (default: `"Task {n}"`) |
| `page_label` | Page number (default: `"Page {i} of {total}"`) |
| `tasks` | List of tasks with `text` and `math` |

- Long texts are not wrapped automatically. Put `\n` where a new line should start.
- `math` is a list of formula lines. A line is either a [mathtext](https://matplotlib.org/stable/users/explain/text/mathtext.html) string such as `"$\\frac{1}{2} + x$"`, or a list of strings and matrices.
- A matrix is a list of rows: `[["7", "0"], ["2", "9"]]`. A vector is `[["7"], ["2"]]`.
- Write every backslash twice in JSON.
- For other languages, set the two labels, for example `"task_label": "Aufgabe {n}"`.
