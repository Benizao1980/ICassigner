# ICassigner: step-by-step worked example

[Back to the README](../README.md)

This introductory exercise uses a fictional tree with invented tip identifiers and arbitrary labels A and B. It contains no genome sequences, real isolates, clinical information, manuscript data or biological lineage assignments. It illustrates the software's table interface and label-preservation behaviour, not biological validation.

## 1. Set up the software

Follow the [installation instructions](../README.md#installation). Run the following from the repository root:

```bash
python ICassigner.py --help
```

## 2. Inspect the example inputs

Open these two supplied text files:

- [tree.nwk](../examples/synthetic/tree.nwk): 22 fictional tips arranged in two labelled groups plus unassigned tips.
- [metadata.csv](../examples/synthetic/metadata.csv): one row for each tip; the first column is the identifier, the second an arbitrary existing label.

A few rows of the metadata look like this:

| sample_id | IC |
| --- | --- |
| A01 | A |
| B01 | B |
| Q01 | UA |
| Q02 | UA |

`UA` means unassigned. A and B are teaching labels, not actual international clones.

## 3. Run the fictional example

From the repository root, with the virtual environment activated:

```bash
python ICassigner.py --tree examples/synthetic/tree.nwk --metadata examples/synthetic/metadata.csv --outdir demo-output --output demo-output/metadata.csv
```

Use an unused output directory. The script can replace existing output files.

## 4. Inspect the results

Open `demo-output/metadata.csv` in a spreadsheet or text editor. The original `IC` column is kept and these columns are added:

| Column | Meaning |
| --- | --- |
| IC_tree_conservative | Retained, inferred or unresolved label |
| IC_tree_support_n | Number of labelled tips contributing to the accepted inference |
| IC_tree_majority_n | Number supporting the accepted majority label |
| IC_tree_support_prop | Fraction supporting the accepted majority label |
| IC_tree_node_size | Total tips in the selected tree node |

For already labelled rows, the inference statistics are blank by default. Zero-valued statistics on unresolved rows indicate that no accepted inference was recorded; they do not prove biological absence.

### Expected teaching results

The following expectations are derived from the current script's logic, not from a new execution or biological benchmark.

| Tip | Original label | Expected output | Interpretation |
| --- | --- | --- | --- |
| A01 | A | A | Existing label retained |
| B01 | B | B | Existing label retained |
| Q01 | UA | A | Fictional example of an inferred label |
| Q02 | UA | UA | Fictional example of unresolved uncertainty |

The text summary (`demo-output/ICassigner_summary.txt`) is expected to report 22 rows, two initially unassigned, one inferred, and one still unassigned. A second enriched CSV is also written in the output directory.

## 5. Check before interpreting

Keep the original metadata, inspect any unmatched identifiers reported by the software, and preserve unassigned results. An inferred label is conditional on the supplied annotations and tree. The example does not validate lineage assignments in real organisms.

The current script's options are listed by `--help`. Record the exact software version and inputs with any research output.

If the example fails, report the Python version, error message and software commit on the [issue tracker](https://github.com/Benizao1980/ICassigner/issues). Do not share confidential metadata.
