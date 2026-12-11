# ICassigner

**Conservative, phylogeny-guided annotation of international-clone (IC) labels**

ICassigner helps harmonise existing lineage labels in a phylogeny and its accompanying metadata. Originally developed for international-clone nomenclature in *Acinetobacter baumannii*, it retains existing labels by default and records uncertainty when there is insufficient agreement among supplied labels.

It works with an existing tree and metadata; it does not assemble genomes, build trees, discover new clones or establish resistance phenotypes.

## Start here

**[Step-by-step worked example](docs/WORKED_EXAMPLE.md)** — start with a small fictional tree and metadata table, run the script and learn how to read the results.

## Installation

ICassigner is a standalone Python script rather than an installed command-line package. In a terminal:

```bash
git clone https://github.com/Benizao1980/ICassigner.git
cd ICassigner
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python ICassigner.py --help
```

The activation command above is for macOS/Linux; on Windows PowerShell, use `.venv\Scripts\Activate.ps1`.

## Inputs and outputs

| Input | Format |
| --- | --- |
| Existing phylogeny | Newick tree with unique tip identifiers |
| Existing annotations | CSV with a sample identifier column and a lineage-label column |

The default column names are `sample_id` and `IC`. The default unassigned marker is `UA`. Existing labels are preserved by default. Check that the identifiers match exactly and are unique before starting.

The output is a new metadata CSV with the original columns plus a separate tree-derived label and fields recording the support used. The script also writes a text summary and an enriched CSV copy. Optional plots are available; use a new output directory for each run to avoid replacing earlier results.

The [worked example](docs/WORKED_EXAMPLE.md) explains the output fields and shows how to distinguish retained, inferred and unresolved labels.

## Interpretation

Tree-derived labels are conditional on the supplied tree, reference labels and implementation settings. Agreement with reference labels is not an independent measure of classification accuracy. Unassigned results should remain visible. Review the original labels, tree and metadata before interpreting the output.

## Version, licence and citation

The [releases page](https://github.com/Benizao1980/ICassigner/releases) lists published versions. This documentation accompanies the current development tree; it does not modify an existing release or certify an exact historical manuscript execution.

Authors: **Ben Pascoe and Evangelos Mourkas**.

See [CITATION.cff](CITATION.cff) for citation metadata and [LICENSE](LICENSE) for the licence text. Cite the exact version or commit used.

Questions and documentation issues are welcome on the [issue tracker](https://github.com/Benizao1980/ICassigner/issues).
