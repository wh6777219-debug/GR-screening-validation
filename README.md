# Glucocorticoid receptor ligand screening

The results here support numerical checks of a dual-conformation consensus screen. The [figure and table index](INDEX.md) connects each result to its files. A [CSV index](index.csv) provides the same mapping for programs.

## Run the checks

Download and extract this repository, then open its root folder. Use Python 3.10 or later. The four commands use only the standard library and run offline.

```sh
python -B screening/verify_screen.py
python -B diagnostics/verify_diagnostics.py
python -B series/verify_series.py
python -B metrics/verify_md.py
```

| Folder | Content |
| --- | --- |
| [Screening](screening/README.md) | Coded scaffold splits, activity predictions, error measures, evidence counts and overlap |
| [Diagnostics](diagnostics/README.md) | Pair reversals, local ranks, docking contacts and property checks |
| [Time series](series/README.md) | Per-frame structural measurements, endpoint energies and normal-mode corrections |
| [Replicate statistics](metrics/README.md) | Within-run measurements and comparisons across three independent runs per ligand |
| [Supplementary results](summary/README.md) | Selection, contact and structural estimates at reporting precision |

The checks start from saved predictions, assignments and derived measurements. They do not retrain the QSAR models, search ligand databases, repeat docking or generate molecular dynamics trajectories. Evidence counts reflect prior records and annotations. They cannot establish prospective binding or biological activity.

## Source data and access

The receptor structures are available from the RCSB Protein Data Bank under [1NHZ](https://www.rcsb.org/structure/1NHZ) and [3CLD](https://www.rcsb.org/structure/3CLD). Obtain source records from the respective providers, including [ChEMBL](https://www.ebi.ac.uk/chembl/), [ZINC15](https://zinc15.docking.org/) and [DrugBank](https://go.drugbank.com/). See the [screening data notes](screening/README.md#data-sources) for attribution and processing. The corresponding author can provide original simulation trajectories and full workflow scripts upon reasonable request, subject to the relevant licenses.

[File checksums](SHA256SUMS) cover all other files in this snapshot.
