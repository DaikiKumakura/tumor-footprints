# Tumor Footprints Validator

Check whether a predeclared, frozen linear expression score has the expected
contrast in your evaluation table, and produce a repeatable audit record.
For research analysts who already have a score and comparable, normalized
expression measurements. Unlike a pathway-scoring library, it does not provide
gene sets, learn weights, or score a pathway for you. It checks the inputs you
choose, reports weight coverage, and hashes exactly the files used.

## Try it without installing dependencies

Python 3.11 or newer is the only requirement. From the repository root:

```text
python tumor_footprints_validator.py --weights examples/weights.tsv --expression examples/expression.tsv --groups examples/groups.tsv --fit-cohort synthetic-fit --evaluation-cohort synthetic-eval
python -m unittest discover -s tests -v
```

The invented four-sample example has full coverage and a comparison-minus-control
difference of 2.0. The CLI writes JSON to standard output; invalid inputs give
exit status 2 and no report. It does not download files or transmit inputs.
Input hashes and aggregate metrics can still be sensitive: review reports before
sharing them.

| TSV | Exact layout |
|---|---|
| weights | `feature`, `weight` |
| expression | `feature`, then one named column per sample |
| groups | `sample`, `group`, with at least two samples each in `control` and `comparison` |

Use UTF-8, unique row labels, identical sample ID sets and finite values. Feature
labels are matched exactly. Weight coverage is the matched fraction of the
total absolute nonzero weight. The default requires 100%; a lower threshold
requires an explicit `--min-coverage` and changes how you should compare scores.
Each sample score is the signed weighted mean of observed features, normalized
by their absolute weight sum.

This tool does not demonstrate clinical validity, infer a biological mechanism,
estimate uncertainty, or certify independent cohorts. The label check catches
identical caller-provided cohort labels, not participant overlap or hidden
dependencies. It does not include trained weights, study data, or results.
