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

The invented four-sample example reports 3/3 matched features, weight coverage
of 1.0, a control mean of 1.75, and a comparison mean of 3.75. Its
comparison-minus-control difference is 2.0, in score units: it is not a fold
change, p-value, or estimate of clinical benefit. The CLI writes JSON to
standard output; invalid inputs give exit status 2 and no report.

## Use your own score

Start with coefficients fixed before this evaluation and a prepared expression
table on the same scale as the score expects. Replace the three example paths
and both cohort labels. A useful first check is whether the score difference
has the direction you specified before looking at the evaluation data. Report
the group sizes and coverage alongside that contrast; do not use this tool to
choose a cutoff, estimate uncertainty, or select among candidate scores.

| TSV | Exact layout |
|---|---|
| weights | `feature`, `weight` |
| expression | `feature`, then one named column per sample |
| groups | `sample`, `group`, with at least two samples each in `control` and `comparison` |

Use UTF-8, unique row labels, identical sample ID sets and finite values. Each
input TSV is limited to 32 MiB. Feature labels are matched exactly. Weight coverage is the matched fraction of the
total absolute nonzero weight. The default (or explicit `--min-coverage 1`)
requires every feature with a nonzero weight, even if the reported fraction
would round to 100%. A lower threshold explicitly permits partial coverage
and changes how you should compare scores.
Each sample score is the signed weighted mean of observed features, normalized
by their absolute weight sum.

This tool does not demonstrate clinical validity, infer a biological mechanism,
estimate uncertainty, or certify independent cohorts. The label check catches
identical caller-provided cohort labels, not participant overlap or hidden
dependencies. It does not include trained weights, study data, or results.

The CLI does not download files or transmit inputs. Exact input-byte SHA-256
hashes let you check which files were used, but changing only the line endings
also changes a hash. Hashes and aggregate metrics can still be sensitive:
review the JSON before sharing it.

## License

[MIT](LICENSE), for the code in this repository.
