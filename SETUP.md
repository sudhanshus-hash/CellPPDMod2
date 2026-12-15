# Prediction backend — setup

PHP cannot load `et.joblib`; it is a scikit-learn object, so only Python can
read it. The flow is:

```
predict.html  --POST-->  predict.php  --runs-->  backend/predict_cli.py
                              |                        |
                              |<-------- JSON ---------+
                              v
                        results.php
```

Both sides have been run end to end against your real model and your real
extractor: PHP 8.3 serving the pages, real form posts, real file uploads.
Fifteen request scenarios pass, and the four ways setup can break are each
detected and explained.

---

## What is already here

```
cellppdmod/
├─ config.php        settings + Python auto-detection
├─ setup.php         diagnostics — open this first
├─ predict.php       Prediction form handler
├─ results.php       Prediction result table
├─ design.php        Mutational-series handler + result table
└─ backend/
   ├─ et.joblib                       your model
   ├─ AAC_DPC_flag_for_Modified.py    your extractor
   ├─ predict_cli.py                  inference CLI (predict + mutate)
   ├─ properties.py                   physicochemical columns
   ├─ requirements.txt
   └─ SETUP.md                        this file
```

Two entry points share one backend:

- **Prediction** — `predict.html → predict.php → predict_cli.py` (default mode)
- **Mutational series** — `design.html → design.php → predict_cli.py --mutate`

`predict_cli.py` **imports** `clean_seq`, `calc_dpc` and
`add_modification_flags` from your script rather than reimplementing them, and
reproduces the `.dpc_flag` branch of `process_file()` step for step. If you
edit the extractor, the web server follows automatically. This is not just
tidiness — see "Two things worth knowing" below.

## Setup, in two steps

### 1. Install Python and the packages

If Python is not installed, get it from python.org and **tick "Add Python to
PATH"** during setup. Then, in a command prompt:

```
pip install -r backend/requirements.txt
```

The model was pickled under **scikit-learn 1.6.1**, which is what
requirements.txt pins. Version drift on tree ensembles can change results
without raising an error.

### 2. Open setup.php in a browser

```
http://localhost/cellppdmod/setup.php
```

That page checks every link in the chain and tells you which one is broken
and how to fix it:

- PHP version, and whether `proc_open` is enabled
- All four backend files present
- Whether the temp folder is writable
- Whether Python can be found, and which one it picked
- Whether scikit-learn, joblib, pandas and numpy are installed
- Whether `et.joblib` loads
- **A real prediction, run there and then** — TAT should score about 0.98

When every row says PASS, the prediction page works. Nothing to configure by
hand: Python is located automatically, including per-user installs under
`AppData\Local\Programs\Python` and the `py` launcher. The winner is cached
in `backend/.python-path` so the search runs once.

Only if setup.php says Python cannot be found do you edit anything — put the
full path into `$PYTHON` at the top of `config.php`.

---

## Two things worth knowing about your files

### 1. `calc_dpc` deletes X before counting

`{nnr:...}` becomes X in `clean_seq`, then `calc_dpc` removes X entirely — so
a non-natural residue **joins its neighbours into a new dipeptide**:

```
AA{nnr:Aib}AA  ->  clean_seq -> "AAXAA"  ->  calc_dpc -> "AAAA"  ->  AA = 1.0
```

An earlier version of this backend kept the X and skipped pairs containing it,
giving `AA = 0.5`. Same 407 columns, no error, wrong answer, on exactly the
peptides this server exists to score. That is why `predict_cli.py` imports
your functions instead of copying them — please keep it that way.

### 2. The model expects a feature called `ID.1`

Not a mistake, and not the peptide identifier. In `process_file`:

```python
df_dpc = pd.concat([df, dpc_df], axis=1)
```

your input CSV has an `ID` column and `dpc_df` has one too — `ID` is the
Ile-Asp dipeptide. Two columns end up sharing the name, and the round trip
through `to_csv`/`read_csv` renames the second to `ID.1`. The model was
trained on that file, so its feature list says `ID.1` at index 142, exactly
where `ID` belongs; the other 399 dipeptides line up perfectly.

`predict_cli.py` builds the frame in memory with no `ID` column, so nothing
gets renamed, and `align_columns()` maps `ID.1` back onto `ID`. Handled — but
if you retrain, consider dropping or renaming the CSV's `ID` column first so
the collision does not recur.

---

## Model behaviour worth checking before this goes public

Scoring a spread of sequences at the bundled threshold of 0.54:

| Peptide | Score | Call |
| --- | --- | --- |
| Penetratin `RQIKIWFQNRRMKWKK` | 0.99 | CPP |
| TAT `GRKKRRQRRRPPQ` | 0.98 | CPP |
| Nona-arginine `RRRRRRRRR` | 0.96 | CPP |
| **Transportan** `GWTLNSAGYLLGKINLKALAALAKKIL` | **0.43** | Non-CPP |
| **Model amphipathic** `KLALKLALKALKAALKLA` | **0.34** | Non-CPP |
| **Poly-glycine** `GGGGGGGGGG` | **0.74** | CPP |
| **Poly-alanine** `AAAAAAAAAA` | **0.71** | CPP |
| **Poly-aspartate** `DDDDDDDDDD` | **0.65** | CPP |
| **Poly-glutamate** `EEEEEEEEEE` | **0.64** | CPP |
| Random 20-mer `ACDEFGHIKLMNPQRSTVWY` | 0.17 | Non-CPP |

Two patterns, both worth a look:

- **Anionic homopolymers score as CPP.** Poly-D and poly-E are about as far
  from a cationic CPP as a peptide gets. A homopolymer produces a degenerate
  DPC vector — one feature at 1.0, 399 zeros — which is probably outside
  anything in training, so the trees extrapolate oddly. Adding homopolymers
  and scrambled sequences to the negative set would likely fix it.
- **Amphipathic CPPs are missed.** Transportan is a well-established CPP and
  scores 0.43. The model looks tuned toward arginine-rich cationic CPPs.

Neither blocks deployment, and neither is something I can fix from outside the
training data — but a reviewer typing poly-E into a public server would notice.
Worth checking the composition of your negative set.

---

## Not finished

**Six physicochemical properties return null.** Molecular weight, charge, pI
and hydropathicity are computed from first principles and correct. The other
six each need a specific published residue scale; paste your tables into
`SCALES` in `properties.py` and the columns start working. Until then the
table shows a dash rather than a number I guessed at.

**Mutational series is now wired up.** `design.html → design.php →
predict_cli.py --mutate` scores a peptide and every single-residue mutant with
the same Extra Trees model, ranks them, and shows the change from the parent's
score. It works on a plain natural-residue sequence up to 50 residues (a length
cap so the mutant table stays usable); tagged or oversized input is refused with
a clear message. `MUT_MAX_LEN` at the top of `predict_cli.py` changes the cap.

## Security notes

Sequences go to a temp file and are passed by path, never interpolated into a
shell. Thresholds and property names are checked against whitelists, the model
comes from a fixed map, and the character filter allows only FASTA plus the
`{tag:value}` syntax. Jobs are killed after 120 seconds. Add a rate limit
before putting this on a public server.
