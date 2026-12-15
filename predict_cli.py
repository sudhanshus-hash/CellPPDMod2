#!/usr/bin/env python3
"""
CellPPD-MOD inference CLI
=========================

Reads peptides, builds the 407-feature dpc_flag matrix, runs the model in
et.joblib, prints JSON on stdout.

    python predict_cli.py --input peptides.fasta

PHP never touches the model -- it writes a temp file, runs this, and parses
the JSON.

Why this file does not reimplement the features
-----------------------------------------------
It imports clean_seq, calc_dpc and add_modification_flags straight from
AAC_DPC_flag_for_Modified.py and reproduces the .dpc_flag path of
process_file() exactly. That is deliberate. An earlier version reimplemented
them and got calc_dpc wrong in a way that raised no error at all:

    calc_dpc deletes X *before* counting, so {nnr:...} joins its neighbours
    into a new dipeptide. AA{nnr:Aib}AA is AAAA (AA = 1.0), not AAXAA.

Every peptide with a non-natural residue would have been scored on a wrong
feature vector. So: import, never copy. Edit the extractor and this follows.

About the model file
--------------------
et.joblib is a dict, not a bare estimator:

    model        ExtraTreesClassifier
    model_name   'ET'
    threshold    0.54      <- the operating point chosen for this model
    features     [...407]  <- canonical column order
    standardize  False

The bundled threshold is the default here. --threshold overrides it.
"""

import argparse
import importlib.util
import json
import os
import sys

# Keep the numeric stack single-threaded and fork-safe. Under Apache on macOS
# (prefork MPM), numpy / scikit-learn built on Apple's Accelerate framework can
# deadlock inside a forked worker, and unbounded BLAS threads under the
# restricted daemon user can stall a prediction until it is killed -- which is
# exactly what a 180-second timeout on a single short peptide looks like. These
# variables must be set BEFORE numpy is imported; numpy is imported lazily much
# further down, so the module top is the correct and only safe place for them.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_var, "1")
os.environ.setdefault("OBJC_DISABLE_INITIALIZE_FORK_SAFETY", "YES")

DEFAULT_EXTRACTOR = "AAC_DPC_flag_for_Modified.py"

MAX_SEQUENCES = 500
MAX_LENGTH = 100          # sanity cap on cleaned length, not a model limit

STANDARD_AA = "ACDEFGHIKLMNPQRSTVWY"
MUT_MAX_LEN = 50          # a length-L peptide makes L*19 mutants; keep the page usable

FLAG_COLUMNS = ["flag_nt", "flag_ct", "flag_ptm", "flag_nnr", "flag_cyc", "flag_d"]


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def load_extractor(path):
    """Import AAC_DPC_flag_for_Modified.py from an explicit path."""
    if not os.path.isfile(path):
        raise SystemExit(
            "Feature extractor not found: %s\n"
            "Place AAC_DPC_flag_for_Modified.py next to this script." % path)

    spec = importlib.util.spec_from_file_location("cellppd_extractor", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    for fn in ("clean_seq", "calc_dpc", "add_modification_flags"):
        if not hasattr(module, fn):
            raise SystemExit("%s does not define %s()." % (path, fn))
    return module


def load_bundle(path):
    """Returns (estimator, features, default_threshold, name)."""
    import joblib
    obj = joblib.load(path)

    if isinstance(obj, dict):
        if "model" not in obj:
            raise SystemExit("et.joblib is a dict but has no 'model' key. "
                             "Keys present: %s" % ", ".join(map(str, obj)))
        model = obj["model"]
        features = list(obj.get("features") or getattr(model, "feature_names_in_", []))
        threshold = float(obj.get("threshold", 0.5))
        name = str(obj.get("model_name", type(model).__name__))

        if obj.get("standardize"):
            raise SystemExit(
                "This bundle sets standardize=True but ships no scaler, so the "
                "features cannot be reproduced. Ask whoever trained it for the "
                "fitted scaler.")
    else:
        model = obj
        features = list(getattr(model, "feature_names_in_", []))
        threshold = 0.5
        name = type(model).__name__

    if not features:
        raise SystemExit("Could not determine the model's feature order.")

    # A forest pickled with n_jobs=-1 will try to fan prediction across every
    # core. On a restricted Apache worker that parallelism can hang; a single
    # peptide gains nothing from it anyway. Force serial prediction.
    if hasattr(model, "n_jobs"):
        try:
            model.n_jobs = 1
        except Exception:
            pass

    return model, features, threshold, name


# ---------------------------------------------------------------------------
# Features -- mirrors the .dpc_flag branch of process_file()
# ---------------------------------------------------------------------------

def align_columns(df_flag, features):
    """Map the model's feature names onto the columns we just produced.

    process_file() does pd.concat([df, dpc_df]) where df is the raw CSV. If
    that CSV has an 'ID' column it collides with the Ile-Asp dipeptide, which
    is also called 'ID'. Two columns end up sharing the name, and on the round
    trip through to_csv/read_csv pandas renames the second one 'ID.1'.

    The model was therefore trained with 'ID.1' *meaning the dipeptide* -- it
    sits at index 142, exactly where ID belongs, and the other 399 dipeptides
    line up. The peptide identifier was never used as a feature.

    We build the frame in memory with no ID column, so nothing gets renamed
    and we have a plain 'ID'. This undoes the suffix so the two line up.
    """
    import re
    import pandas as pd

    out = {}
    unresolved = []

    for name in features:
        if name in df_flag.columns:
            out[name] = df_flag[name]
            continue
        base = re.sub(r"\.\d+$", "", name)
        if base != name and base in df_flag.columns:
            out[name] = df_flag[base]
        else:
            unresolved.append(name)

    if unresolved:
        raise SystemExit(
            "The extractor did not produce %d expected column(s): %s%s"
            % (len(unresolved), ", ".join(unresolved[:8]),
               " ..." if len(unresolved) > 8 else ""))

    return pd.DataFrame(out, columns=features, index=df_flag.index)


def build_matrix(extractor, sequences, features):
    """Same steps as process_file(), in the same order, on an in-memory frame."""
    import pandas as pd

    df = pd.DataFrame({"sequence": list(sequences)})
    dpc = df["sequence"].apply(extractor.calc_dpc).apply(pd.Series)
    df_dpc = pd.concat([df, dpc], axis=1)
    df_flag = extractor.add_modification_flags(df_dpc)

    return align_columns(df_flag, features), df_flag


def natural_residue_count(extractor, raw):
    """Residues actually used by calc_dpc -- X is dropped before counting."""
    return len(extractor.clean_seq(raw).replace("X", ""))


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------

def read_fasta(text):
    records, name, buf = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if buf:
                records.append((name, "".join(buf)))
            name = line[1:].strip() or None
            buf = []
        else:
            buf.append(line)
    if buf:
        records.append((name, "".join(buf)))
    if not records and text.strip():
        records = [(None, text.strip())]

    return [(n or "peptide_%d" % (i + 1), s) for i, (n, s) in enumerate(records)]


def read_csv_records(path):
    """The extractor's own input format: a CSV with a 'sequence' column.

    Delimiter is sniffed rather than assumed -- Excel writes semicolons in
    locales where the comma is a decimal separator, and a semicolon file read
    as comma-delimited collapses into one column called 'ID;sequence'.
    """
    import pandas as pd

    attempts = ({}, {"sep": None, "engine": "python"}, {"sep": ";"}, {"sep": "\t"})
    df = None
    first_readable = None

    for kwargs in attempts:
        try:
            candidate = pd.read_csv(path, **kwargs)
        except Exception:
            continue
        if first_readable is None:
            first_readable = candidate
        if any(str(c).strip().lower() == "sequence" for c in candidate.columns):
            df = candidate
            break

    if df is None:
        if first_readable is None:
            raise SystemExit("That file could not be read as a CSV.")
        raise SystemExit(
            "That CSV has no 'sequence' column. Columns found: %s"
            % ", ".join(str(c) for c in first_readable.columns[:10]))

    cols = {str(c).strip().lower(): c for c in df.columns}
    seq_col = cols["sequence"]
    id_col = cols.get("id")
    names = (df[id_col].astype(str) if id_col is not None
             else pd.Series(["peptide_%d" % (i + 1) for i in range(len(df))]))
    return list(zip(names, df[seq_col].fillna("").astype(str)))


def read_input(path, fmt, stdin_text=None):
    if path is None:
        return read_fasta(stdin_text if stdin_text is not None else sys.stdin.read())
    if fmt == "csv" or (fmt == "auto" and path.lower().endswith(".csv")):
        return read_csv_records(path)
    return read_fasta(open(path, encoding="utf-8", errors="replace").read())


def display_name(feature):
    """'ID.1' is the Ile-Asp dipeptide, renamed by a pandas collision during
    training. Show researchers the real name."""
    return "ID" if feature == "ID.1" else feature


def validate(extractor, records):
    accepted, rejected = [], []
    for name, raw in records:
        clean = extractor.clean_seq(raw)
        if not clean:
            rejected.append((name, raw, "no residues found"))
        elif len(clean) > MAX_LENGTH:
            rejected.append((name, raw, "longer than %d residues" % MAX_LENGTH))
        else:
            accepted.append((name, raw))
    return accepted, rejected


# ---------------------------------------------------------------------------
# Commands
# ---------------------------------------------------------------------------

def positive_index(model, positive_label):
    classes = [str(c) for c in getattr(model, "classes_", [0, 1])]
    target = str(positive_label)
    return classes.index(target) if target in classes else len(classes) - 1


def cmd_selftest(args):
    import sklearn
    extractor = load_extractor(args.extractor)
    model, features, threshold, name = load_bundle(args.model)

    print("scikit-learn installed : %s" % sklearn.__version__)
    print("model                  : %s (%s)" % (name, type(model).__name__))
    print("n_features_in_         : %s" % getattr(model, "n_features_in_", "?"))
    print("features in bundle     : %d" % len(features))
    print("classes_               : %s" % [int(c) for c in getattr(model, "classes_", [])])
    print("bundled threshold      : %s" % threshold)
    print("extractor              : %s" % os.path.basename(args.extractor))

    if sklearn.__version__ != "1.6.1":
        print("\nWARNING: this model was pickled under scikit-learn 1.6.1 and you")
        print("have %s. Install 1.6.1 -- version drift can change" % sklearn.__version__)
        print("results without raising an error.")

    demos = ["GRKKRRQRRRPPQ", "{nt:Acetyl}GRKK{nnr:Aib}RRQRRR{ct:Amide}", "AAAAAAAAAA"]
    X, _ = build_matrix(extractor, demos, features)
    scores = model.predict_proba(X)[:, positive_index(model, args.positive_label)]
    print("\nsmoke test at threshold %s:" % threshold)
    for seq, s in zip(demos, scores):
        print("  %-42s %.4f  %s" % (seq, s, "CPP" if s >= threshold else "Non-CPP"))
    return 0


def cmd_verify(args):
    """Regression check against a .dpc_flag produced by the extractor itself."""
    import pandas as pd

    extractor = load_extractor(args.extractor)
    _, features, _, _ = load_bundle(args.model)

    theirs = pd.read_csv(args.verify)
    source = pd.read_csv(args.csv)
    col = args.seq_column or ("sequence" if "sequence" in source.columns
                              else source.columns[0])

    ours, _ = build_matrix(extractor, source[col].astype(str), features)
    shared = [c for c in features if c in theirs.columns]

    if len(theirs) != len(ours):
        print("Row count differs: file %d, rebuilt %d" % (len(theirs), len(ours)))
        return 1

    diff = theirs[shared].values - ours[shared].values
    worst = abs(diff).max()
    print("rows compared     : %d" % len(ours))
    print("columns compared  : %d of %d" % (len(shared), len(features)))
    print("max abs difference: %.12f" % worst)

    if worst < 1e-9:
        print("\nMATCH -- the web pipeline reproduces your .dpc_flag exactly.")
        return 0

    bad = [c for c in shared if abs(theirs[c].values - ours[c].values).max() > 1e-9]
    print("\nMISMATCH in %d column(s): %s" % (len(bad), ", ".join(bad[:12])))
    print("Both sides call the same functions, so this usually means the")
    print(".dpc_flag and the CSV are not from the same run.")
    return 1


def cmd_predict(args):
    extractor = load_extractor(args.extractor)
    model, features, bundled_threshold, model_name = load_bundle(args.model)
    threshold = bundled_threshold if args.threshold is None else args.threshold

    records = read_input(args.input, args.input_format)
    if len(records) > MAX_SEQUENCES:
        return fail("Too many sequences: %d submitted, limit is %d."
                    % (len(records), MAX_SEQUENCES))

    accepted, rejected = validate(extractor, records)
    if not accepted:
        return fail("No usable sequences found in the submission.",
                    rejected=[{"id": n, "sequence": s, "reason": r}
                              for n, s, r in rejected])

    names = [n for n, _ in accepted]
    raws = [s for _, s in accepted]

    X, full = build_matrix(extractor, raws, features)
    scores = model.predict_proba(X)[:, positive_index(model, args.positive_label)]

    props_for = None
    if args.properties:
        try:
            from properties import compute
            props_for = [p.strip() for p in args.properties.split(",") if p.strip()]
        except ImportError:
            props_for = None

    results = []
    for i, (name, raw) in enumerate(zip(names, raws)):
        row = full.iloc[i]
        clean = extractor.clean_seq(raw)
        natural = natural_residue_count(extractor, raw)

        item = {
            "id": name,
            "sequence": raw,
            "clean": clean,
            "length": int(row["length"]),
            "score": round(float(scores[i]), 4),
            "prediction": "CPP" if scores[i] >= threshold else "Non-CPP",
            "flags": {c: int(row[c]) for c in FLAG_COLUMNS},
        }
        # Fewer than two natural residues means calc_dpc returns all zeros, so
        # the score carries no sequence information. Say so rather than showing
        # a number that looks meaningful.
        if natural < 2:
            item["warning"] = ("only %d natural residue(s) after cleaning, so the "
                               "dipeptide composition is empty" % natural)
        if props_for:
            item["properties"] = compute(clean.replace("X", ""), props_for)
        if args.include_features:
            # Only the non-zero entries. A 20-mer has at most 19 non-zero
            # dipeptides, so this stays small even though the vector is 407 long.
            xrow = X.iloc[i]
            item["features"] = {display_name(c): round(float(xrow[c]), 6)
                                for c in features if float(xrow[c]) != 0.0}
        results.append(item)

    results.sort(key=lambda r: r["score"], reverse=True)

    print(json.dumps({
        "ok": True,
        "threshold": round(float(threshold), 4),
        "threshold_is_default": args.threshold is None,
        "model": model_name,
        "count": len(results),
        "results": results,
        "rejected": [{"id": n, "sequence": s, "reason": r} for n, s, r in rejected],
    }))
    return 0


def cmd_mutate(args):
    """Mutational series: score a peptide and all its single-residue mutants.

    Defined on a PLAIN natural-residue sequence. A modification tag makes
    'position 4' ambiguous -- is {nnr:Aib} one position or zero? -- so tagged
    input is refused with a clear message rather than scanned incorrectly.

    Every mutant is scored by the same Extra Trees model the Prediction module
    uses, in a single predict_proba call, so this is fast even at 950 mutants.
    """
    extractor = load_extractor(args.extractor)
    model, features, bundled_threshold, model_name = load_bundle(args.model)
    threshold = bundled_threshold if args.threshold is None else args.threshold

    records = read_input(args.input, args.input_format)
    if not records:
        return fail("No sequence submitted.")
    name, raw = records[0]

    if "{" in raw or "}" in raw:
        return fail("The mutational series works on a plain sequence in "
                    "single-letter code, without modification tags. Remove the "
                    "{...} annotations and submit the bare sequence.")

    parent = extractor.clean_seq(raw).replace("X", "")
    unknown = sorted({c for c in parent if c not in STANDARD_AA})
    if unknown:
        return fail("Unrecognised residue(s): %s. Use the 20 standard "
                    "amino acids in single-letter code." % ", ".join(unknown))
    if len(parent) < 2:
        return fail("Need at least two residues to mutate.")
    if len(parent) > MUT_MAX_LEN:
        return fail("The mutational series is limited to %d residues "
                    "(this peptide has %d). Longer peptides make too many "
                    "mutants to score at once -- use the Prediction module."
                    % (MUT_MAX_LEN, len(parent)))

    # Build the parent plus every single-residue substitution.
    variants = [parent]
    meta = [None]                      # meta[0] is the parent placeholder
    for i, wt in enumerate(parent):
        for aa in STANDARD_AA:
            if aa == wt:
                continue
            variants.append(parent[:i] + aa + parent[i + 1:])
            meta.append((i + 1, wt, aa))

    X, _ = build_matrix(extractor, variants, features)
    scores = model.predict_proba(X)[:, positive_index(model, args.positive_label)]

    parent_score = float(scores[0])
    parent_obj = {
        "sequence": parent,
        "length": len(parent),
        "score": round(parent_score, 4),
        "prediction": "CPP" if parent_score >= threshold else "Non-CPP",
    }

    results = []
    for idx in range(1, len(variants)):
        pos, wt, aa = meta[idx]
        s = float(scores[idx])
        results.append({
            "position": pos,
            "wild_type": wt,
            "mutant": aa,
            "mutation": "%s%d%s" % (wt, pos, aa),
            "sequence": variants[idx],
            "score": round(s, 4),
            "delta": round(s - parent_score, 4),
            "prediction": "CPP" if s >= threshold else "Non-CPP",
        })

    results.sort(key=lambda r: r["score"], reverse=True)

    print(json.dumps({
        "ok": True,
        "mode": "mutate",
        "model": model_name,
        "threshold": round(float(threshold), 4),
        "threshold_is_default": args.threshold is None,
        "id": name,
        "parent": parent_obj,
        "count": len(results),
        "results": results,
    }))
    return 0


def fail(message, **extra):
    payload = {"ok": False, "error": message}
    payload.update(extra)
    print(json.dumps(payload))
    return 1


# ---------------------------------------------------------------------------

def main():
    here = os.path.dirname(os.path.abspath(__file__))

    p = argparse.ArgumentParser(description="CellPPD-MOD prediction")
    p.add_argument("--input", help="FASTA file; omit to read stdin")
    p.add_argument("--model", default=os.path.join(here, "et.joblib"))
    p.add_argument("--extractor", default=os.path.join(here, DEFAULT_EXTRACTOR))
    p.add_argument("--threshold", type=float, default=None,
                   help="override the threshold bundled with the model")
    p.add_argument("--positive-label", default=1)
    p.add_argument("--properties", help="comma-separated property names")
    p.add_argument("--input-format", choices=("auto", "fasta", "csv"), default="auto",
                   help="'csv' expects a 'sequence' column, as process_file does")
    p.add_argument("--include-features", action="store_true",
                   help="return the non-zero dpc_flag features for each peptide")
    p.add_argument("--mutate", action="store_true",
                   help="mutational series: score a peptide and all its single-residue mutants")
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--verify", metavar="DPC_FLAG_FILE")
    p.add_argument("--csv", help="the peptide CSV that produced --verify")
    p.add_argument("--seq-column", help="sequence column in --csv")
    args = p.parse_args()

    try:
        if args.selftest:
            return cmd_selftest(args)
        if args.verify:
            if not args.csv:
                return fail("--verify also needs --csv (the input it came from).")
            return cmd_verify(args)
        if args.mutate:
            return cmd_mutate(args)
        return cmd_predict(args)
    except SystemExit as exc:
        # SystemExit is raised with a written explanation ("that CSV has no
        # 'sequence' column", "feature mismatch"). Without this it goes to
        # stderr as bare text and PHP can only report "no valid output",
        # burying the one sentence that says what to fix.
        if args.selftest or args.verify or not isinstance(exc.code, str):
            raise
        return fail(exc.code)
    except Exception as exc:
        if args.selftest or args.verify:
            raise
        return fail("%s: %s" % (type(exc).__name__, exc))


if __name__ == "__main__":
    sys.exit(main())
