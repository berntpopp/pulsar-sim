#!/usr/bin/env python3
"""Score pulsar-analyses `deep_intronic_outliers.tsv` against injected private pseudoexons.

    python3 -I score_deep_intronic.py <cohort/truth_sample_events.tsv> <deep_intronic_outliers.tsv> [tol_bp=10]

A truth pseudoexon is recovered when a `DeepIntronic_Pseudoexon` call names its carrier sample
and both exon ends lie within `tol_bp`. Calls not matching any injected pseudoexon are false
positives (the cohort has no other simulated pseudoexons). Prints JSON.
"""
import json
import sys


def rows(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]


def main():
    truth_path, calls_path = sys.argv[1], sys.argv[2]
    tol = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    truth = [r for r in rows(truth_path) if r["kind"] == "pseudoexon"]
    calls = [r for r in rows(calls_path) if r["event_class"] == "DeepIntronic_Pseudoexon"]

    def hit(t, c):
        same_sample = c["carrier_sample"].split(",")[0].strip() == t["sample_id"]
        return (
            same_sample
            and c["chrom"] == t["chrom"]
            and abs(int(c["pe_start_0b"]) - int(t["start_0b"])) <= tol
            and abs(int(c["pe_end_0b"]) - int(t["end_0b"])) <= tol
        )

    recovered = [t["event_id"] for t in truth if any(hit(t, c) for c in calls)]
    true_calls = sum(1 for c in calls if any(hit(t, c) for t in truth))
    print(json.dumps({
        "truth_pseudoexons": len(truth),
        "recovered": len(recovered),
        "recall": len(recovered) / len(truth) if truth else None,
        "calls": len(calls),
        "precision": true_calls / len(calls) if calls else None,
        "recovered_ids": recovered,
        "missed_ids": [t["event_id"] for t in truth if t["event_id"] not in recovered],
        "tolerance_bp": tol,
    }, indent=2))


if __name__ == "__main__":
    main()
