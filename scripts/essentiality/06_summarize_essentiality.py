#!/usr/bin/env python3
"""Stage 6: orthogroup-level DEG evidence and candidate selection.

An orthogroup is a candidate when proteins from all 20 proteomes have a
qualifying DEG hit. This rule was reconstructed from the historical files: it
selects exactly the 53 orthogroups in Step4_candidate_OGs.txt.
A DEG hit is homology-based evidence, not proof of essentiality in Orientia.

With --tie-break historical, ties at orthogroup level resolve to the first row
and mean coverage keeps 4 decimals, as in the historical summary.

Usage:  python scripts/essentiality/06_summarize_essentiality.py [--min-strains 20]
Output: results/essentiality/recreated/
"""
from __future__ import annotations

import importlib.util
from collections import defaultdict
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import orientia_utils as u  # noqa: E402

SUMMARY = ["Orthogroup", "Strains_With_DEG_Hit", "Protein_Hits", "Average_Identity",
           "Average_Coverage", "Best_Bit_Score", "Best_DEG_ID", "Best_Gene_Name",
           "Best_Function", "Best_Organism"]
GENES = ["Orthogroup", "Best_DEG_ID", "Best_Gene_Name", "Best_Function"]


def load_selector():
    """Import stage 5 so both stages share one ranking implementation."""
    path = Path(__file__).with_name("05_select_best_deg_hit.py")
    spec = importlib.util.spec_from_file_location("stage05", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def summarize(best_rows: list[dict], rule: str = "documented") -> list[dict]:
    """Aggregate best-per-query hits to one row per orthogroup."""
    ranking = load_selector().ranking
    coverage_digits = 4 if rule == "historical" else 2
    groups: dict[str, list[dict]] = defaultdict(list)
    for row in best_rows:
        groups[u.orthogroup_of(row["Orientia_Protein"])].append(row)
    summary = []
    for og in sorted(groups):
        rows = groups[og]
        if rule == "historical":
            # Historical table: highest bit score, first row on ties.
            best = max(rows, key=lambda r: float(r["Bit_Score"]))
        else:
            best = min(rows, key=lambda r: ranking(r, rule))
        summary.append({
            "Orthogroup": og,
            "Strains_With_DEG_Hit": len({u.strain_of(r["Orientia_Protein"]) for r in rows}),
            "Protein_Hits": len(rows),
            "Average_Identity": round(sum(float(r["Identity"]) for r in rows) / len(rows), 4),
            "Average_Coverage": round(sum(float(r["Query_Coverage"]) for r in rows) / len(rows), coverage_digits),
            "Best_Bit_Score": best["Bit_Score"], "Best_DEG_ID": best["DEG_ID"],
            "Best_Gene_Name": best["Gene_Name"], "Best_Function": best["Function"],
            "Best_Organism": best["Organism"]})
    return summary


def select_candidates(summary: list[dict], min_strains: int = u.EXPECTED_PROTEOMES) -> list[str]:
    """Orthogroups with DEG hits in at least ``min_strains`` proteomes."""
    return sorted(r["Orthogroup"] for r in summary if int(r["Strains_With_DEG_Hit"]) >= min_strains)


def main() -> None:
    """Command-line entry point."""
    parser = u.make_parser(__doc__)
    parser.add_argument("--tie-break", choices=["documented", "historical"], default="documented")
    parser.add_argument("--min-strains", type=int, default=u.EXPECTED_PROTEOMES,
                        help="strains required (default 20, the research criterion)")
    args = parser.parse_args()
    if not 1 <= args.min_strains <= u.EXPECTED_PROTEOMES:
        parser.error("--min-strains must be between 1 and 20")
    root = args.root
    out = root / "results/essentiality/recreated"
    best = u.read_tsv(out / "DEG_BLASTP_best_per_query.tsv", u.ANNOTATED_COLUMNS)
    summary = summarize(best, args.tie_break)
    candidates = select_candidates(summary, args.min_strains)
    if not candidates:
        raise u.PipelineError("No orthogroup satisfies the strain requirement")
    chosen = set(candidates)
    core = sorted((root / "results/orthology/recreated").glob("Single_Copy_Core_Proteins_*_OGs.faa"))
    if len(core) != 1:
        raise u.PipelineError("Expected one single-copy core FASTA; run stage 3 first")
    records = sorted((r for r in u.read_fasta(core[0]) if u.orthogroup_of(r.header) in chosen),
                     key=lambda r: u.orthogroup_of(r.header))
    u.write_tsv(out / "DEG_Orthogroup_Essentiality_Summary.tsv", SUMMARY, summary)
    u.write_tsv(out / "DEG_Candidate_Genes.tsv", GENES,
                [{k: r[k] for k in GENES} for r in summary if r["Orthogroup"] in chosen])
    u.write_fasta(out / "DEG_Candidate_Proteins.faa", records)
    u.log.info("%d orthogroups have DEG hits; %d candidates (>= %d strains)",
               len(summary), len(candidates), args.min_strains)


if __name__ == "__main__":
    u.run_cli(main)
