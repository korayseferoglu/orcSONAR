#!/usr/bin/env python3
"""Which published saRNA produced each run under `results/`? (B21)

`B12` cannot re-run a pipeline whose input is unknown, and three of the four
runs were produced with an saRNA sequence that was passed at run time and never
recorded. This script is the verification half of the recovery: given candidate
sequences read verbatim from the literature, it decides which one each run was
actually computed from, using constraints the old outputs still carry.

Two constraints, and they are independent of each other:

1. **The seed.** `stage2_mirbase.json` records `sarna_seed`, which rule 10
   defines as positions 2-8 — Python ``[1:8]`` — of the sequence. A candidate
   must reproduce it exactly.
2. **The immune screen.** `stage6_immune.json` records which motifs were found
   in the saRNA and at which position. Running the project's own
   `screen_immune_motifs` on a candidate must reproduce that list, position
   included.

Constraint 2 is what makes this a measurement rather than a guess: it is
sensitive to a one-nucleotide shift in the 5' register, which is exactly the
difference between the two published forms of the CEBPA saRNA.

Usage:
    olcum.py            # verify every run against the recorded candidates
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.core.config import config_from_mapping  # noqa: E402
from src.stage6_execution.immune_screen import screen_immune_motifs  # noqa: E402

#: Candidates read VERBATIM from the sources named beside them. Nothing here is
#: from memory; every string was fetched and quoted in README.md.
CANDIDATES: dict[str, dict[str, str]] = {
    # CN108291228A (MiNA Therapeutics, C/EBP alpha saRNA), Sequence Listing.
    # CEBPA-51 is the 2'-O-methyl-modified form of AW1-51; the patent lists
    # both registers, and they differ by one 5' nucleotide.
    "AW1 19-mer sense (SEQ ID 1/46)": {
        "seq": "CGGTCATTGTCACTGGTCA",
        "source": "CN108291228A SEQ ID NO:1, NO:46 ('positive-sense strand ... 883rd beginning')",
    },
    "AW1 21-mer sense (SEQ ID 50)": {
        "seq": "CGGTCATTGTCACTGGTCATT",
        "source": "CN108291228A SEQ ID NO:50",
    },
    "AW1 19-mer antisense (SEQ ID 2/47)": {
        "seq": "TGACCAGTGACAATGACCG",
        "source": "CN108291228A SEQ ID NO:2, NO:47",
    },
    "CEBPA-51 sense (SEQ ID 110/73/94)": {
        "seq": "GCGGTCATTGTCACTGGTCTT",
        "source": "CN108291228A SEQ ID NO:110 (2'-OMe pattern annotated)",
    },
    "CEBPA-51 antisense (SEQ ID 109/75/93)": {
        "seq": "GACCAGTGACAATGACCGCTT",
        "source": "CN108291228A SEQ ID NO:109 (2'-OMe at 20-21)",
    },
    # US20130210146A1 Table 1 — eleven MYC saRNAs, sense strands.
    "dsMYC-961 sense (SEQ ID 41)": {
        "seq": "GCATACATAATGCATAATA", "source": "US20130210146A1 Table 1 SEQ ID NO:41"},
    "dsMYC-826 sense (SEQ ID 43)": {
        "seq": "GACACATCTCAGGGCTAAA", "source": "US20130210146A1 Table 1 SEQ ID NO:43"},
    "dsMYC-747 sense (SEQ ID 45)": {
        "seq": "TCTGCTGCTTTGGCAGCAA", "source": "US20130210146A1 Table 1 SEQ ID NO:45"},
    "dsMYC-690 sense (SEQ ID 47)": {
        "seq": "GATAGCTGTGCATACATAA", "source": "US20130210146A1 Table 1 SEQ ID NO:47"},
    "dsMYC-496 sense (SEQ ID 51)": {
        "seq": "GCCCATTAATACCCTTCTT", "source": "US20130210146A1 Table 1 SEQ ID NO:51"},
    "dsMYC-442 sense (SEQ ID 53)": {
        "seq": "GGCCCTTTCCCCAGCCTTA", "source": "US20130210146A1 Table 1 SEQ ID NO:53"},
    "dsMYC-316 sense (SEQ ID 55)": {
        "seq": "CAAGGATGCGGTTTGTCAA", "source": "US20130210146A1 Table 1 SEQ ID NO:55"},
    "dsMYC-310 sense (SEQ ID 57)": {
        "seq": "TGCGGTTTGTCAAACAGTA", "source": "US20130210146A1 Table 1 SEQ ID NO:57"},
    "dsMYC-261 sense (SEQ ID 59)": {
        "seq": "AGGGTTTGAGAGGGAGCAA", "source": "US20130210146A1 Table 1 SEQ ID NO:59"},
    "dsMYC-199 sense (SEQ ID 61)": {
        "seq": "ACTCTGTTTACATCCTAGA", "source": "US20130210146A1 Table 1 SEQ ID NO:61"},
    # The one sequence the repository does commit, for use as a control.
    "config sarna_sequence (VEGFA)": {
        "seq": "GCAACCATAGCCTCGGCCGC",
        "source": "config/config.yaml — provenance unknown, see README §3",
    },
}

RUNS = ("VEGFA_HeLa", "VEGFA_K562", "CEBPA_HepG2", "MYC_K562")


def recorded(run: str) -> dict[str, Any]:
    """What the run's outputs still say about its input saRNA.

    Args:
        run: Run directory name under ``results/``.

    Returns:
        ``{"seed": str | None, "immune": list, "total_hits": int | None}``.
    """
    base = ROOT / "results" / run
    seed = None
    mirbase = base / "stage2_mirbase.json"
    if mirbase.is_file():
        doc = json.loads(mirbase.read_text(encoding="utf-8"))
        seed = doc.get("mirbase_result", doc).get("sarna_seed")
    immune: list[Any] = []
    hits = None
    immune_path = base / "stage6_immune.json"
    if immune_path.is_file():
        doc = json.loads(immune_path.read_text(encoding="utf-8"))
        block = doc.get("sarna_immune", {})
        immune = block.get("motifs_found", [])
        hits = block.get("total_hits")
    return {"seed": seed, "immune": immune, "total_hits": hits}


def screen(seq: str, motifs_path: str) -> dict[str, Any]:
    """Run the project's immune screen on a DNA-alphabet candidate."""
    result = screen_immune_motifs(seq.replace("T", "U"), motifs_path)
    return {
        "total_hits": result.total_hits,
        "motifs": [
            {"motif": m.motif, "position": m.position, "strand": m.strand}
            for m in result.motifs_found
        ],
    }


def main() -> int:
    cfg = config_from_mapping(
        yaml.safe_load((ROOT / "config/config.yaml").read_text(encoding="utf-8"))
    )
    motifs_path = cfg.data_paths.immune_motifs

    record: dict[str, Any] = {
        "question": "Which candidate sequence was each run computed from?",
        "constraints": [
            "seed: candidate[1:8] must equal the run's recorded sarna_seed (rule 10)",
            "immune: screen_immune_motifs(candidate) must reproduce the run's "
            "recorded motif list, position included",
        ],
        "candidates": {k: v["source"] for k, v in CANDIDATES.items()},
        "runs": {},
    }

    for run in RUNS:
        facts = recorded(run)
        if facts["seed"] is None:
            record["runs"][run] = {"error": "no sarna_seed recorded"}
            continue
        matches = []
        for label, entry in CANDIDATES.items():
            seq = entry["seq"]
            seed_ok = seq[1:8] == facts["seed"]
            screened = screen(seq, motifs_path)
            immune_ok = (
                screened["total_hits"] == facts["total_hits"]
                and screened["motifs"] == facts["immune"]
            )
            if seed_ok or immune_ok:
                matches.append({
                    "candidate": label,
                    "length": len(seq),
                    "seed_slice": seq[1:8],
                    "seed_matches": seed_ok,
                    "immune_matches": immune_ok,
                    "screened": screened,
                })
        both = [m for m in matches if m["seed_matches"] and m["immune_matches"]]
        record["runs"][run] = {
            "recorded": facts,
            "partial_or_full_matches": matches,
            "satisfies_both": [m["candidate"] for m in both],
        }
        verdict = (
            f"{len(both)} aday iki kısıtı da karşılıyor" if both
            else "HİÇBİR aday iki kısıtı da karşılamıyor"
        )
        print(f"\n{run}: seed={facts['seed']} hits={facts['total_hits']} → {verdict}")
        for m in both:
            print(f"    ✅ {m['candidate']} (n={m['length']})")
        for m in matches:
            if m not in both:
                print(f"    ~  {m['candidate']}: seed={m['seed_matches']} "
                      f"immün={m['immune_matches']} ([1:8]={m['seed_slice']})")

    out = Path(__file__).with_name("olcum.json")
    out.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8")
    print(f"\nyazıldı: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
