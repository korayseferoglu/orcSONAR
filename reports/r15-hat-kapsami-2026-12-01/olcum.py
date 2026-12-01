#!/usr/bin/env python3
"""Per-cell-line channel availability: the confounder behind Claim 2 (R15).

`R12a`'s full-coverage run made this measurable for the first time, because an
unread channel is now written as `null` instead of a number: `ago2_loading` and
`rbp_competition` came back null at every site with the reason in the log, "not
configured for HeLa".

The question this script answers is narrower and sharper than "which channels
are missing". A channel missing in **every** line costs power but confounds
nothing — it cannot explain a difference between two lines. Only
**differentially** missing channels confound, and those are what a cross-line
comparison would be partly measuring instead of biology.

Usage:
    olcum.py        # writes olcum.json next to this file
"""

from __future__ import annotations

import json
import sys
from itertools import combinations
from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parents[2]

#: Lines that carry a run under `results/`, i.e. the ones a cross-line claim
#: would actually be made about today.
RUN_LINES = ("HeLa", "K562", "HepG2")


def configured(value: Any) -> bool:
    """Is this field actually wired to something?

    Args:
        value: The value from `config/cell_lines.yaml`.

    Returns:
        True unless the field is absent, null or empty.
    """
    return value is not None and value != "" and value != []


def main() -> int:
    spec = yaml.safe_load(
        (ROOT / "config/cell_lines.yaml").read_text(encoding="utf-8")
    )
    lines = [name for name, block in spec.items() if isinstance(block, dict)]
    channels = sorted({key for name in lines for key in spec[name]})

    present = {
        channel: sorted(name for name in lines if configured(spec[name].get(channel)))
        for channel in channels
    }
    uniform_absent = [c for c in channels if not present[c]]
    uniform_present = [c for c in channels if len(present[c]) == len(lines)]
    differential = [c for c in channels if 0 < len(present[c]) < len(lines)]

    empty_lines = [
        name for name in lines
        if not any(configured(spec[name].get(c)) for c in channels)
    ]

    #: Channels that could carry a cross-line comparison, per candidate subset:
    #: the intersection of what every line in the subset has. A uniformly
    #: absent channel is excluded first, since it is not part of any
    #: intersection and counting it would understate the feasible fraction.
    live = [c for c in channels if c not in uniform_absent]
    feasibility: dict[str, dict[str, Any]] = {}
    subsets: list[tuple[str, ...]] = []
    subsets += list(combinations(RUN_LINES, 2))
    subsets.append(tuple(RUN_LINES))
    subsets.append(tuple(n for n in lines if n not in empty_lines))
    subsets.append(tuple(lines))
    for subset in subsets:
        shared = [c for c in live if set(subset) <= set(present[c])]
        feasibility["+".join(subset)] = {
            "lines": list(subset),
            "shared": shared,
            "shared_count": len(shared),
            "of_live": len(live),
        }

    record = {
        "question": (
            "Which channels differ in availability between cell lines, and "
            "could a cross-line comparison be restricted to a shared set?"
        ),
        "source": "config/cell_lines.yaml",
        "lines": lines,
        "channels": channels,
        "present_in": present,
        "uniformly_absent": uniform_absent,
        "uniformly_present": uniform_present,
        "differentially_absent": differential,
        "lines_with_nothing_configured": empty_lines,
        "intersection_feasibility": feasibility,
    }
    out = Path(__file__).with_name("olcum.json")
    out.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n",
                   encoding="utf-8")

    print(f"{len(lines)} hat, {len(channels)} kanal")
    print(f"HER hatta yok (karıştırıcı DEĞİL): {uniform_absent}")
    print(f"HER hatta var (karıştırıcı değil): {uniform_present}")
    print(f"FARKLILAŞARAK eksik (KARIŞTIRICI): {len(differential)} kanal")
    print(f"hiç kanalı olmayan hat: {empty_lines}")
    print("\nkesişim yapılabilirliği:")
    for label, entry in feasibility.items():
        print(f"  {label:48s} {entry['shared_count']}/{entry['of_live']}")
    print(f"\nyazıldı: {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
