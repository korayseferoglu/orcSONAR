#!/usr/bin/env python3
"""R15's nine measurements. Called by `R15.sh`, which documents them."""

from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Any

import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / ".claude/hooks"))

DOC = (ROOT / "docs/PRE_REGISTRATION.md").read_text(encoding="utf-8")
problems: list[str] = []


def configured(value: Any) -> bool:
    return value is not None and value != "" and value != []


# ---- matrisi config'den YENİDEN TÜRET -----------------------------------
spec = yaml.safe_load((ROOT / "config/cell_lines.yaml").read_text(encoding="utf-8"))
lines = [n for n, b in spec.items() if isinstance(b, dict)]
channels = sorted({k for n in lines for k in spec[n]})
present = {c: {n for n in lines if configured(spec[n].get(c))} for c in channels}
uniform_absent = [c for c in channels if not present[c]]
differential = [c for c in channels if 0 < len(present[c]) < len(lines)]
live = [c for c in channels if c not in uniform_absent]
empty_lines = [n for n in lines if not any(configured(spec[n].get(c)) for c in channels)]


def shared(subset: tuple[str, ...]) -> int:
    return len([c for c in live if set(subset) <= present[c]])


# §6.7 gövdesini ayır
match = re.search(r"### 6\.7 (.*?)(?=\n## |\n### 7\.)", DOC, re.S)
BODY = match.group(0) if match else ""

# ---- 1 ------------------------------------------------------------------
if not BODY:
    problems.append("§6.7 bölümü yok")
elif "`R15`" not in BODY:
    problems.append("§6.7 hangi maddeden geldiğini söylemiyor")
else:
    print(f"  1  §6.7 var ({len(BODY)} karakter) ve `R15`'e atıflı")

# ---- 2, 3  AYIRT EDİCİ: sayılar yeniden türetilenle uyuşuyor ------------
def claims_number(pattern: str) -> int | None:
    found = re.search(pattern, BODY)
    return int(found.group(1)) if found else None

diff_claimed = claims_number(r"\*\*(\d+)\*\*\s*/\s*10\s*\|\s*\*\*evet\*\*")
if diff_claimed is None:
    problems.append("belge 'farklılaşarak eksik' sayısını tabloda vermiyor")
elif diff_claimed != len(differential):
    problems.append(
        f"belge farklılaşarak eksik kanalı {diff_claimed} diyor, config'den "
        f"türetilen {len(differential)} — belge bayatlamış"
    )
else:
    print(f"  2  farklılaşarak eksik {diff_claimed}/{len(channels)} = türetilen")

abs_claimed = claims_number(r"her hatta \*\*yok\*\*[^|]*\|\s*(\d+)\s*/\s*10")
if abs_claimed is None:
    problems.append("belge 'her hatta yok' sayısını tabloda vermiyor")
elif abs_claimed != len(uniform_absent):
    problems.append(
        f"belge her hatta yok {abs_claimed} diyor, türetilen {len(uniform_absent)}"
    )
elif "karıştırıcı" not in BODY or "güç kaybı" not in BODY:
    problems.append(
        "her hatta eksik olanın karıştırıcı OLMADIĞI ayrımı yazılı değil — "
        "bu ayrım bölümün bütün mantığı"
    )
else:
    print(f"  3  her hatta yok {abs_claimed}/{len(channels)} = türetilen, ve "
          "karıştırıcı olmadığı yazılı")

# ---- 4  AYIRT EDİCİ: yapılabilirlik tablosu, uçlar dahil ---------------
rows = re.findall(r"\|\s*([^|]*?)\s*\|\s*\**(\d+)\s*/\s*(\d+)\**\s*\|", BODY)
checked = 0
extremes = {0: False, len(live): False}
for label, got, of_ in rows:
    if int(of_) != len(live):
        continue
    names = [n for n in lines if n in label]
    if not names or len(names) < 2:
        continue
    expected = shared(tuple(names))
    if expected != int(got):
        problems.append(
            f"yapılabilirlik satırı '{label.strip()}' {got}/{of_} diyor, "
            f"türetilen {expected}/{len(live)}"
        )
    else:
        checked += 1
        if int(got) in extremes:
            extremes[int(got)] = True
if checked < 3:
    problems.append(
        f"yapılabilirlik tablosunda yalnız {checked} satır doğrulanabildi; "
        "en az üç gerekiyor"
    )
elif not extremes[0] or not extremes[len(live)]:
    problems.append(
        f"tablo uçları içermiyor (0/{len(live)}: {extremes[0]}, "
        f"{len(live)}/{len(live)}: {extremes[len(live)]}) — uçlar olmadan "
        "kuralın gerçekten sınırlayıcı olduğu gösterilmiyor"
    )
else:
    print(f"  4  yapılabilirlik tablosu: {checked} satır türetilenle uyuşuyor, "
          f"0/{len(live)} ve {len(live)}/{len(live)} uçları dahil")

# ---- 5  KARAR ----------------------------------------------------------
decided = re.search(r"İddia 2.{0,80}kapsam", BODY, re.S) or re.search(
    r"kapsam.{0,80}DIŞINDADIR", BODY, re.S
)
if not decided:
    problems.append("İddia 2'nin kapsam dışı olduğu yazılı değil")
elif "`E8`" not in BODY:
    problems.append(
        "iki bağımsız sebepten biri (`E8`'in gerçek referans ölçümü) "
        "adlandırılmamış — tek sebebe dayanan bir kapsam kararı, o sebep "
        "çözülünce sessizce geçersiz olur"
    )
else:
    print("  5  karar yazılı ve iki bağımsız sebep adlandırılmış (`E8` + bu bölüm)")

# ---- 6  ÜÇ ÖNKOŞUL -----------------------------------------------------
needed = {
    "kısıtlama": r"kısıtlan",
    "matrisin raporlanması": r"[Mm]atris raporlan|tablo.{0,30}yayında",
    "boş hattın dışlanması": r"[Hh]iç kanalı olmayan hat.{0,40}dışlan",
}
missing = [name for name, pat in needed.items() if not re.search(pat, BODY)]
if missing:
    problems.append(f"bağlanmamış önkoşul: {missing}")
else:
    print("  6  üç önkoşul da bağlanmış")

# ---- 7  İMPUTASYON -----------------------------------------------------
if not re.search(r"[İi]mputasyon yok|[İi]mputasyon.{0,20}yok", BODY):
    problems.append("imputasyonun reddi yazılı değil")
elif "MNAR" not in BODY:
    problems.append(
        "imputasyon reddedilmiş ama gerekçesi MNAR olarak adlandırılmamış — "
        "rastgele eksiklikte imputasyon meşru olurdu, mesele tam bu"
    )
else:
    print("  7  imputasyon reddedilmiş, gerekçe MNAR")

# ---- 8  BEYAN EDİLEN SINIR ---------------------------------------------
if not re.search(r"ürünün modeli değil", BODY):
    problems.append(
        "kısıtlamanın bedeli yazılı değil: kısıtlanmış model ürünün modeli "
        "değildir ve test ürünün ayrımını ölçmez"
    )
else:
    print("  8  beyan edilen sınır yazılı (kısıtlanmış model ≠ ürünün modeli)")

# ---- 9  KONTROL: B24 açık mı ------------------------------------------
import _status  # noqa: E402

items = {i.id: i for i in _status.parse_roadmap(
    (ROOT / "SCIENTIFIC_ROADMAP.md").read_text(encoding="utf-8")
)}
b24 = items.get("B24")
if b24 is None:
    problems.append("`Huh7` boşluğu kendi satırına yazılmamış (`B24` yok)")
elif "DONE" in b24.status:
    problems.append(
        "`B24` kapanmış ama §6.7 hâlâ `Huh7`'yi boş sayıyor — kesişimler "
        "değişmiş olmalı, belge bayat"
    )
elif not empty_lines:
    problems.append(
        "config'de artık boş hat yok ama §6.7 `Huh7`'yi boş anlatıyor"
    )
else:
    print(f"  9  kontrol: `B24` açık ve config'de boş hat hâlâ var {empty_lines}")

for problem in problems:
    print(f"  HATA {problem}")
if problems:
    print("\nGEÇMEDİ — yukarıdaki ölçümler")
    sys.exit(1)
print("\nGEÇTİ — §6.7 hatlar arası kapsam farkını ÖLÇÜLMÜŞ matrisiyle yazıyor,")
print("        matrisin her sayısı `config/cell_lines.yaml`'dan yeniden")
print("        türetilerek doğrulandı (kapı hiçbir sayıyı hardcode etmiyor),")
print("        karar iki bağımsız sebebe dayanıyor, üç önkoşul bağlandı, ve")
print("        kısıtlamanın bedeli beyan edildi.")
