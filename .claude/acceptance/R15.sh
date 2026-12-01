#!/usr/bin/env bash
# Kabul kriteri — R15: "§6'da hatlar arası kapsam farkı ölçülmüş matrisiyle
# yazılı ve ne yapılacağı bağlanmış (tabakalandırma, dışlama ya da beyan)".
#
# Dokuz ölçüm. Kapı hiçbir sayıyı HARDCODE ETMİYOR: matrisi
# `config/cell_lines.yaml`'dan **yeniden türetip** belgenin yazdığı sayılarla
# karşılaştırıyor. Yani config değişir de belge değişmezse kapı kırmızıya
# düşer — `H9`'un tek-kopya kuralının bu bölüme uygulanması.
#
#   1  §6.7 var ve `R15`'e atıflı
#   2  AYIRT EDİCİ: belgedeki "farklılaşarak eksik" sayısı config'den
#      yeniden türetilen sayıyla aynı
#   3  AYIRT EDİCİ: belgedeki "her hatta yok" sayısı da türetilenle aynı —
#      ve bu ayrımın kendisi yazılı (her hatta eksik olan kanal karıştırıcı
#      DEĞİL, yalnız güç kaybı)
#   4  AYIRT EDİCİ: yapılabilirlik tablosunun en az üç satırı türetilen
#      kesişimlerle birebir uyuşuyor, **0/9 ve 9/9 uçları dahil**. Uçlar
#      olmadan tablo "bir şeyler yazdım" olurdu; uçlar kuralın gerçekten
#      sınırlayıcı olduğunun kanıtı
#   5  KARAR yazılı: İddia 2 birincil analizin kapsamı dışında, ve İKİ
#      bağımsız sebep adlandırılmış (`E8`'in gerçek referans yokluğu ve bu
#      bölümün karıştırıcısı)
#   6  ÜÇ ÖNKOŞUL bağlanmış: kısıtlama, matrisin raporlanması, boş hattın
#      dışlanması
#   7  İMPUTASYON açıkça reddedilmiş ve gerekçesi MNAR
#   8  BEYAN EDİLEN SINIR yazılı: kısıtlanmış model ürünün modeli değil
#   9  KONTROL: `Huh7` boşluğu kendi satırına (`B24`) yazılmış ve o satır
#      HÂLÂ AÇIK. Kapanmışsa kesişimler değişmiş olurdu ve belge bayatlar
#
# ⚠️ Ağ istemiyor.

set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT" || exit 1

fail() { echo "GEÇMEDİ — $1"; exit 1; }

# shellcheck source=_lib.sh
. "$(dirname "${BASH_SOURCE[0]}")/_lib.sh"

PY=""
for cand in "${PYTHON:-}" python3 python; do
    [ -n "$cand" ] || continue
    if "$cand" -c "import yaml" >/dev/null 2>&1; then PY="$cand"; break; fi
done
[ -n "$PY" ] || fail "PyYAML içeren yorumlayıcı bulunamadı; PYTHON=... ile ver"
echo "# yorumlayıcı: $PY"

warn_untracked docs .claude reports || true

"$PY" "$(dirname "${BASH_SOURCE[0]}")/r15_check.py"
