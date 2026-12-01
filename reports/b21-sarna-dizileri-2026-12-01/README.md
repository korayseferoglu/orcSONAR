# B21 — koşuların saRNA dizileri: literatür taraması ve doğrulama (2026-12-01)

`B12` girdisi bilinmeyen bir boru hattını yeniden koşamaz. Dört koşudan üçünün
saRNA dizisi çalışma anında `--config` ile geçilmiş ve hiçbir yere
kaydedilmemiş. Bu dizin, o dizileri **yayından** kurtarma girişiminin ölçülmüş
sonucudur.

## Yöntem — ve neden bu bir ölçüm, tahmin değil

Eski çıktılar girdiye dair iki **birbirinden bağımsız** kısıt taşıyor:

1. **Seed.** `stage2_mirbase.json` → `sarna_seed`. Dilimin tanımı kural 10'un
   otoritesindedir (`.claude/rules/10-koordinatlar.md`); burada tekrar
   edilmiyor, `olcum.py` onu uyguluyor.
2. **İmmün tarama.** `stage6_immune.json` → `sarna_immune`, bulunan motifler ve
   **pozisyonları**. Adayı projenin kendi `screen_immune_motifs`'inden geçirip
   kaydı birebir yeniden üretmek gerekiyor.

İkinci kısıt bunu tahminden ayıran şey: 5' register'daki **tek nükleotidlik**
bir kaymaya duyarlı — ki CEBPA saRNA'sının iki yayımlı biçimi arasındaki fark
tam olarak bu.

**Kontrol:** yöntem, cevabın bilindiği iki koşuda (`VEGFA_HeLa`,
`VEGFA_K562`) config'in commit'li dizisini doğru şekilde seçiyor. Bu olmadan
aşağıdaki eşleşmeler anlamsız olurdu.

⚠️ `MYC_K562` ve `VEGFA_*` için immün kısıt **bilgi taşımıyor** çünkü kayıt
sıfır isabet; sıfır isabet pek çok dizide görülüyor. O koşular için kurtarma
yalnız seed'e dayanır, ve bu zayıf bir kısıttır.

## 1. CEBPA_HepG2 — ✅ KURTARILDI

Kayıt: `sarna_seed = GGTCATT`, immün `UUGU` **pozisyon 6**, `total_hits = 1`.

İki aday **iki kısıtı da** karşılıyor ve ikisi aynı molekülün iki biçimi:

| aday | kaynak | uzunluk | dizi |
|---|---|---|---|
| AW1 sense | CN108291228A SEQ ID NO:1, NO:46 | 19 | `CGGTCATTGTCACTGGTCA` |
| AW1 sense | CN108291228A SEQ ID NO:50 | 21 | `CGGTCATTGTCACTGGTCATT` |

Bu, **MTL-CEBPA** (MiNA Therapeutics) klinik adayının ailesindeki saRNA'dır.
Voutila ve ark. 2017 (Mol Ther 25(12):2705-2714, doi 10.1016/j.ymthe.2017.07.018)
birebir şöyle diyor: *"This non-immunostimulatory-modified AW1-51 saRNA was
named CEBPA-51."* Yani `CEBPA-51`, `AW1-51`'in 2'-O-metil modifiyeli hâli.

**Dışlanan:** `CEBPA-51`'in kendi sense ipliği (SEQ ID NO:110,
`GCGGTCATTGTCACTGGTCTT`). Fazladan bir 5' `G` taşıdığı için register bir
kayıyor ve **iki kısıtın ikisi de** onu reddediyor: seed `CGGTCAT` (≠ kayıt) ve
immün motif pozisyon **7** (≠ 6). İki bağımsız kısıt aynı yanıta işaret ediyor.

**Kalan belirsizlik — uzunluk.** 19-mer ile 21-mer eski koşunun kaydettiği
hiçbir şeyle ayırt edilemiyor: ilk 19 pozisyonu paylaşıyorlar ve tek motif
pozisyon 6'da. Yeniden koşmak için biri seçilmek zorunda ve seçim **beyan
edilmeli**, tahmin edilmemeli. Gerekçeli öneri **19-mer (SEQ ID NO:1/46)**:
*(a)* patent onu *"positive-sense strand ... 883rd beginning"* diye hedef
bölgeye (SEQ ID NO:77) demirliyor, yani genomla eşleşen çekirdek biçim o;
*(b)* 21-mer'in 3' `TT`'si sentetik bir çıkıntı ve genomla eşleşmiyor
(hedef bölgenin 901-902 pozisyonları `ag` okuyor); *(c)* config'in commit'li
VEGFA dizisi de çıkıntısız.

## 2. MYC_K562 — ❌ BULUNAMADI

Kayıt: `sarna_seed = AGCGACT`, immün **0 isabet**.

`US20130210146A1` Table 1'den **on bir** MYC saRNA'sı birebir okundu
(`dsMYC-961, -826, -747, -690, -681, -496, -442, -316, -310, -261, -199`; sense
ve antisense, SEQ ID NO:41-62). **Hiçbirinin** 2-8 pozisyonu `AGCGACT` değil, ve
en yakını bile (`GCGGTTT`, SEQ ID NO:57) yalnız `GCG` paylaşıyor.

Ek olarak: MYC promoter penceresinde (`chr8:127.734.382-127.735.682`, pinlenmiş
Ensembl 115, iki iplik) o seed'le başlayan **hiçbir 20-mer yok**. Yani dizi
promoter'dan türetilmiş bir hedef dizisi de değil.

Ulaşılamayan kaynaklar, açıkça kayda geçiyor: Mol Ther Nucleic Acids tam metni
(HTTP 403), PMC sayfaları (reCAPTCHA), Europe PMC araması (HTTP 403), ve
`US20130210146A1`'in son ~55k karakteri. KLF4/c-MYC tarama makalesinin Şekil 2
adayları okunamadı. **Sonuç: `MYC_K562`'nin girdisi bu oturumda kurtarılamadı.**

## 3. 🔴 BEKLENMEYEN BULGU — commit'li VEGFA dizisinin de provenansı yok

Bu, aranan şey değildi ama `B21`'den daha geniş bir mesele, o yüzden kendi
satırına taşındı (`B22`).

`config/config.yaml`'ın `sarna_sequence`'i `GCAACCATAGCCTCGGCCGC`. Ölçüldü:

* VEGFA lokusunda **yok** — TSS ±1 kb, ±5 kb ve ±20 kb pencerelerinde, **iki
  iplikte de** (pinlenmiş Ensembl 115, hg38). CEBPA-51'in hedefi TSS'ten
  +3 kb'de olduğu için pencere kasıtlı olarak genişletildi; yine yok.
* Web'de indekslenmiş **tek geçtiği yer bu projenin kendi README'si**
  (`github.com/korayseferoglu/orcSONAR`). Yayımlı bir çalışma, veritabanı kaydı
  ya da satıcı kataloğu yok.

Yani projenin **varsayılan test girdisi** belgelenmiş bir saRNA değil. Bu
`B12`'den çok daha geniş bir etki alanına sahip: her koşu, null kapısı ve Faz
A'nın değerlendirmesi o girdinin **aşağısında** duruyor.

## 4. Yan bulgu — CEBPA-51 promoter penceresinin DIŞINI hedefliyor

Voutila ve ark. 2017, Şekil 4 açıklaması: hedef bölge TSS'ten **≈ +3 kb
aşağıda**, ve hotspot'lar *"within the coding region of CEBPA"*, antisense
ncRNA `AW665812` ile örtüşüyor. Boru hattının stage 1'i ise TSS'e göre
−1000/+200 bir promoter penceresi kuruyor.

Yani gerçek, klinik bir saRNA'nın hedefi bu boru hattının promoter penceresine
**düşmüyor**. Pencere genişliğinin bir varsayım olduğu ve gerçek saRNA'ların
onun dışını hedefleyebildiği kayda değer; kendi satırını hak ediyor ama bu
oturumda yalnız kaydedildi (değişmez 8).

## Kaynaklar

- CN108291228A, *C/EBP α saRNA compositions and methods of use* (MiNA
  Therapeutics) — dizi listesi SEQ ID NO:1-129 birebir okundu:
  https://patents.google.com/patent/CN108291228A/en
- Voutila ve ark., *Development and Mechanism of Small Activating RNA Targeting
  CEBPA*, Mol Ther 2017;25(12):2705-2714:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5768526/
- US20130210146A1, *Methods and Compositions for Generation of Induced
  Pluripotent Stem Cells By RNAA* — Table 1, MYC saRNA'ları:
  https://patents.google.com/patent/US20130210146A1/en
- UCSC/Ensembl: genomik diziler pinlenmiş arşiv host'undan
  (`sep2025.rest.ensembl.org`, sürüm 115).

⚠️ Erişilemeyenler ve nasıl başarısız oldukları §2'de listelidir. Hiçbir dizi
bellekten yazılmadı; her biri getirilen metinden alıntıdır ve `olcum.py`
içinde kaynağıyla birlikte duruyor.
