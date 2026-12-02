"""Tezgâh hesapları: her gün yapılan, her gün yanlış yapılan aritmetik.

Bir klonlama deneyinin başarısızlığı çoğu zaman tasarımdan değil, bir
çarpma hatasından gelir: yanlış seyreltilmiş antibiyotik, pmol yerine
ng konmuş insert, rotor yarıçapı bilinmeden rpm yazılmış bir santrifüj
adımı. Bu modül o aritmetiği yapar ve **formülü de yazar**, çünkü
sonucu gösterip formülü saklamak, hatayı bulunamaz hale getirir.

Ligasyon oranı, sindirim kurulumu ve koloni PCR ürün boyu burada
DEĞİL, `core/protocol.py` içindedir; burası onların kapsamadığı
günlük hesaplar.

**Sabitler ve kaynakları.** Hesaplar birkaç yerleşik sabite dayanır ve
bunların hepsi yaklaşıktır:

* `BP_MW` (617,96 g/mol/bp) çift zincirli DNA'da baz çifti başına
  ortalama kütledir. Diziye göre değişir (GC ağırlıklı bir bölge daha
  ağırdır) ve uç kimyası ile tuz formunu hesaba katmaz. Kısa
  oligolarda bu yaklaşım yetersiz kalır - oligo için üreticinin
  verdiği kesin kütleyi kullanın.
* `A260_*` katsayıları 1 cm ışık yolunda, 1 A260 biriminin kaç µg/mL
  ettiğini söyleyen yerleşik dönüşüm katsayılarıdır.
* `RCF_K` (1,118 × 10⁻⁵) rpm'i g kuvvetine çeviren geometrik sabittir
  ve yarıçap santimetre cinsindendir.

**Polimeraza bağlı değerler sabit değildir.** Bağlanma sıcaklığı ve
uzatma hızı kullandığınız enzime göre belirgin biçimde değişir; bu
yüzden ikisi de parametredir ve varsayılanları çıktıda "hangi
varsayımla hesaplandı" diye yazılır. Üreticinin kendi tablosu her
zaman buradaki genel kurallardan üstündür.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

#: Çift zincirli DNA'da baz çifti başına ortalama molekül kütlesi.
BP_MW = 617.96

#: 1 cm ışık yolunda 1 A260 biriminin karşılığı (µg/mL).
A260_DSDNA = 50.0
A260_SSDNA = 33.0
A260_RNA = 40.0

#: rpm -> RCF dönüşümünün geometrik sabiti (yarıçap cm cinsinden).
RCF_K = 1.118e-5

#: Polimeraza göre uzatma hızı (saniye / kb) ve bağlanma kuralı.
#: Değerler üreticilerin yaygın önerilerinin aralığıdır; kesin değer
#: kullandığınız enzimin kendi talimatındadır.
POLYMERASES: dict[str, dict[str, Any]] = {
    "Taq": {"sn_kb": 60.0, "anneal_offset": -5.0,
            "not": ("Klasik kural: en düşük primer Tm'sinin 5 °C "
                    "altında bağlanma, kilobaz başına 1 dakika "
                    "uzatma.")},
    "Yüksek sadakatli (Phusion tipi)": {
        "sn_kb": 20.0, "anneal_offset": 3.0,
        "not": ("Bu enzimler kendi Tm hesaplarını kullanır ve "
                "bağlanma sıcaklığı genellikle primer Tm'sinin "
                "ÜSTÜNDEDİR - Taq kuralını uygulamak burada düşük "
                "özgüllüğe yol açar. Üreticinin kendi hesaplayıcısını "
                "kullanın.")},
    "Yüksek sadakatli (Q5 tipi)": {
        "sn_kb": 30.0, "anneal_offset": 0.0,
        "not": ("Üretici kendi Tm hesaplayıcısını kullanmanızı "
                "ister; buradaki sayı yalnızca kaba bir başlangıçtır.")},
}


def _say(x: float) -> str:
    """Sayıyı anlamlı basamağını kaybetmeden yaz.

    `:.3g` ile biçimlendirmek burada yanlış: 499,5 mL seyreltici
    "500" diye görünür ve kullanıcı stok hacmini son hacme
    tamamlamak yerine 500 mL'nin üstüne ekler. Hacim hesabında
    yuvarlama, hesabın kendisini bozar.

    Kural: tam sayıysa ondalık yazma; küçük sayıda daha çok basamak
    göster; büyük sayıda üç ondalık yeter.
    """
    if x == int(x):
        return f"{int(x):,}".replace(",", " ")
    if abs(x) < 0.001:
        return f"{x:.2e}"
    if abs(x) < 1:
        return f"{x:.4g}"
    return f"{x:,.3f}".rstrip("0").rstrip(".").replace(",", " ")


@dataclass
class Hesap:
    """Bir hesabın sonucu, formülü ve uyarıları.

    `formul` alanı zorunlu: sonucu gösterip formülü saklamak, yanlış
    bir sayıyı bulunamaz hale getirir. Kullanıcı formülü görüp kendi
    kafasındakiyle karşılaştırabilmeli.
    """

    baslik: str
    sonuc: str
    formul: str
    satirlar: list[tuple[str, str]] = field(default_factory=list)
    notlar: list[str] = field(default_factory=list)
    #: Ham sayılar, biçimlendirilmemiş. `sonuc` ve `satirlar`
    #: gösterim içindir ve yuvarlanmıştır; onları ayrıştırıp sayı
    #: elde etmeye çalışmak kırılgan olur. Başka bir hesap ya da bir
    #: test bu sözlükten okur.
    deger: dict[str, float] = field(default_factory=dict)


# ---------------------------------------------------------------------------
# Seyreltme ve çözelti
# ---------------------------------------------------------------------------


def dilution(stok: float, hedef: float, son_hacim: float,
             birim: str = "mg/mL", hacim_birimi: str = "mL") -> Hesap:
    """C1·V1 = C2·V2: stoktan ne kadar alınacak.

    Laboratuvarda en sık yapılan hesap ve en sık yapılan hata: alınan
    hacmi SON hacme tamamlamak yerine üstüne eklemek. Çıktı bu yüzden
    hem stok hacmini hem seyreltici hacmini ayrı ayrı yazar.
    """
    if stok <= 0 or hedef <= 0 or son_hacim <= 0:
        return Hesap("Seyreltme", "—", "Değerler sıfırdan büyük olmalı.")
    if hedef > stok:
        return Hesap(
            "Seyreltme", "Olanaksız",
            f"Hedef derişim ({hedef:g} {birim}) stoktan "
            f"({stok:g} {birim}) yüksek olamaz.",
            notlar=["Daha derişik bir stok hazırlamanız gerekiyor."])
    v1 = hedef * son_hacim / stok
    seyreltici = son_hacim - v1
    return Hesap(
        baslik="Seyreltme (C₁V₁ = C₂V₂)",
        sonuc=f"{_say(v1)} {hacim_birimi} stok + "
              f"{_say(seyreltici)} {hacim_birimi} seyreltici",
        formul=(f"V₁ = C₂·V₂ / C₁ = {hedef:g} × {son_hacim:g} / "
                f"{stok:g} = {_say(v1)} {hacim_birimi}"),
        deger={"stok_hacim": v1, "seyreltici": seyreltici,
               "son_hacim": son_hacim, "kat": stok / hedef},
        satirlar=[("Stoktan alınacak", f"{_say(v1)} {hacim_birimi}"),
                  ("Eklenecek seyreltici", f"{_say(seyreltici)} "
                                           f"{hacim_birimi}"),
                  ("Son hacim", f"{son_hacim:g} {hacim_birimi}"),
                  ("Son derişim", f"{hedef:g} {birim}")],
        notlar=["Stok hacmini son hacme TAMAMLAYIN, üstüne eklemeyin: "
                "aradaki fark seyreltme oranını değiştirir.",
                f"Seyreltme katı: {stok / hedef:.1f}×"])


def percent_solution(yuzde: float, hacim_ml: float,
                     tur: str = "w/v") -> Hesap:
    """Yüzdelik çözelti: agaroz jel, akrilamid, süt tozu bloklama.

    w/v için %1 = 1 g / 100 mL olarak tanımlıdır.
    """
    if yuzde <= 0 or hacim_ml <= 0:
        return Hesap("Yüzdelik çözelti", "—",
                     "Değerler sıfırdan büyük olmalı.")
    g = yuzde * hacim_ml / 100.0
    birim = "g" if tur == "w/v" else "mL"
    return Hesap(
        baslik=f"%{yuzde:g} ({tur}) çözelti",
        sonuc=f"{g:.3g} {birim} / {hacim_ml:g} mL",
        formul=f"{yuzde:g} × {hacim_ml:g} / 100 = {g:.3g} {birim}",
        deger={"miktar": g, "hacim_ml": hacim_ml},
        satirlar=[("Tartılacak / ölçülecek", f"{g:.3g} {birim}"),
                  ("Tamamlanacak hacim", f"{hacim_ml:g} mL")],
        notlar=["w/v tanımı: %1 = 1 g çözünen / 100 mL çözelti.",
                "Agaroz jelde çözeltiyi tamponla hazırlayın, suyla "
                "değil: su ile dökülen jelde iyon yoktur ve DNA "
                "yürümez."])


# ---------------------------------------------------------------------------
# Nükleik asit miktarı
# ---------------------------------------------------------------------------


def a260_concentration(a260: float, seyreltme: float = 1.0,
                       tur: str = "dsDNA") -> Hesap:
    """A260 okumasından derişim.

    Spektrofotometre zaten ng/µL gösterir; bu hesap okumayı kendiniz
    denetlemek ve seyreltme katını doğru uyguladığınızdan emin olmak
    içindir.
    """
    katsayi = {"dsDNA": A260_DSDNA, "ssDNA / oligo": A260_SSDNA,
               "RNA": A260_RNA}.get(tur, A260_DSDNA)
    if a260 <= 0 or seyreltme <= 0:
        return Hesap("A260 derişimi", "—",
                     "Değerler sıfırdan büyük olmalı.")
    ng_ul = a260 * katsayi * seyreltme
    notlar = [f"Katsayı {katsayi:g} µg/mL: 1 cm ışık yolunda 1 A260 "
              f"biriminin {tur} karşılığı.",
              "A260 okuması 0,1-1,0 aralığında güvenilirdir. Bu "
              "aralığın dışındaysa örneği seyreltip tekrar okuyun; "
              "aralık dışı okumayı seyreltme katıyla çarpmak hatayı "
              "da çarpar."]
    return Hesap(
        baslik="A260'tan derişim",
        sonuc=f"{ng_ul:.1f} ng/µL",
        formul=(f"{a260:g} × {katsayi:g} × {seyreltme:g} = "
                f"{ng_ul:.1f} ng/µL"),
        deger={"ng_ul": ng_ul, "katsayi": katsayi},
        satirlar=[("Derişim", f"{ng_ul:.1f} ng/µL"),
                  ("1 mL'deki miktar", f"{ng_ul:.1f} µg")],
        notlar=notlar)


def purity_ratios(a260: float, a280: float, a230: float = 0.0) -> Hesap:
    """A260/A280 ve A260/A230 oranları ve ne anlama geldikleri.

    Oranları hesaplamak kolay; **ne anlama geldiğini söylemek**
    asıl iştir. Düşük bir A260/A230, downstream enzim
    reaksiyonlarının sebebi anlaşılamayan başarısızlığının en sık
    sebeplerindendir ve spektrofotometrenin kendisi bunu söylemez.
    """
    if a260 <= 0 or a280 <= 0:
        return Hesap("Saflık oranları", "—",
                     "A260 ve A280 sıfırdan büyük olmalı.")
    r280 = a260 / a280
    satirlar = [("A260/A280", f"{r280:.2f}")]
    notlar = []
    if r280 < 1.7:
        notlar.append(f"**A260/A280 = {r280:.2f} düşük.** Protein ya da "
                      "fenol bulaşmasına işaret eder. Saflaştırmayı "
                      "tekrarlayın; proteaz ya da ek yıkama gerekebilir.")
    elif r280 > 2.1:
        notlar.append(f"**A260/A280 = {r280:.2f} yüksek.** RNA bulaşması "
                      "olabilir; RNaz işlemini kontrol edin.")
    else:
        notlar.append(f"A260/A280 = {r280:.2f}: saf DNA için beklenen "
                      "aralıkta (yaklaşık 1,8).")

    if a230 > 0:
        r230 = a260 / a230
        satirlar.append(("A260/A230", f"{r230:.2f}"))
        if r230 < 1.8:
            notlar.append(
                f"**A260/A230 = {r230:.2f} düşük.** Guanidin tuzu, "
                "EDTA, karbonhidrat ya da fenol kalıntısı anlamına "
                "gelir. Spektrofotometre derişimi yine de doğru "
                "gösterir, ama bu örnek ligasyonda, kesimde ve "
                "dizilemede sebebi anlaşılamayan başarısızlık "
                "üretir - saflaştırma kolonundan tekrar geçirin ya "
                "da etanolle çöktürüp yıkayın.")
        else:
            notlar.append(f"A260/A230 = {r230:.2f}: tuz ve organik "
                          "kalıntı açısından temiz görünüyor.")
    else:
        notlar.append("A230 girilmedi. A260/A280 tek başına yeterli "
                      "değildir: tuz ve guanidin kalıntısını yalnızca "
                      "A260/A230 gösterir.")

    return Hesap(
        baslik="Saflık oranları",
        sonuc=f"A260/A280 = {r280:.2f}"
              + (f" · A260/A230 = {a260 / a230:.2f}" if a230 > 0 else ""),
        formul=f"{a260:g} / {a280:g} = {r280:.2f}"
               + (f"  ·  {a260:g} / {a230:g} = {a260 / a230:.2f}"
                  if a230 > 0 else ""),
        satirlar=satirlar, notlar=notlar,
        deger={"a260_a280": r280,
               **({"a260_a230": a260 / a230} if a230 > 0 else {})})


def ng_to_pmol(ng: float, bp: int) -> Hesap:
    """ng ↔ pmol: ligasyon ve montajın gerçek birimi.

    Montaj yöntemleri (Gibson, Golden Gate) parça sayısını MOLAR
    oranla ister. Eşit kütle koymak, kısa parçayı molce kat kat fazla
    koymak demektir ve montajın sessiz hatasıdır.
    """
    if ng <= 0 or bp <= 0:
        return Hesap("ng ↔ pmol", "—", "Değerler sıfırdan büyük olmalı.")
    mw = bp * BP_MW                     # g/mol
    pmol = (ng * 1e-9) / mw * 1e12
    ng_per_pmol = ng / pmol
    return Hesap(
        baslik="ng ↔ pmol dönüşümü",
        sonuc=f"{ng:g} ng / {bp} bp = {pmol:.3g} pmol",
        formul=(f"pmol = ng / ({bp} bp × {BP_MW:g} g/mol/bp) × 10⁶ "
                f"= {pmol:.3g} pmol"),
        deger={"pmol": pmol, "mw": mw, "ng_per_pmol": ng_per_pmol},
        satirlar=[("Molekül kütlesi", f"{mw / 1000:.1f} kg/mol"),
                  ("pmol", f"{pmol:.3g}"),
                  ("1 pmol kaç ng", f"{ng_per_pmol:.1f} ng")],
        notlar=[f"{BP_MW:g} g/mol/bp **ortalama** bir değerdir; diziye "
                f"göre değişir ve uç kimyasını hesaba katmaz.",
                "Kısa oligolarda bu yaklaşım yetersizdir - sentez "
                "firmasının verdiği kesin kütleyi kullanın."])


# ---------------------------------------------------------------------------
# Santrifüj
# ---------------------------------------------------------------------------


def rpm_rcf(deger: float, yaricap_cm: float, yon: str = "rpm->rcf") -> Hesap:
    """rpm ↔ RCF (g kuvveti) dönüşümü.

    Protokoller g cinsinden yazılır, santrifüjlerin çoğu rpm ister ve
    dönüşüm **rotorun yarıçapına bağlıdır**. Aynı rpm, farklı rotorda
    farklı g demektir; yarıçapı bilmeden rpm yazmak protokolü
    tekrarlanamaz kılar.
    """
    if deger <= 0 or yaricap_cm <= 0:
        return Hesap("rpm ↔ RCF", "—", "Değerler sıfırdan büyük olmalı.")
    if yon == "rpm->rcf":
        rcf = RCF_K * yaricap_cm * deger ** 2
        sonuc = f"{rcf:,.0f} × g"
        formul = (f"RCF = 1,118×10⁻⁵ × {yaricap_cm:g} cm × "
                  f"({deger:,.0f} rpm)² = {rcf:,.0f} g")
        ham = {"rcf": rcf, "rpm": deger, "yaricap": yaricap_cm}
        satirlar = [("Girilen", f"{deger:,.0f} rpm"),
                    ("Rotor yarıçapı", f"{yaricap_cm:g} cm"),
                    ("Sonuç", f"{rcf:,.0f} × g")]
    else:
        rpm = (deger / (RCF_K * yaricap_cm)) ** 0.5
        sonuc = f"{rpm:,.0f} rpm"
        formul = (f"rpm = √({deger:,.0f} / (1,118×10⁻⁵ × "
                  f"{yaricap_cm:g})) = {rpm:,.0f} rpm")
        ham = {"rcf": deger, "rpm": rpm, "yaricap": yaricap_cm}
        satirlar = [("Girilen", f"{deger:,.0f} × g"),
                    ("Rotor yarıçapı", f"{yaricap_cm:g} cm"),
                    ("Sonuç", f"{rpm:,.0f} rpm")]
    return Hesap(
        baslik="rpm ↔ RCF", sonuc=sonuc, formul=formul,
        satirlar=satirlar, deger=ham,
        notlar=["Yarıçap, rotorun merkezinden tüpün DİBİNE olan "
                "uzaklıktır (azami yarıçap); rotorun kendi "
                "kılavuzunda yazar.",
                "Protokolünüzü **g cinsinden** yazın. rpm yazmak, "
                "başka bir rotorda aynı deneyin tekrarlanmasını "
                "engeller."])


# ---------------------------------------------------------------------------
# PCR
# ---------------------------------------------------------------------------


def master_mix(n_reaksiyon: int, reaksiyon_ul: float = 25.0,
               fazla_yuzde: float = 10.0,
               bilesenler: list[tuple[str, float]] | None = None) -> Hesap:
    """N reaksiyonluk ana karışım, pipetleme payıyla.

    Tam N reaksiyonluk karışım hazırlamak her zaman eksik gelir:
    pipet ucu ve tüp duvarı bir miktar alıkoyar. Fazla pay bu yüzden
    vardır ve atlanması, son kuyuya karışım yetişmemesi demektir.
    """
    if n_reaksiyon <= 0 or reaksiyon_ul <= 0:
        return Hesap("Ana karışım", "—", "Değerler sıfırdan büyük olmalı.")
    kat = n_reaksiyon * (1 + fazla_yuzde / 100.0)
    bilesenler = bilesenler or [
        ("5× tampon", reaksiyon_ul * 0.20),
        ("dNTP karışımı (10 mM)", reaksiyon_ul * 0.02),
        ("İleri primer (10 µM)", reaksiyon_ul * 0.05),
        ("Geri primer (10 µM)", reaksiyon_ul * 0.05),
        ("Polimeraz", reaksiyon_ul * 0.01),
    ]
    satirlar = []
    toplam = 0.0
    for ad, tek_ul in bilesenler:
        toplam += tek_ul
        satirlar.append((f"{ad} ({tek_ul:.2f} µL/rxn)",
                         f"{tek_ul * kat:.1f} µL"))
    su = reaksiyon_ul - toplam
    satirlar.append((f"Nükleazsız su ({su:.2f} µL/rxn)",
                     f"{su * kat:.1f} µL"))
    satirlar.append(("Ana karışım toplamı",
                     f"{reaksiyon_ul * kat:.1f} µL"))
    return Hesap(
        baslik=f"{n_reaksiyon} reaksiyonluk ana karışım",
        sonuc=f"{reaksiyon_ul * kat:.1f} µL "
              f"(%{fazla_yuzde:g} fazla payıyla)",
        formul=(f"{n_reaksiyon} × (1 + {fazla_yuzde:g}/100) = "
                f"{kat:.1f} reaksiyonluk hacim"),
        satirlar=satirlar,
        deger={"toplam_ul": reaksiyon_ul * kat, "kat": kat,
               "su_ul": su},
        notlar=["Kalıp DNA'sı ana karışıma GİRMEZ: her tüpe ayrı "
                "eklenir, yoksa kalıpsız negatif kontrol kuramazsınız.",
                "Negatif kontrol (kalıp yerine su) her PCR'da "
                "bulunmalıdır. Bulaşmayı yalnızca o yakalar.",
                "Bileşen derişimleri kitinize göre değişir; bunlar "
                "yaygın oranlardır."])


def pcr_program(amplikon_bp: int, tm_ileri: float, tm_geri: float,
                polimeraz: str = "Taq", dongu: int = 30) -> Hesap:
    """Bağlanma sıcaklığı ve uzatma süresi.

    İkisi de **polimeraza bağlıdır** ve bu modül bunu varsaymaz:
    kural seçilen enzimden gelir ve hangi varsayımla hesaplandığı
    çıktıda yazar.
    """
    p = POLYMERASES.get(polimeraz)
    if p is None or amplikon_bp <= 0 or tm_ileri <= 0 or tm_geri <= 0:
        return Hesap("PCR programı", "—", "Değerleri kontrol edin.")
    dusuk = min(tm_ileri, tm_geri)
    anneal = dusuk + p["anneal_offset"]
    uzatma_sn = amplikon_bp / 1000.0 * p["sn_kb"]
    fark = abs(tm_ileri - tm_geri)
    notlar = [p["not"],
              f"Uzatma {p['sn_kb']:g} sn/kb varsayımıyla hesaplandı.",
              "Bu bir başlangıç programıdır; özgül olmayan ürün "
              "çıkarsa bağlanma sıcaklığını 2 °C'lik basamaklarla "
              "yükseltin ya da gradyan PCR kurun."]
    if fark > 5:
        notlar.insert(0, (
            f"**İki primerin Tm'si {fark:.1f} °C farklı.** 5 °C'den "
            f"büyük fark tek bir bağlanma sıcaklığında ikisinin de iyi "
            f"çalışmasını engeller: düşük Tm'li primer özgül olmayan "
            f"ürün verir, yüksek olan hiç bağlanmaz. Primerleri "
            f"yeniden tasarlamak, programı ayarlamaktan iyidir."))
    dk, sn = divmod(int(round(uzatma_sn)), 60)
    return Hesap(
        baslik="PCR programı (başlangıç)",
        sonuc=f"Bağlanma {anneal:.1f} °C · uzatma "
              + (f"{dk} dk {sn} sn" if dk else f"{sn} sn"),
        formul=(f"bağlanma = min({tm_ileri:g}; {tm_geri:g}) "
                f"{p['anneal_offset']:+g} = {anneal:.1f} °C   ·   "
                f"uzatma = {amplikon_bp} bp / 1000 × {p['sn_kb']:g} sn "
                f"= {uzatma_sn:.0f} sn"),
        satirlar=[("Başlangıç denatürasyonu", "üreticinin verdiği süre"),
                  ("Denatürasyon", "10-30 sn (enzime göre)"),
                  ("Bağlanma", f"{anneal:.1f} °C, 15-30 sn"),
                  ("Uzatma", f"{uzatma_sn:.0f} sn"),
                  ("Döngü sayısı", f"{dongu}"),
                  ("Son uzatma", "5 dk")],
        deger={"anneal": anneal, "uzatma_sn": uzatma_sn,
               "tm_farki": fark},
        notlar=notlar)


# ---------------------------------------------------------------------------
# Dönüşüm ve ekim
# ---------------------------------------------------------------------------


def transformation_efficiency(koloni: int, dna_ng: float,
                              ekilen_ul: float, toplam_ul: float) -> Hesap:
    """Dönüşüm verimi (CFU/µg).

    Verim, yetkin hücrenizin iyi olup olmadığını söyleyen tek sayıdır.
    Klonlama tutmadığında ilk bakılacak yer burasıdır: verim düşükse
    sorun ligasyonda değil hücrededir.
    """
    if koloni < 0 or dna_ng <= 0 or ekilen_ul <= 0 or toplam_ul <= 0:
        return Hesap("Dönüşüm verimi", "—", "Değerleri kontrol edin.")
    oran = toplam_ul / ekilen_ul
    toplam_koloni = koloni * oran
    cfu_ug = toplam_koloni / (dna_ng / 1000.0)
    notlar = ["Verim, kullanılan DNA'nın **süpersarmal ve saf** "
              "olduğu varsayımıyla anlamlıdır; ligasyon karışımıyla "
              "ölçülen verim her zaman düşüktür ve bu beklenen bir "
              "şeydir.",
              "Yetkin hücre verimini kontrol plazmitiyle ölçün, "
              "ligasyonla değil."]
    if cfu_ug < 1e5:
        notlar.insert(0, (
            f"**{cfu_ug:.1e} CFU/µg düşük.** Kimyasal yetkin hücreler "
            f"için 10⁶-10⁸ aralığı alışıldıktır. Hücreleri buzda "
            f"tutup tutmadığınızı, ısı şoku süresini ve dinlendirme "
            f"adımını gözden geçirin."))
    return Hesap(
        baslik="Dönüşüm verimi",
        sonuc=f"{cfu_ug:.2e} CFU/µg",
        formul=(f"({koloni} koloni × {toplam_ul:g}/{ekilen_ul:g}) / "
                f"({dna_ng:g} ng / 1000) = {cfu_ug:.2e} CFU/µg"),
        deger={"cfu_ug": cfu_ug, "toplam_koloni": toplam_koloni,
               "oran": oran},
        satirlar=[("Plaktaki koloni", f"{koloni}"),
                  ("Ekim oranı", f"{oran:.1f}×"),
                  ("Toplam dönüşen", f"{toplam_koloni:.0f} CFU"),
                  ("Verim", f"{cfu_ug:.2e} CFU/µg")],
        notlar=notlar)


def plating_plan(cfu_ml: float, hedef_koloni: int = 100,
                 ekilen_ul: float = 100.0) -> Hesap:
    """Hedef koloni sayısı için kaç kat seyreltme gerekiyor.

    Sayılabilir plak 30-300 koloni arasıdır: altında istatistik
    güvenilmez, üstünde koloniler birleşir ve sayım düşük çıkar.
    """
    if cfu_ml <= 0 or hedef_koloni <= 0 or ekilen_ul <= 0:
        return Hesap("Ekim planı", "—", "Değerleri kontrol edin.")
    # Ekilen hacimdeki hedef CFU -> gereken derişim -> seyreltme katı
    gereken_cfu_ml = hedef_koloni / (ekilen_ul / 1000.0)
    kat = cfu_ml / gereken_cfu_ml
    import math
    # Yukarı yuvarlamak (ceil) YANLIŞ: 2,5×10⁶ katlık bir seyreltme
    # için 10⁻⁷ önerirdi ve o plakta 25 koloni çıkar - sayılabilir
    # aralığın (30-300) altında. En yakın basamağa yuvarlamak 10⁻⁶
    # verir ve orada 250 koloni olur, yani tam aralıkta.
    basamak = max(0, round(math.log10(kat))) if kat > 1 else 0
    beklenen = cfu_ml / (10 ** basamak) * (ekilen_ul / 1000.0)
    satirlar = [("Tahmini derişim", f"{cfu_ml:.2e} CFU/mL"),
                ("Ekilecek hacim", f"{ekilen_ul:g} µL"),
                ("Gereken seyreltme", f"{kat:.2e}×"),
                ("Önerilen basamak", f"10⁻{basamak}"),
                ("Bu basamakta beklenen koloni",
                 f"{beklenen:.0f}"
                 + ("" if 30 <= beklenen <= 300
                    else "  (sayılabilir aralık dışında!)"))]
    return Hesap(
        baslik="Ekim ve seyreltme planı",
        sonuc=f"{basamak} basamak 10'luk seri seyreltme "
              f"(10⁻{basamak})",
        formul=(f"gereken derişim = {hedef_koloni} / "
                f"({ekilen_ul:g}/1000) = {gereken_cfu_ml:.2e} CFU/mL; "
                f"seyreltme = {cfu_ml:.2e} / {gereken_cfu_ml:.2e} = "
                f"{kat:.2e}×"),
        satirlar=satirlar,
        deger={"basamak": float(basamak), "kat": kat,
               "beklenen_koloni": beklenen},
        notlar=["**Yan yana üç basamak ekin.** Derişim tahmini "
                "tutmazsa tek basamak ya boş ya sayılamaz çıkar; üç "
                "basamaktan biri mutlaka sayılabilir olur.",
                "Sayılabilir aralık 30-300 kolonidir. 300'ün üstünde "
                "koloniler birbirini baskılar ve sayım GERÇEĞİNDEN "
                "DÜŞÜK çıkar - bu, yoğun plakta en sık yapılan "
                "hatadır.",
                "Her seyreltme basamağında ucu değiştirin ve iyice "
                "karıştırın; taşınan hücre bir sonraki basamağı "
                "bozar."])
