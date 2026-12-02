"""core/labcalc.py: tezgâh hesapları.

Bu modülün riski ötekilerden farklı. Metin değil **sayı** üretiyor ve
yanlış bir sayı, yanlış bir cümleden daha sessizdir: kullanıcı onu
sorgulamaz, uygular. Buradaki sınavlar bu yüzden çoğunlukla elle
hesaplanabilir değerlerle kurulu - test, modülün kendi formülünü
tekrar etmek yerine bağımsız bir aritmetikle karşılaştırıyor.

İki sınav özellikle, bu modülde bulunmuş gerçek hataları koruyor:

* `test_seyreltici_hacmi_yuvarlanmiyor` — `:.3g` biçimi 499,5 mL'yi
  "500" diye gösteriyordu. Kullanıcı stok hacmini son hacme
  tamamlamak yerine 500 mL'nin üstüne ekler ve seyreltme bozulur.
* `test_ekim_plani_sayilabilir_araliga_dusuyor` — basamak sayısı
  yukarı yuvarlanıyordu (ceil) ve 2,5×10⁶ katlık seyreltme için
  10⁻⁷ öneriyordu; o plakta 25 koloni çıkar, yani sayılabilir
  aralığın altında.
"""

from __future__ import annotations

import math

import pytest

from core import labcalc as lc


# ---------------------------------------------------------------------------
# Seyreltme ve çözelti
# ---------------------------------------------------------------------------


def test_seyreltme_c1v1_c2v2():
    h = lc.dilution(50.0, 0.05, 500.0)
    # 0,05 × 500 / 50 = 0,5 mL
    assert "0.5" in h.sonuc
    assert "499.5" in h.sonuc, "seyreltici hacmi yanlış ya da yuvarlanmış"
    assert "C₁V₁" in h.baslik or "C₁" in h.formul


def test_seyreltici_hacmi_yuvarlanmiyor():
    """499,5 mL "500" diye gösterilmemeli.

    Gösterilirse kullanıcı stok hacmini son hacme TAMAMLAMAK yerine
    500 mL'nin üstüne ekler; seyreltme oranı bozulur ve bunu fark
    etmenin bir yolu yoktur. Hacim hesabında yuvarlama, hesabın
    kendisini bozar.
    """
    h = lc.dilution(1000.0, 1.0, 500.0)      # V1 = 0,5 mL
    satir = dict(h.satirlar)
    assert satir["Eklenecek seyreltici"].startswith("499.5")


def test_hedef_stoktan_yuksekse_reddediliyor():
    h = lc.dilution(1.0, 10.0, 100.0)
    assert "Olanaksız" in h.sonuc


def test_yuzdelik_cozelti():
    h = lc.percent_solution(1.0, 100.0)      # %1, 100 mL -> 1 g
    assert "1 g" in h.sonuc
    h2 = lc.percent_solution(0.8, 50.0)      # 0,4 g
    assert "0.4" in h2.sonuc


# ---------------------------------------------------------------------------
# Nükleik asit
# ---------------------------------------------------------------------------


def test_a260_derisimi():
    """A260 1,0 × 50 µg/mL = 50 ng/µL (dsDNA, seyreltmesiz)."""
    h = lc.a260_concentration(1.0, 1.0, "dsDNA")
    assert "50.0 ng/µL" in h.sonuc
    # RNA katsayısı farklı olmalı.
    r = lc.a260_concentration(1.0, 1.0, "RNA")
    assert "40.0" in r.sonuc


def test_a260_seyreltme_kati_uygulaniyor():
    h = lc.a260_concentration(0.5, 100.0, "dsDNA")
    assert "2500" in h.sonuc.replace(".0", "")


@pytest.mark.parametrize("r280,beklenen", [
    (1.5, "düşük"), (1.8, "beklenen aralıkta"), (2.4, "yüksek")])
def test_a260_a280_yorumlaniyor(r280, beklenen):
    """Oranı hesaplamak kolay; ne anlama geldiğini söylemek asıl iş."""
    h = lc.purity_ratios(r280, 1.0)
    assert any(beklenen in n for n in h.notlar), h.notlar


def test_dusuk_a260_a230_uyariyor():
    """Düşük A260/A230, sebebi anlaşılamayan başarısızlığın kaynağı.

    Spektrofotometre derişimi doğru gösterir ama örnek ligasyonda ve
    dizilemede tutmaz. Uyarı silinirse bu sınav düşer.
    """
    h = lc.purity_ratios(1.0, 0.55, 1.0)     # A260/A230 = 1,0
    metin = " ".join(h.notlar)
    assert "A260/A230" in metin
    assert "tuz" in metin.lower() or "guanidin" in metin.lower()


def test_a230_girilmezse_soyleniyor():
    """Eksik ölçümü sessizce geçmek, temiz sanılmasına yol açar."""
    h = lc.purity_ratios(1.0, 0.55)
    assert any("A230 girilmedi" in n for n in h.notlar)


def test_ng_pmol_donusumu():
    """Bağımsız hesap: 1 µg / (1000 bp × 617,96) × 10¹² pmol."""
    ng, bp = 1000.0, 1000
    beklenen = (ng * 1e-9) / (bp * lc.BP_MW) * 1e12
    h = lc.ng_to_pmol(ng, bp)
    # Ham sayıdan okunur: `satirlar` gösterim içindir ve yuvarlanmıştır,
    # onu ayrıştırıp sayı elde etmeye çalışmak kırılgan olur.
    assert h.deger["pmol"] == pytest.approx(beklenen, rel=1e-9)
    # Yaklaşık değer uyarısı durmalı.
    assert any("ortalama" in n for n in h.notlar)


def test_ng_pmol_uzunlukla_ters_orantili():
    """Aynı kütle, iki kat uzun parçada yarı pmol eder."""
    a = lc.ng_to_pmol(100.0, 1000)
    b = lc.ng_to_pmol(100.0, 2000)
    assert a.deger["pmol"] == pytest.approx(2 * b.deger["pmol"], rel=1e-9)


# ---------------------------------------------------------------------------
# Santrifüj
# ---------------------------------------------------------------------------


def test_rpm_rcf_donusumu():
    """Bağımsız hesap: RCF = 1,118e-5 × r × rpm²."""
    rpm, r = 10000.0, 10.0
    beklenen = lc.RCF_K * r * rpm ** 2
    h = lc.rpm_rcf(rpm, r, "rpm->rcf")
    assert f"{beklenen:,.0f}" in h.sonuc


def test_rcf_rpm_tersine_donusum_tutarli():
    """İleri ve geri dönüşüm birbirini vermeli."""
    rpm, r = 12000.0, 7.5
    g = lc.RCF_K * r * rpm ** 2
    geri = lc.rpm_rcf(g, r, "rcf->rpm")
    assert f"{rpm:,.0f}" in geri.sonuc


def test_yaricapin_onemi_yaziliyor():
    """Aynı rpm, farklı rotorda farklı g demektir."""
    h = lc.rpm_rcf(10000.0, 10.0)
    metin = " ".join(h.notlar)
    assert "yarıçap" in metin.lower()
    assert "g cinsinden" in metin


# ---------------------------------------------------------------------------
# PCR
# ---------------------------------------------------------------------------


def test_ana_karisim_fazla_payi_ekliyor():
    """Tam N reaksiyonluk karışım her zaman eksik gelir."""
    h = lc.master_mix(10, 25.0, 10.0)
    # 10 × 1,1 × 25 = 275 µL
    assert "275" in h.sonuc


def test_ana_karisimda_kalip_yok():
    """Kalıp ana karışıma girerse negatif kontrol kurulamaz."""
    h = lc.master_mix(8)
    adlar = " ".join(a for a, _ in h.satirlar).lower()
    assert "kalıp" not in adlar
    assert any("negatif kontrol" in n.lower() for n in h.notlar)


def test_pcr_uzatma_suresi_uzunlukla_artiyor():
    kisa = lc.pcr_program(500, 60.0, 60.0, "Taq")
    uzun = lc.pcr_program(3000, 60.0, 60.0, "Taq")
    assert "30 sn" in kisa.sonuc
    assert "3 dk" in uzun.sonuc


def test_pcr_baglanma_polimeraza_bagli():
    """Taq kuralını yüksek sadakatli enzime uygulamak yanlıştır."""
    taq = lc.pcr_program(1000, 60.0, 60.0, "Taq")
    hf = lc.pcr_program(1000, 60.0, 60.0,
                        "Yüksek sadakatli (Phusion tipi)")
    assert "55.0" in taq.sonuc            # 60 - 5
    assert "63.0" in hf.sonuc             # 60 + 3
    assert any("üretici" in n.lower() for n in hf.notlar)


def test_primer_tm_farki_uyariyor():
    """5 °C'den büyük fark tek bağlanma sıcaklığında çalışmaz."""
    h = lc.pcr_program(1000, 55.0, 68.0, "Taq")
    assert any("Tm" in n and "farklı" in n for n in h.notlar), h.notlar


def test_yakin_tm_uyarmiyor():
    h = lc.pcr_program(1000, 60.0, 61.0, "Taq")
    assert not any("farklı" in n and "°C farklı" in n for n in h.notlar)


# ---------------------------------------------------------------------------
# Dönüşüm ve ekim
# ---------------------------------------------------------------------------


def test_donusum_verimi():
    """Bağımsız hesap: (240 × 10) / 0,0001 µg = 2,4e7 CFU/µg."""
    h = lc.transformation_efficiency(240, 0.1, 100.0, 1000.0)
    assert "2.40e+07" in h.sonuc


def test_dusuk_verim_uyariyor():
    """Klonlama tutmadığında ilk bakılacak yer verimdir."""
    h = lc.transformation_efficiency(2, 100.0, 100.0, 1000.0)
    assert any("düşük" in n for n in h.notlar), h.notlar


def test_ekim_plani_sayilabilir_araliga_dusuyor():
    """Önerilen basamak 30-300 koloni vermeli.

    İlk sürüm basamağı YUKARI yuvarlıyordu ve 2,5×10⁶ katlık
    seyreltme için 10⁻⁷ öneriyordu; o plakta 25 koloni çıkar, yani
    sayılamaz. En yakın basamağa yuvarlamak 10⁻⁶ verir ve orada 250
    koloni olur.
    """
    for cfu in (2.5e9, 1e8, 5e6, 7.3e7, 4.4e10):
        h = lc.plating_plan(cfu, 100, 100.0)
        basamak = int(h.deger["basamak"])
        beklenen = cfu / (10 ** basamak) * 0.1
        assert h.deger["beklenen_koloni"] == pytest.approx(beklenen)
        assert 30 <= beklenen <= 300, (
            f"{cfu:.1e} CFU/mL -> 10⁻{basamak} = {beklenen:.0f} koloni, "
            f"sayılabilir aralık dışında")


def test_ekim_plani_uc_basamak_oneriyor():
    """Tahmin tutmazsa tek basamak ya boş ya sayılamaz çıkar."""
    h = lc.plating_plan(1e9)
    assert any("üç basamak" in n for n in h.notlar)


def test_yogun_plakta_sayimin_dusuk_ciktigi_yaziliyor():
    """300 üstünde koloniler birbirini baskılar - sık yapılan hata."""
    h = lc.plating_plan(1e9)
    metin = " ".join(h.notlar)
    assert "30-300" in metin
    assert "DÜŞÜK" in metin


# ---------------------------------------------------------------------------
# Ortak sözleşme
# ---------------------------------------------------------------------------


HESAPLAR = [
    lambda: lc.dilution(50.0, 0.5, 100.0),
    lambda: lc.percent_solution(1.0, 100.0),
    lambda: lc.a260_concentration(0.5, 10.0),
    lambda: lc.purity_ratios(1.0, 0.55, 0.45),
    lambda: lc.ng_to_pmol(50.0, 3000),
    lambda: lc.rpm_rcf(10000.0, 8.0),
    lambda: lc.master_mix(8),
    lambda: lc.pcr_program(1200, 60.0, 61.0),
    lambda: lc.transformation_efficiency(150, 1.0, 100.0, 1000.0),
    lambda: lc.plating_plan(1e8),
]


@pytest.mark.parametrize("f", HESAPLAR)
def test_her_hesap_formulunu_yaziyor(f):
    """Sonucu gösterip formülü saklamak hatayı bulunamaz kılar."""
    h = f()
    assert h.baslik, "başlık yok"
    assert h.sonuc and h.sonuc != "—", "sonuç yok"
    assert h.formul and len(h.formul) > 10, "formül yazılmamış"


@pytest.mark.parametrize("f", HESAPLAR)
def test_her_hesabin_notu_var(f):
    """Hesabın varsayımı ve tuzağı söylenmeden verilmemeli."""
    h = f()
    assert h.notlar, f"{h.baslik}: not yok"


@pytest.mark.parametrize("f,args", [
    (lc.dilution, (0.0, 1.0, 10.0)),
    (lc.percent_solution, (-1.0, 100.0)),
    (lc.a260_concentration, (0.0, 1.0)),
    (lc.purity_ratios, (0.0, 1.0)),
    (lc.ng_to_pmol, (10.0, 0)),
    (lc.rpm_rcf, (100.0, 0.0)),
    (lc.master_mix, (0,)),
    (lc.pcr_program, (0, 60.0, 60.0)),
    (lc.transformation_efficiency, (10, 0.0, 10.0, 100.0)),
    (lc.plating_plan, (0.0,)),
])
def test_gecersiz_girdi_cokmuyor(f, args):
    """Sıfır ya da negatif girdi istisna değil, açıklama döndürmeli."""
    h = f(*args)
    assert isinstance(h, lc.Hesap)
    assert h.sonuc == "—" or "Olanaksız" in h.sonuc


def test_sabitler_belgelenmis():
    """Sabitler uydurulmuş gibi durmamalı: modül belgesi onları sayar."""
    assert lc.BP_MW == pytest.approx(617.96)
    assert lc.A260_DSDNA == 50.0
    assert lc.RCF_K == pytest.approx(1.118e-5)
    for ad in ("BP_MW", "A260_", "RCF_K"):
        assert ad in lc.__doc__, f"{ad} modül belgesinde açıklanmamış"


def test_polimeraz_tablosu_tam():
    for ad, p in lc.POLYMERASES.items():
        assert p["sn_kb"] > 0
        assert "not" in p and len(p["not"]) > 30, ad


@pytest.mark.parametrize("f", HESAPLAR)
def test_her_hesap_ham_sayiyi_veriyor(f):
    """Sonuç yalnızca biçimlenmiş metin olarak çıkmamalı.

    `sonuc` ve `satirlar` gösterim içindir ve yuvarlanmıştır. Başka
    bir hesabın ya da bir testin onları ayrıştırıp sayı elde etmeye
    çalışması kırılgandır - nitekim bu modülün ilk testi tam olarak
    o yüzden düştü. `deger` ham sayıyı verir.
    """
    h = f()
    assert h.deger, f"{h.baslik}: ham değer yok"
    for ad, v in h.deger.items():
        assert isinstance(v, float), f"{h.baslik}/{ad}: float değil"


def test_polimeraz_adlari_sayfada_cevrilmis():
    """Dinamik liste tarayıcıya görünmez, ad elle sözlüğe girer.

    `lc.POLYMERASES` anahtarları `st.selectbox`'a dinamik liste
    olarak verilir ve `tools/i18n_scan.py` dinamik listeyi göremez.
    Adlar bu yüzden Laboratuvar sayfasında literal `t()` çağrısıyla
    yazılı. Tabloya yeni bir polimeraz eklenip sayfaya yazılmazsa
    ekranda Türkçe kalır ve kapsam yine %100 görünür - bu sınav o
    sessiz boşluğu kapatıyor.
    """
    from pathlib import Path

    kaynak = (Path(__file__).resolve().parent.parent / "app_pages"
              / "labwork.py").read_text(encoding="utf-8")
    for ad in lc.POLYMERASES:
        assert f't("{ad}")' in kaynak, (
            f"{ad!r} sayfada t() içinde yazılı değil; İngilizce "
            f"arayüzde Türkçe kalır")
