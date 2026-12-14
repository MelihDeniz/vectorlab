"""core/demo.py: hazır örnek tasarımlar.

Bu modülün amacı bir ilk izlenim düzeltmesi: uygulamayı ilk açan biri
gezinmeye başladığında altı sayfa "Tasarımcı sayfasında henüz bir yapı
yok" diyordu. Doğru bir cümle ama bozuk görünüyor.

Buradaki sınavların işi, düzeltmenin kendisinin bozulmamasını
sağlamak. İki şey özellikle:

* **Örnek denetimden hatasız geçmeli.** Hata veren bir örnek,
  uygulamayı ilk deneyen kişiye bozuk görünür ve modülün bütün
  amacını tersine çevirir.
* **Yükleme hem `design_parts`'ı hem widget anahtarlarını yazmalı.**
  Yalnızca birini yazmak, yüklendiği sayfada çalışıp Tasarımcı'ya
  geçince kaybolan bir tasarım üretir - ve bu, sunum sırasında
  fark edilecek türden bir hatadır.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from core import db, demo, disease_seed as ds
from core.assembly import assemble, sort_canonical
from core.parts_seed import DESIGNER_CATEGORIES
from core.validate import summarize, validate

KOK = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module", autouse=True)
def _db():
    db.init_db()


@pytest.fixture(scope="module")
def parcalar():
    return {p["part_id"]: p for p in db.list_parts()}


def test_ornek_listesi_dolu():
    assert len(demo.ORNEKLER) >= 5
    anahtarlar = demo.keys()
    assert len(anahtarlar) == len(set(anahtarlar)), "aynı anahtar iki kez"


@pytest.mark.parametrize("o", demo.ORNEKLER, ids=lambda o: o.key)
def test_ornek_alanlari_dolu(o):
    assert o.ad and len(o.ad) > 5
    assert o.aciklama and len(o.aciklama) > 60, (
        f"{o.key}: açıklama çok kısa - düğmenin yardım metni bu")
    assert o.parts, f"{o.key}: parça yok"
    assert o.host, f"{o.key}: konak yok"


@pytest.mark.parametrize("o", demo.ORNEKLER, ids=lambda o: o.key)
def test_ornek_parcalari_katalogda(o, parcalar):
    eksik = [p for p in o.parts if p not in parcalar]
    assert not eksik, f"{o.key}: katalogda yok {eksik}"


@pytest.mark.parametrize("o", demo.ORNEKLER, ids=lambda o: o.key)
def test_ornek_konagi_var(o):
    assert db.get_host(o.host), f"{o.key}: konak {o.host} yok"


@pytest.mark.parametrize("o", demo.ORNEKLER, ids=lambda o: o.key)
def test_ornekler_denetimden_hatasiz_geciyor(o):
    """Hata veren bir örnek, modülün amacını tersine çevirir.

    Bu örnekler uygulamayı ilk deneyen kişinin göreceği ilk
    tasarımlar. Birinde kırmızı bir hata çıkarsa, düzeltmeye
    çalıştığımız "bozuk görünme" sorununu daha da kötüleştirmiş
    oluruz. Uyarı serbest - denetim motorunun çalıştığını göstermesi
    iyidir; hata değil.
    """
    vec = assemble(o.name or o.key,
                   sort_canonical(db.get_parts(o.parts)))
    bulgular = validate(vec, host=db.get_host(o.host), purpose=o.purpose)
    sayim = summarize(bulgular)
    hatalar = [f"{b.rule_id} {b.title}" for b in bulgular
               if b.severity == "hata"]
    assert not hatalar, f"{o.key}: {hatalar}"
    assert sayim is not None


@pytest.mark.parametrize("o", demo.ORNEKLER, ids=lambda o: o.key)
def test_ornek_tam_bir_plazmit(o, parcalar):
    """Örnek, çoğalabilir ve seçilebilir olmalı.

    Orijini ya da markeri olmayan bir örnek denetimden hata alır
    zaten, ama ölçütü burada da açıkça yazmak, örnek eklerken
    neye dikkat edileceğini söyler.
    """
    kategoriler = {parcalar[p]["category"] for p in o.parts}
    assert "ori" in kategoriler, f"{o.key}: orijin yok"
    assert "marker" in kategoriler, f"{o.key}: seçilim markeri yok"


@pytest.mark.parametrize("o", demo.ORNEKLER, ids=lambda o: o.key)
def test_hastalik_anahtari_gercek(o):
    """Kayıt defterine gönderme yapan örnek, var olan kaydı göstermeli."""
    if not o.disease:
        return
    assert ds.by_key(o.disease) is not None, (
        f"{o.key}: '{o.disease}' diye bir hastalık kaydı yok")


# ---------------------------------------------------------------------------
# Yükleme
# ---------------------------------------------------------------------------


def test_yukleme_hem_parcalari_hem_widget_anahtarlarini_yaziyor(parcalar):
    """Yalnızca birini yazmak, sayfalar arasında kaybolan tasarım üretir.

    Tasarımcı sayfası seçimi `ms_{kategori}` multiselect'lerinde
    tutar ve `design_parts`'ı onlardan türetir; öteki sayfalar
    doğrudan `design_parts`'a bakar. İkisi birden yazılmazsa örnek,
    yüklendiği sayfada çalışır ama Tasarımcı'ya geçince kaybolur.
    """
    state: dict = {}
    assert demo.yukle(state, "pet", parcalar, DESIGNER_CATEGORIES)
    o = demo.by_key("pet")

    assert state["design_parts"] == o.parts
    assert state["design_host"] == o.host
    assert state["design_purpose"] == o.purpose
    assert state["design_name"] == o.name

    # Widget anahtarları: her parça kendi kategorisinin listesinde.
    toplanan = []
    for cat in DESIGNER_CATEGORIES:
        toplanan += state.get(f"ms_{cat}", [])
    assert sorted(toplanan) == sorted(
        p for p in o.parts
        if parcalar[p]["category"] in DESIGNER_CATEGORIES)


def test_yukleme_bilinmeyen_anahtarda_false_donuyor():
    state: dict = {}
    assert demo.yukle(state, "olmayan", {}, DESIGNER_CATEGORIES) is False
    assert not state


def test_yukleme_eski_secimi_temizliyor(parcalar):
    """İkinci bir örnek yüklenince birincinin parçaları kalmamalı.

    Widget anahtarları kalıcıdır: temizlenmezse iki örnek üst üste
    binen bir tasarım verir ve kullanıcı bunu fark etmez.
    """
    state: dict = {}
    demo.yukle(state, "pku", parcalar, DESIGNER_CATEGORIES)
    demo.yukle(state, "puc", parcalar, DESIGNER_CATEGORIES)
    puc = demo.by_key("puc")
    toplanan = []
    for cat in DESIGNER_CATEGORIES:
        toplanan += state.get(f"ms_{cat}", [])
    artik = set(toplanan) - set(puc.parts)
    assert not artik, f"önceki örnekten kalan parçalar: {artik}"


# ---------------------------------------------------------------------------
# Sayfalara bağlanma
# ---------------------------------------------------------------------------


#: Soğuk açılışta boş kalan ve bu yüzden örnek düğmesi taşıması
#: gereken sayfalar. Liste elle yazılı ama bir sınavla korunuyor.
BOS_KALAN = ("primers", "porting", "procure", "roadmap", "labwork",
             "enzyme_lab")


@pytest.mark.parametrize("sayfa", BOS_KALAN)
def test_bos_kalan_sayfada_ornek_dugmesi_var(sayfa):
    """Boş durumda kullanıcıyı başka sayfaya göndermek yetmez.

    Bu altı sayfa soğuk açılışta hiçbir şey göstermiyordu.
    Kullanıcıyı Tasarımcı'ya yollamak üç adımlık bir keşif gerektirir
    ve hiçbiri görünür değildir; düğme aynı yerde durmalı.
    """
    kaynak = (KOK / "app_pages" / f"{sayfa}.py").read_text(
        encoding="utf-8")
    assert "demo.ORNEKLER" in kaynak, f"{sayfa}: örnek düğmesi yok"
    assert "demo.yukle" in kaynak, f"{sayfa}: yükleme çağrısı yok"
    assert f'SAYFA_ANAHTARI = "{sayfa}"' in kaynak, (
        f"{sayfa}: düğme anahtarı sayfaya özgü değil - iki sayfa aynı "
        f"anahtarı kullanırsa Streamlit çakışma verir")


def test_sayfalarda_yinelenen_import_yok():
    """Kodmod bir kez `db`'yi iki kez import etti.

    Geçerli Python ama kirli, ve asıl sorun şu: aynı hatayı yapan
    bir sonraki kodmod da sessizce geçer. Sınav burada duruyor.
    """
    for yol in sorted((KOK / "app_pages").glob("*.py")):
        metin = yol.read_text(encoding="utf-8")
        for m in re.finditer(r"^from core import (.+)$", metin, re.M):
            adlar = [x.strip().split(" as ")[0]
                     for x in m.group(1).split(",")]
            yinelenen = {a for a in adlar if adlar.count(a) > 1}
            assert not yinelenen, f"{yol.name}: {yinelenen}"


def test_tasarimci_ayni_listeyi_kullaniyor():
    """Şablonlar iki yerde ayrı tutulursa biri sessizce eskir.

    Şablonlar önce `app_pages/designer.py` içine gömülüydü. Örnekler
    `core/demo.py`'ye taşındı; Tasarımcı da oradan okumalı, yoksa
    iki ayrı liste birbirinden ayrılır ve kullanıcı hangi sayfadan
    yüklediğine göre farklı tasarım alır.
    """
    kaynak = (KOK / "app_pages" / "designer.py").read_text(
        encoding="utf-8")
    assert "demo.ORNEKLER" in kaynak, (
        "Tasarımcı hâlâ kendi gömülü şablon listesini kullanıyor")


# ---------------------------------------------------------------------------
# Uygulama kendi önerisiyle çelişmemeli
# ---------------------------------------------------------------------------


def test_antibiyotiksiz_idame_marker_yok_sayilmiyor():
    """Hastalık kayıt defteri ccdAB ve thyA'yı ÖNERİYOR.

    Laboratuvar protokolü bunları tanımayıp "seçilim markerı yok"
    deseydi, uygulama kendi önerisiyle çelişirdi - ve kullanıcı
    tasarımının eksik olduğunu sanırdı. Üstelik bu, sunumda ilk
    yüklenecek örneklerden birinde görünüyordu.
    """
    from core import protocol

    o = demo.by_key("pku")
    p = protocol.build(o.name, 4818, o.parts, ["HindIII"],
                       host_name=o.host, purpose=o.purpose)
    metin = " ".join(p.warnings)
    assert "tanınan bir seçilim markerı yok" not in metin
    assert "toksin-antitoksin" in metin
    # Ayrım açıkça yazılmalı: idame eder, seçmez.
    assert "idamedir, seçilim değil" in metin


def test_thya_tamamlamasi_secilim_sayiliyor():
    """thyA, ccdAB'den farklı: transformasyondan hemen sonra da seçer.

    İkisini aynı kefeye koymak yanlış olurdu - thyA'lı bir tasarımda
    timinsiz plak gerçekten doğru koloniyi verir.
    """
    from core import protocol

    parts = ["REF_NATIVE_LACTOBACILLUS_R_200", "RBS_B0034", "SIG_USP45",
             "CDS_IL10", "TER_B0015", "MRK_THYA_LL"]
    p = protocol.build("pThyA", 1800, parts, ["HindIII"],
                       host_name="LLNZ9000")
    metin = " ".join(p.warnings)
    assert "thyA tamamlaması" in metin
    assert "timinsiz" in metin
    assert "tanınan bir seçilim markerı yok" not in metin


def test_cevresel_promotor_taninmadi_denmiyor():
    """PfnrS tanınıyor; yalnızca kimyasal indükleyicisi yok.

    "Promotör tanınmadı" demek kullanıcıyı katalogdan başka promotör
    aramaya iter - yanlış yöne. Doğru mesaj, aerobik şişede ifade
    görülmeyeceğini söylemek.
    """
    from core import protocol

    o = demo.by_key("pku")
    p = protocol.build(o.name, 4818, o.parts, ["HindIII"],
                       host_name=o.host, purpose="ifade")
    metin = " ".join(p.warnings)
    assert "Promotör tanınmadığı için" not in metin
    assert "ÇEVRESEL" in metin
    assert "aerobik" in metin


def test_tanidik_ornekler_yaniltici_uyari_vermiyor():
    """Antibiyotik markerlı örnekler hiç uyarı üretmemeli.

    Sunumda ilk açılacak örnekler bunlar; üzerlerinde gereksiz bir
    uyarı, çalışan bir tasarımı bozukmuş gibi gösterir.
    """
    from core import protocol

    for key in ("pet", "elafin"):
        o = demo.by_key(key)
        p = protocol.build(o.name, 2800, o.parts, ["NdeI", "XhoI"],
                           host_name=o.host, purpose=o.purpose)
        assert not p.warnings, f"{key}: {p.warnings}"
