"""Hazır örnek tasarımlar: uygulamayı ilk açan kişi için.

Bu modül bir özellik değil, bir **ilk izlenim düzeltmesi**. Sorun
şuydu: uygulamayı ilk açan biri gezinmeye başladığında on altı
sayfanın altısı "Tasarımcı sayfasında henüz bir yapı yok" diyordu.
Doğru bir cümle, ama uygulamayı ilk kez deneyen biri için bozuk
görünüyor - üstelik tam da en çok iş yapan sayfalarda (Primer, Konak
taşıma, Sipariş, Yol haritası, Laboratuvar, Enzimler).

Şablonlar daha önce `app_pages/designer.py` içine gömülüydü ve
yalnızca oradan yüklenebiliyordu: kullanıcının önce Tasarımcı'ya
gitmesi, açılır listeyi bulması ve "Şablonu yükle" demesi gerekiyordu.
Üç adım, ve hiçbiri keşfedilebilir değil. Artık liste burada duruyor,
Tasarımcı da buradan okuyor, ve **boş kalan her sayfa aynı örnekleri
kendi üstünde tek tıkla yükleyebiliyor**.

`core/` arayüze bağımlı olmamalı, bu yüzden `yukle()` bir Streamlit
nesnesi değil düz bir eşleme alır: çağıran sayfa `st.session_state`'i
verir, modül onu doldurur.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, MutableMapping


@dataclass
class Ornek:
    """Tek tıkla yüklenen, denetimden geçtiği doğrulanmış tasarım."""

    key: str
    ad: str
    aciklama: str
    parts: list[str]
    host: str
    purpose: str = "ifade"
    name: str = ""
    #: Hastalık kayıt defterinden geliyorsa onun anahtarı. Yol
    #: haritası sayfası bunu kullanıp biyobelirteci ve atıfları
    #: getirebilir.
    disease: str = ""
    #: Hangi sayfaları göstermek için iyi bir örnek. Sunumda "şimdi
    #: neyi açayım" sorusunun yanıtı.
    gosterir: list[str] = field(default_factory=list)


#: Örnekler. Hepsinin denetimden HATASIZ geçtiği bir testle
#: korunuyor (`test_ornekler_denetimden_hatasiz_geciyor`): hata veren
#: bir örnek, uygulamayı ilk deneyen kişiye bozuk görünür ve bu
#: modülün bütün amacını tersine çevirir.
ORNEKLER: list[Ornek] = [
    Ornek(
        key="pet",
        ad="pET tipi ifade vektörü",
        aciklama=("Protein üretiminin standardı: T7lac promotörü, pET "
                  "RBS'i, His etiketli çoklu klonlama bölgesi ve "
                  "plazmit üzerinde lacI. Konak BL21(DE3), çünkü T7 "
                  "polimerazı yalnızca DE3 lizojenleri üretir."),
        parts=["PRO_T7LAC", "RBS_PET", "MCS_PET28", "TER_T7",
               "ORI_COLE1", "MRK_KAN", "REG_LACI"],
        host="BL21DE3", purpose="ifade", name="pVL-pET",
        gosterir=["Tasarımcı", "Dizi analizi", "Laboratuvar"]),
    Ornek(
        key="puc",
        ad="pUC tipi klonlama vektörü",
        aciklama=("Klonlamanın klasiği: lac promotörü, lacZ-alfa ile "
                  "mavi/beyaz tarama ve pUC19 çoklu klonlama bölgesi. "
                  "Konak DH5-alfa, çünkü tarama için lacZ-delta-M15 "
                  "gerekir."),
        parts=["PRO_LAC", "RPT_LACZA", "MCS_PUC19", "ORI_PUC",
               "MRK_BLA"],
        host="DH5A", purpose="klonlama", name="pVL-pUC",
        gosterir=["Tasarımcı", "Enzimler", "Primer tasarımı"]),
    Ornek(
        key="pbad",
        ad="Arabinozla kademeli ifade (P-BAD)",
        aciklama=("İfadeyi açıp kapamak yerine KADEMELENDİRMEK "
                  "istediğinizde: P-BAD arabinoz derişimiyle ayarlanır. "
                  "His etiketi ve TEV kesim yeri, etiketin sonradan "
                  "çıkarılabilmesi için."),
        parts=["REG_ARAC", "PRO_ARABAD", "RBS_B0034", "TAG_HIS6",
               "PRS_TEV", "TER_B0015", "ORI_PBR322", "MRK_BLA"],
        host="TOP10", purpose="ifade", name="pVL-BAD",
        gosterir=["Tasarımcı", "Protein", "Laboratuvar"]),
    Ornek(
        key="devre",
        ad="Sabit ifadeli sentetik devre",
        aciklama=("İndükleyicisiz, sürekli açık bir devre: iGEM "
                  "Anderson promotörü, sfGFP raportörü ve düşük "
                  "kopyalı p15A orijini. Devre kurarken metabolik "
                  "yükü düşük tutmak için düşük kopya seçilir."),
        parts=["PRO_J23105", "RBS_B0032", "RPT_SFGFP", "TER_B0015",
               "ORI_P15A", "MRK_CAT"],
        host="DH5A", purpose="ifade", name="pVL-devre",
        gosterir=["Tasarımcı", "Parça kataloğu"]),
    Ornek(
        key="elafin",
        ad="Terapötik: elafin, E. coli ön üretimi",
        aciklama=("İnflamatuar bağırsak hastalığı tasarımının "
                  "laboratuvar basamağı. Elafin disülfür bağı taşır, "
                  "bu yüzden DsbA sinyaliyle periplazmaya gönderilir - "
                  "sitoplazmada yanlış katlanır. İnsan geni "
                  "taşıdığı için kodon uyumu ve katlanma, Konak "
                  "taşıma ve Yol haritası sayfalarında ayrıca "
                  "işlenir."),
        parts=["PRO_T7", "RBS_PET", "SIG_DSBA", "CDS_ELAFIN", "TER_T7",
               "ORI_PUC", "MRK_KAN"],
        host="BL21DE3", purpose="ifade", name="pVL-elafin",
        disease="ibd",
        gosterir=["Konak taşıma", "Gerçekleştirme yol haritası",
                  "Sipariş ve denetim izi"]),
    Ornek(
        key="pku",
        ad="Terapötik: PKU, Nissle ΔdapA",
        aciklama=("Fenilketonüri için canlı bakteri terapötiği: "
                  "oksijensizlikte açılan PfnrS promotörü, fenilalanin "
                  "taşıyıcısı ve onu tüketen enzim, toksin-antitoksin "
                  "idamesi. Terapötik bir konakta olduğu için Yol "
                  "haritası burada içerme testlerini, hayvan modelini "
                  "ve GDO iznini de ekler."),
        parts=["PRO_FNRS", "RBS_B0034", "CDS_STLA", "RBS_B0032",
               "CDS_PHEP", "TER_B0015", "ORI_P15A", "PRO_CCDAB",
               "MRK_CCDA", "MRK_CCDB"],
        host="ECN_DAPA", purpose="ifade", name="pVL-PKU",
        disease="pku",
        gosterir=["Gerçekleştirme yol haritası", "Hastalık vektörü",
                  "Konak taşıma"]),
]


def by_key(key: str) -> Ornek | None:
    return next((o for o in ORNEKLER if o.key == key), None)


def keys() -> list[str]:
    return [o.key for o in ORNEKLER]


def yukle(state: MutableMapping[str, Any], key: str,
          parts_by_id: dict[str, Any], categories: list[str]) -> bool:
    """Örneği oturum durumuna yaz.

    `state` düz bir eşlemedir (uygulamada `st.session_state`): bu
    modül Streamlit'e bağımlı değil, çünkü `core/` içindeki hiçbir
    şey arayüze bağımlı olmamalı - testler ve çekme betikleri de bu
    modülleri kullanıyor.

    **Hem `design_parts` hem widget anahtarları yazılır.** Tasarımcı
    sayfası seçimi `ms_{kategori}` adlı multiselect'lerde tutar ve
    `design_parts`'ı onlardan türetir; öteki sayfalar doğrudan
    `design_parts`'a bakar. Yalnızca birini yazmak, örneği yüklediğin
    sayfada çalışıp Tasarımcı'ya geçince kaybolan bir tasarım
    üretirdi.
    """
    o = by_key(key)
    if o is None:
        return False
    for cat in categories:
        state[f"ms_{cat}"] = [
            pid for pid in o.parts
            if parts_by_id.get(pid, {}).get("category") == cat
        ]
    state["design_parts"] = list(o.parts)
    state["design_host"] = o.host
    state["design_purpose"] = o.purpose
    if o.name:
        state["design_name"] = o.name
    return True
