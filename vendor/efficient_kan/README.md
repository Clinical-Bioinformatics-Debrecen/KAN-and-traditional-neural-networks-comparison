# Vendorizált Efficient-KAN implementáció

## A könyvtár célja

Ez a könyvtár az Efficient-KAN neurális hálózati architektúra eredeti, 0.1.0 verziójú implementációját tartalmazza.

A forráskódot a projekt korábbi, `fastani` nevű Python-környezetében telepített Efficient-KAN csomagból vettük át. A fájlok az eredeti forrással megegyező, változatlan formában kerültek a repositoryba.

A vendorizálás célja, hogy a projektben alkalmazott Efficient-KAN modell reprodukálható módon elérhető legyen az eredeti telepített csomag újbóli telepítése vagy a PyTorch-verzió módosítása nélkül.

## Fájlok

- `__init__.py` – a csomag publikus osztályainak exportálása.
- `kan.py` – az Efficient-KAN és a KANLinear osztályok implementációja.
- `LICENSE` – az eredeti MIT licenc teljes szövege.

## Eredet és licenc

- **Csomagnév:** efficient-kan
- **Verzió:** 0.1.0
- **Szerzői jog:** Copyright (c) 2024 Huangqi Cao
- **Licenc:** MIT

Az eredeti licencfeltételeket a könyvtárban található `LICENSE` fájl tartalmazza.

A forráskód átvételekor az eredeti szerzői jogi és licencnyilatkozat megőrzésre került.

## Felhasználás a projektben

A vendorizált implementáció a genomikai szekvenciaosztályozási feladatban alkalmazott Efficient-KAN modellek visszaállítását és kiértékelését teszi lehetővé.

A megoldás lehetővé teszi az MLP, az Efficient-KAN és az eredeti PyKAN architektúrák összehasonlítását közös adatelőkészítési és kiértékelési folyamatban.

## Kompatibilitás

A telepített Efficient-KAN 0.1.0 csomag metaadata PyTorch >= 2.3.0 verziót jelöl meg követelményként.

A projekt saját környezetében ugyanakkor PyTorch 2.2.2+cu121 verzió mellett sikeres import-, modellinicializálási és előrejelzési tesztet végeztünk. Ez a teszt a projektben alkalmazott konfigurációra vonatkozik, és nem jelent általános kompatibilitási garanciát más környezetekre.

Az eredeti forráskód módosítás nélkül került a repositoryba.
