
# Adatgyűjtés és előfeldolgozás

## 1. A munkafolyamat célja

A projekt során három különböző eredetű DNS-szekvenciaosztályt vizsgálunk:

1. Baktériumkromoszómák
2. Plazmidok
3. Bakteriofágok

A cél megfelelő minőségű és genetikai változatosságot képviselő referencia-adathalmazok kialakítása, amelyek a későbbi k-mer alapú szekvenciareprezentáció és a KAN, illetve MLP modellek tanításának alapját képezik.

## 2. Tervezett adatforrások

| Osztály | Adatforrás | Adatbázis |
|---|---|---|
| Baktériumkromoszómák | NCBI RefSeq | [RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) |
| Plazmidok | PLSDB2 | [PLSDB2](https://ccb-microbe.cs.uni-saarland.de/plsdb2025/) |
| Bakteriofágok | PhageScope | [PhageScope](https://phagescope.deepomics.org/) |

## 3. Baktériumkromoszómák adatgyűjtése

A kromoszómaosztály kialakításához hét baktériumcsoport genomjait tervezzük feldolgozni. A tervezett mintaszám baktériumcsoportonként 10 genom.

| Baktériumcsoport | Tervezett genomok száma | Állapot |
|---|---:|---|
| Escherichia coli | 10 | Előzetes kiválasztás elkészült |
| Enterococcus faecium | 10 | Tervezés alatt |
| Staphylococcus aureus | 10 | Tervezés alatt |
| Klebsiella pneumoniae | 10 | Tervezés alatt |
| Acinetobacter baumannii | 10 | Tervezés alatt |
| Pseudomonas aeruginosa | 10 | Tervezés alatt |
| Enterobacter cloacae | 10 | Tervezés alatt |
| **Összesen** | **70** | |

Az egyes baktériumcsoportok részletes adatgyűjtési és feldolgozási dokumentációja:

- [Escherichia coli](chromosomes/ecoli.md)
- [Enterococcus faecium](chromosomes/efaecium.md)
- [Staphylococcus aureus](chromosomes/saureus.md)
- [Klebsiella pneumoniae](chromosomes/kpneumoniae.md)
- [Acinetobacter baumannii](chromosomes/abaumannii.md)
- [Pseudomonas aeruginosa](chromosomes/paeruginosa.md)
- [Enterobacter cloacae](chromosomes/ecloacae.md)

## 4. Plazmidok

A plazmidszekvenciák gyűjtése a PLSDB2 adatbázisból történik.

A részletes adatgyűjtési és feldolgozási módszertant a [plazmidok dokumentációja](plasmids/plasmids.md) ismerteti.

## 5. Bakteriofágok

A bakteriofág-genomok gyűjtése a PhageScope adatbázisból történik.

A részletes adatgyűjtési, kiválasztási és ellenőrzési folyamatot a [bakteriofágok dokumentációja](phages/phages.md) ismerteti.

## 6. Általános adatfeldolgozási munkafolyamat

Az adatgyűjtés és előfeldolgozás fő lépései:

1. Genomok és szekvenciák kiválasztása a megfelelő adatbázisokból.
2. Adatok letöltése és metaadatok mentése.
3. A megfelelő DNS-szekvenciák elkülönítése.
4. Minőségellenőrzés.
5. Genetikai hasonlóság és redundancia vizsgálata.
6. Reprezentatív szekvenciák kiválasztása.
7. A feldolgozott adatok dokumentálása.

## 7. Következő feldolgozási lépések

A referencia-adatbázisok kialakítása után:

- DNS-szekvenciák fragmentálása;
- k-mer alapú reprezentáció kialakítása;
- tanító-, validációs- és teszthalmaz létrehozása;
- a genomok közötti adatátfedés és data leakage elkerülése;
- gépi tanulási modellek tanítása és értékelése.


## Központi adatgyűjtési workflow

A teljes adatgyűjtési folyamat automatizált futtatását,
ellenőrzését és hiba utáni folytatását a központi workflow kezeli.

Részletes leírás: [Központi workflow dokumentáció](data_collection_workflow_documentation.md)

Futtató script: [`scripts/run_data_collection.py`](../../scripts/run_data_collection.py)
