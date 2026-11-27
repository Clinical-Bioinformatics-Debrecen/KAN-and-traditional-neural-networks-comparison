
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
| Enterobacter spp. | 10 | Tervezés alatt |
| **Összesen** | **70** | |

Az egyes baktériumcsoportok részletes adatgyűjtési és feldolgozási dokumentációja:

- [Escherichia coli](chromosomes/ecoli.md)
- [Enterococcus faecium](chromosomes/enterococcus_faecium.md)
- [Staphylococcus aureus](chromosomes/staphylococcus_aureus.md)
- [Klebsiella pneumoniae](chromosomes/klebsiella_pneumoniae.md)
- [Acinetobacter baumannii](chromosomes/acinetobacter_baumannii.md)
- [Pseudomonas aeruginosa](chromosomes/pseudomonas_aeruginosa.md)
- [Enterobacter spp.](chromosomes/enterobacter.md)

## 4. Plazmidok

A plazmidszekvenciák gyűjtése a PLSDB2 adatbázisból történik.

A részletes adatgyűjtési és feldolgozási módszertan később kerül dokumentálásra.

## 5. Bakteriofágok

A bakteriofág-genomok gyűjtése a PhageScope adatbázisból történik.

A továbbiakban a megfelelő DNS-genomok kiválasztása, minőségellenőrzése és redundanciavizsgálata is szükséges.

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
