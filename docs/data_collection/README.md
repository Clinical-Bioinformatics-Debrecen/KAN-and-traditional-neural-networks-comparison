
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

## 4. Plazmidok

A plazmidszekvenciák gyűjtése a PLSDB2 adatbázisból történik.

## 5. Bakteriofágok

A bakteriofág-genomok gyűjtése a PhageScope adatbázisból történik.

## 6. Általános adatfeldolgozási munkafolyamat

Az adatgyűjtés és előfeldolgozás fő lépései:

1. Genomok és szekvenciák kiválasztása a megfelelő adatbázisokból.
2. Adatok letöltése és metaadatok mentése.
3. A megfelelő DNS-szekvenciák elkülönítése.
4. Genetikai hasonlóság és redundancia vizsgálata.
5. Reprezentatív szekvenciák kiválasztása.
6. A feldolgozott adatok dokumentálása.

## 7. Következő feldolgozási lépések

A referencia-adatbázisok kialakítása után:

- DNS-szekvenciák fragmentálása;
- k-mer alapú reprezentáció kialakítása;
- tanító-, validációs- és teszthalmaz létrehozása;
- gépi tanulási modellek tanítása és értékelése.
