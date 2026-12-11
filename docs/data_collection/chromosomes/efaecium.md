# Enterococcus faecium – kromoszóma-adatgyűjtés és reprezentáns genomok kiválasztása

## 1. Adatforrás és genomjelöltek kiválasztása

Az adatokat az NCBI RefSeq adatbázisból gyűjtöttük az NCBI Datasets eszköz segítségével.

Összesen 100 *Enterococcus faecium* genom-assemblyt választottunk ki a kezdeti adathalmazhoz.

A kiválasztás során az alábbi metaadatokat vettük figyelembe:

- Assembly accession
- Organism és strain információk
- Assembly level és status
- Teljes szekvenciahossz
- Contigok száma
- GC-tartalom
- CheckM completeness és contamination értékek

A genomok metaadatai TSV-formátumban kerültek mentésre.

Főbb fájl:

`data/metadata/efaecium_candidates_100.tsv`

## 2. Genomok letöltése és a kromoszómák elkülönítése

Egy bakteriális assembly kromoszómát és plazmidokat is tartalmazhat. Mivel a projekt ezen részében kizárólag a kromoszómák vizsgálata volt a cél, a két szekvenciatípust különválasztottuk.

A letöltést és a kromoszómaszekvenciák kinyerését az alábbi Python-programmal végeztük:

`scripts/download/download_and_extract_chromosomes.py`

A feldolgozás során az NCBI sequence report alapján azonosítottuk a kromoszómaként annotált szekvenciákat. A plazmidszekvenciákat kizártuk az elemzésből.

Eredmények:

| Mutató | Eredmény |
|---|---:|
| Feldolgozott assemblyk | 100 |
| Sikeres letöltések és feldolgozások | 100 |
| Kinyert kromoszómaszekvenciák | 100 |
| Sikertelen assemblyk | 0 |
| Egyedi assemblyk | 100 |

Mind a 100 assemblyből egy-egy kromoszómaszekvenciát nyertünk ki.

A kinyert FASTA-fájlokat a következő könyvtárban tároltuk:

`data/processed/chromosomes/efaecium/`

## 3. Genetikai hasonlóság vizsgálata – FastANI

A genomok közötti genetikai hasonlóságot FastANI segítségével vizsgáltuk (1.34-es verzió).

A 100 genomot páronként, mindkét összehasonlítási irányban elemeztük.

Az egyedi genompárok száma:

100 × 99 / 2 = 4950

Mind a 4950 genompár esetében rendelkezésre álltak a kétirányú összehasonlítás eredményei.

Az ANI-eredmények:

| Mutató | Eredmény |
|---|---:|
| Vizsgált genomok | 100 |
| Egyedi genompárok | 4950 |
| Átlagos ANI | 98,2400% |
| Medián ANI | 99,1226% |
| Minimum ANI | 94,0635% |
| Maximum ANI | 100,0000% |

Az ANI mellett a kölcsönös fragmentumleképezési arányt (reciprocal coverage) is vizsgáltuk. Ez az összehasonlítás két irányában kapott lefedettségi érték közül az alacsonyabb érték.

A kölcsönös lefedettség átlaga 84,74%, mediánja 85,15% volt.

A FastANI-elemzés eredményei:

- `results/metrics/efaecium_all_vs_all.tsv`
- `results/metrics/efaecium_pairwise_summary.tsv`

## 4. ANI-alapú klaszterezés

A páronkénti ANI-értékekből genetikai távolságmátrixot készítettünk:

d = 100 - ANI

A genomok csoportosítására hierarchikus klaszterezést alkalmaztunk, average linkage módszerrel.

A különböző ANI-küszöbök mellett kapott eredmények:

| ANI-küszöb | Klaszterek száma |
|---|---:|
| 99,9% | 68 |
| 99,5% | 38 |
| 99,0% | 9 |
| 98,0% | 3 |

A 98%-os ANI-küszöb mellett három fő klasztert azonosítottunk:

| Klaszter | Genomok száma |
|---|---:|
| 1. klaszter | 89 |
| 2. klaszter | 4 |
| 3. klaszter | 7 |
| Összesen | 100 |

A 99%-os küszöb mellett a három fő klaszter további alcsoportokra tagolódott:

| Fő klaszter | Alcsoportok mérete |
|---|---|
| 1. klaszter | 78, 8, 1, 1, 1 |
| 2. klaszter | 2, 2 |
| 3. klaszter | 6, 1 |

A klaszterezés szemléltetésére 100 × 100-as ANI-hőtérképet és dendrogramot készítettünk.

Eredményfájlok:

- `results/figures/efaecium_ani_heatmap.png`
- `results/figures/efaecium_ani_matrix.tsv`
- `results/metrics/efaecium_cluster_assignments.tsv`

## 5. Genomminőségi ellenőrzés

A genomok minőségét a CheckM completeness és contamination értékei alapján vizsgáltuk.

Az alkalmazott minőségi kritériumok:

- Completeness >= 95%
- Contamination <= 2%

A hiányzó minőségi adatokkal rendelkező genomokat külön felülvizsgálati kategóriába soroltuk.

Eredmények:

| Minőségi státusz | Genomok száma |
|---|---:|
| PASS | 99 |
| REVIEW – hiányzó mérőszám | 1 |
| FAIL | 0 |
| Összesen | 100 |

A felülvizsgálati kategóriába az alábbi assembly került:

- Assembly: GCF_001721905.1
- Törzs: ISMMS_VRE_11
- Indok: hiányzó contamination érték

A további 99 genom megfelelt az előre meghatározott minőségi kritériumoknak.

A rendelkezésre álló completeness értékek átlaga 98,75%, míg a contamination értékek átlaga 0,33% volt.

Minőségellenőrzési eredmények:

- `results/metrics/efaecium_quality_screen.tsv`
- `results/metrics/efaecium_quality_pass.tsv`

## 6. Tíz reprezentatív genom előzetes kiválasztása

A megfelelő minőségű genomok közül tíz reprezentatív kromoszómaszekvenciát választottunk ki.

A kiválasztás célja:

- Mindhárom 98%-os ANI-klaszter reprezentálása.
- Mind a kilenc 99%-os alcsoport reprezentálása.
- A genomi redundancia minimalizálása.
- A megfelelő minőségű assemblyk előnyben részesítése.
- A genetikai hasonlóság és a kölcsönös fragmentumlefedettség figyelembevétele.

A több genomból álló alcsoportokban medoid-alapú elemzést alkalmaztunk. A medoid az az adott alcsoportba tartozó genom, amelynek a többi taghoz viszonyított átlagos ANI-értéke a legmagasabb.

A legnagyobb, 78 genomot tartalmazó alcsoportból egy további, genetikailag eltérőbb genomot is kiválasztottunk a diverzitás jobb reprezentálása érdekében.

A kiválasztott genomok eloszlása:

| Fő klaszter | Kiválasztott genomok |
|---|---:|
| 1. klaszter | 6 |
| 2. klaszter | 2 |
| 3. klaszter | 2 |
| Összesen | 10 |

Az előzetesen kiválasztott reprezentáns genomok:

| Assembly accession | Törzs | 98%-os klaszter | Completeness (%) | Contamination (%) |
|---|---|---:|---:|---:|
| GCF_001635875.1 | E39 | 1 | 98,35 | 0,13 |
| GCF_005166365.1 | NM213 | 1 | 99,61 | 0,16 |
| GCF_007923905.2 | HN11 | 1 | 97,48 | 0,13 |
| GCF_006280355.1 | F17E0263 | 1 | 97,69 | 0,40 |
| GCF_007923885.2 | SDGJP3 | 1 | 95,85 | 0,19 |
| GCF_006741355.1 | QU 50 | 1 | 99,09 | 0,23 |
| GCF_012045505.1 | BIOPOP-3 WT | 2 | 98,11 | 0,94 |
| GCF_003269465.1 | BM4105-RF | 2 | 99,12 | 0,13 |
| GCF_004015145.1 | CBA7134 | 3 | 97,51 | 0,19 |
| GCF_004103475.1 | SRCM103470 | 3 | 98,56 | 1,36 |

Mind a tíz kiválasztott genom megfelelt a minőségi kritériumoknak.

A kiválasztott genomok között páronkénti ellenőrzést is végeztünk. A tíz genom összesen 45 egyedi genompár-összehasonlítást eredményezett, és mind a 45 összehasonlítás rendelkezésre állt.

Az előzetes kiválasztás eredménye:

`results/metrics/efaecium_representative_10_provisional.tsv`

## 7. A feldolgozás során létrehozott Python-programok

| Program | Feladat |
|---|---|
| download_and_extract_chromosomes.py | Assemblyk letöltése és kromoszómák kinyerése |
| extract_chromosomes.py | Kromoszómaszekvenciák elkülönítése |
| analyze_ani_matrix.py | ANI-statisztikák elemzése |
| analyze_pairwise_ani.py | Páronkénti ANI-elemzés |
| plot_ani_heatmap.py | ANI-hőtérkép készítése |
| cluster_ani.py | Hierarchikus klaszterezés |
| check_genome_quality.py | Genomminőségi mutatók ellenőrzése |
| screen_genome_quality.py | Minőségi szűrés |
| prepare_genome_selection.py | Kiválasztási táblázat készítése |
| select_representative_genomes.py | Reprezentáns genomok előzetes kiválasztása |

A végső cél baktériumcsoportonként tíz megfelelő minőségű és kellően változatos genom kiválasztása, amelyek a későbbi KAN és hagyományos MLP modellek összehasonlításának referencia-adathalmazát képezik.
