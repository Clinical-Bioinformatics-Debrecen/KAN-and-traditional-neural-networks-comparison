# Pseudomonas aeruginosa – Genomadatok gyűjtése és kiválasztása

## 1. Adatforrás és genomjelöltek kiválasztása

Az adatokat az NCBI RefSeq adatbázisból gyűjtöttük az NCBI Datasets parancssori eszközével.

Alkalmazott feltételek:

- Organism: Pseudomonas aeruginosa
- Assembly level: Complete Genome
- Assembly source: RefSeq
- Lekérdezési korlát: 100 rekord

Összesen 100 egyedi genomassembly metaadatait gyűjtöttük össze.

Fő fájl:

`data/metadata/paeruginosa_candidates_100.tsv`

## 2. Genomok letöltése és a kromoszómák elkülönítése

A 100 genomassembly letöltését és a kromoszómaszekvenciák elkülönítését Python-programmal végeztük.

Mind a 100 assemblyből sikeresen kinyertük a kromoszómaszekvenciákat.

Eredmények:

| Mutató | Eredmény |
|---|---:|
| Feldolgozott assembly | 100 |
| Sikeresen kinyert kromoszóma | 100 |
| Sikertelen assembly | 0 |

## 3. Genetikai hasonlóság vizsgálata – FastANI

A genomok közötti genetikai hasonlóságot FastANI segítségével vizsgáltuk.

Mind a 100 genomot összehasonlítottuk egymással, mindkét irányban.

Az egyedi genompárok száma:

100 × 99 / 2 = 4950

Minden genompárhoz rendelkezésre állt ANI-érték.

### ANI-eredmények

| Mutató | Eredmény |
|---|---:|
| Vizsgált genomok | 100 |
| Egyedi genompárok | 4950 |
| Átlagos ANI | 98,8898% |
| Medián ANI | 98,8551% |
| Minimum ANI | 97,7815% |
| Maximum ANI | 100,0000% |

### Hasonlósági eloszlás

| ANI-küszöb | Genompárok száma |
|---|---:|
| ≥ 99,9% | 75 |
| ≥ 99,5% | 152 |
| ≥ 99,0% | 2042 |
| ≥ 98,0% | 4891 |
| ≥ 95,0% | 4950 |

A magas hasonlóságú genomok előzetes azonosítására az alábbi feltételeket alkalmaztuk:

- ANI legalább 99,9% mindkét irányban;
- minimális kölcsönös fragmentumlefedettség legalább 95%.

Ezekkel a feltételekkel 62 magas hasonlóságú genompárt azonosítottunk.

Főbb eredményfájlok:

- `results/metrics/paeruginosa_all_vs_all.tsv`
- `results/metrics/paeruginosa_all_vs_all.tsv.matrix`
- `results/metrics/paeruginosa_pairwise_summary.tsv`
- `results/metrics/paeruginosa_high_similarity_pairs.tsv`
- `results/metrics/paeruginosa_ani_pairs.csv`

## 4. ANI-alapú klaszterezés

A páronkénti ANI-értékekből genetikai távolságmátrixot készítettünk:

d = 100 - ANI

A genomok csoportosítására hierarchikus klaszterezést alkalmaztunk.

A különböző ANI-küszöbök mellett kapott eredmények:

| ANI-küszöb | Klaszterek száma |
|---|---:|
| 99,9% | 65 |
| 99,5% | 47 |
| 99,0% | 8 |
| 98,0% | 2 |

A 99,0%-os küszöb mellett a legnagyobb klaszter 60, a második legnagyobb 26 genomot tartalmazott.

A 98,0%-os küszöbnél 99 genom egyetlen klaszterbe került, míg egy genom különálló klasztert alkotott.

Az eredmények szemléltetésére 100 × 100-as ANI-hőtérképet készítettünk.

Eredményfájlok:

- `results/figures/paeruginosa_ani_heatmap.png`
- `results/figures/paeruginosa_ani_matrix.tsv`
- `results/figures/paeruginosa_ani_cluster_order.tsv`
- `results/metrics/paeruginosa_cluster_assignments.tsv`

## 5. Genomminőségi ellenőrzés

A genomok minőségét az NCBI metaadatokban elérhető CheckM completeness és contamination értékek alapján vizsgáltuk.

Alkalmazott minőségi kritériumok:

- Completeness ≥ 95%
- Contamination ≤ 2%

### Eredmények

| Mutató | Eredmény |
|---|---:|
| Összes genom | 100 |
| Mindkét kritériumnak megfelelő genom | 97 |
| Nem megfelelő genom | 3 |

A kizárt genomok:

| Assembly accession | Törzs | Completeness | Contamination | Kizárás oka |
|---|---|---:|---:|---|
| GCF_002208645.1 | Pa1207 | 97,46% | 2,86% | Magas contamination |
| GCF_002812825.1 | PB369 | 94,88% | 0,78% | Alacsony completeness |
| GCF_003073895.1 | AR439 | 99,20% | 2,99% | Magas contamination |

A további kiválasztás alapját a 97 megfelelő minőségű genom képezte.

## 6. Tíz reprezentatív genom előzetes kiválasztása

A megfelelő minőségű genomok közül Greedy Farthest-First Selection algoritmussal választottunk tíz reprezentáns genomot.

Az algoritmus először a legjobb minőségű genomot választja ki, majd minden további lépésben azt a jelöltet keresi, amely a már kiválasztott genomoktól a legnagyobb minimális genetikai távolságra van.

### Előzetesen kiválasztott genomok

| Sorszám | Assembly accession | Törzs | Completeness | Contamination |
|---|---|---|---:|---:|
| 1 | GCF_002223805.1 | L10 | 99,82% | 0,83% |
| 2 | GCF_003193645.1 | AR_0446 | 98,78% | 1,32% |
| 3 | GCF_002205375.1 | Pa1242 | 96,13% | 1,56% |
| 4 | GCF_002753655.1 | 12939 | 99,15% | 0,87% |
| 5 | GCF_003073795.1 | AR442 | 99,04% | 0,90% |
| 6 | GCF_002411865.3 | 97 | 99,71% | 1,09% |
| 7 | GCF_002075065.1 | PA_154197 | 99,55% | 0,59% |
| 8 | GCF_003028335.1 | MRSN12280 | 99,64% | 0,49% |
| 9 | GCF_001516345.1 | HU47921 | 99,23% | 1,36% |
| 10 | GCF_003204335.1 | AR_0110 | 97,62% | 0,94% |

### A kiválasztott genomok közötti hasonlóság

| Mutató | Eredmény |
|---|---:|
| Kiválasztott genomok | 10 |
| Egyedi genompárok | 45 |
| Minimum ANI | 97,7923% |
| Maximum ANI | 98,9720% |
| Átlagos ANI | 98,5411% |
| Minimum kölcsönös coverage | 82,29% |

A legalacsonyabb kölcsönös fragmentumlefedettség 82,29% volt.

A GCF_003073795.1 és a GCF_003193645.1 assemblyk több alacsonyabb coverage-értékű genompárban is szerepeltek.

A genomok metaadatai alapján mindkét assembly megfelelő minőségű volt:

- GCF_003073795.1: 99,04% completeness, 0,90% contamination.
- GCF_003193645.1: 98,78% completeness, 1,32% contamination.

A kiválasztott tíz genomot megtartottuk, mivel mindegyik megfelelt a minőségi kritériumoknak, és a kiválasztás célja a genetikai változatosság reprezentálása volt.

Az előzetes kiválasztás eredményei:

- `results/metrics/paeruginosa_representative_10_provisional.tsv`
- `results/metrics/paeruginosa_selected_10.txt`

## 7. A feldolgozás során használt Python-programok

| Program | Feladat |
|---|---|
| `download_and_extract_chromosomes.py` | Genomok letöltése és kromoszómák elkülönítése |
| `analyze_pairwise_ani.py` | Kétirányú ANI-elemzés |
| `analyze_ani_matrix.py` | ANI-statisztikák |
| `cluster_ani.py` | Hierarchikus klaszterezés |
| `plot_ani_heatmap.py` | ANI-hőtérkép készítése |
| `select_representative_genomes.py` | Reprezentáns genomok előzetes kiválasztása |

## 8. Következő lépések

A következő baktériumcsoport feldolgozása ugyanezen módszertani folyamat alapján történik.

A későbbi lépések közé tartozik a szekvenciafragmentálás, a k-mer alapú reprezentáció, a train/validation/test adathalmazok kialakítása, valamint a KAN és MLP modellek tanítása és összehasonlítása.
