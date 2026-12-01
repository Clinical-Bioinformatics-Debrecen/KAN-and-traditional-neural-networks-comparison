# Acinetobacter baumannii – Genomadatok gyűjtése és kiválasztása

## 1. Adatforrás és genomjelöltek kiválasztása

Az adatokat az NCBI RefSeq adatbázisból gyűjtöttük az NCBI Datasets parancssori eszközével.

Alkalmazott feltételek:

- Organism: Acinetobacter baumannii
- Assembly level: Complete Genome
- Assembly source: RefSeq
- Lekérdezési korlát: 100 rekord

Összesen 100 egyedi genomassembly metaadatait gyűjtöttük össze.

Fő fájl:

`data/metadata/abaumannii_candidates_100.tsv`

## 2. Genomok letöltése és a kromoszómák elkülönítése

A 100 genomassembly letöltését és a kromoszómaszekvenciák elkülönítését Python-programmal végeztük.

Mind a 100 assemblyből sikeresen kinyertük a kromoszómaszekvenciákat.

Eredmények:

| Mutató | Eredmény |
|---|---:|
| Feldolgozott assembly | 100 |
| Sikeresen kinyert kromoszóma | 100 |
| Sikertelen assembly | 0 |

Alkalmazott program:

`scripts/download/download_and_extract_chromosomes.py`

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
| Átlagos ANI | 98,2633% |
| Medián ANI | 97,7547% |
| Minimum ANI | 97,3001% |
| Maximum ANI | 99,9998% |

### Hasonlósági eloszlás

| ANI-küszöb | Genompárok száma |
|---|---:|
| ≥ 99,9% | 84 |
| ≥ 99,5% | 1062 |
| ≥ 99,0% | 1425 |
| ≥ 98,0% | 1425 |
| ≥ 95,0% | 4950 |

A magas hasonlóságú genomok előzetes azonosítására az alábbi feltételeket alkalmaztuk:

- ANI legalább 99,9% mindkét irányban;
- minimális kölcsönös fragmentumlefedettség legalább 95%.

Ezekkel a feltételekkel 74 magas hasonlóságú genompárt azonosítottunk.

Főbb eredményfájlok:

- `results/metrics/abaumannii_all_vs_all.tsv`
- `results/metrics/abaumannii_all_vs_all.tsv.matrix`
- `results/metrics/abaumannii_pairwise_summary.tsv`
- `results/metrics/abaumannii_high_similarity_pairs.tsv`
- `results/metrics/abaumannii_ani_pairs.csv`

## 4. ANI-alapú klaszterezés

A páronkénti ANI-értékekből genetikai távolságmátrixot készítettünk:

d = 100 - ANI

A genomok csoportosítására hierarchikus klaszterezést alkalmaztunk.

A különböző ANI-küszöbök mellett kapott eredmények:

| ANI-küszöb | Klaszterek száma |
|---|---:|
| 99,9% | 67 |
| 99,5% | 29 |
| 99,0% | 21 |
| 98,0% | 17 |

A 99,5%-os küszöb mellett 29 klaszter jött létre. A legnagyobb klaszter 43, a második legnagyobb 10 genomot tartalmazott.

A 99,0%-os küszöbnél a legnagyobb klaszter 52 genomot foglalt magában.

Az eredmények szemléltetésére 100 × 100-as ANI-hőtérképet készítettünk.

Eredményfájlok:

- `results/figures/abaumannii_ani_heatmap.png`
- `results/figures/abaumannii_ani_matrix.tsv`
- `results/figures/abaumannii_ani_cluster_order.tsv`
- `results/metrics/abaumannii_cluster_assignments.tsv`

## 5. Genomminőségi ellenőrzés

A genomok minőségét az NCBI metaadatokban elérhető CheckM completeness és contamination értékek alapján vizsgáltuk.

Alkalmazott minőségi kritériumok:

- Completeness ≥ 95%
- Contamination ≤ 2%

### Eredmények

| Mutató | Eredmény |
|---|---:|
| Összes genom | 100 |
| Mindkét kritériumnak megfelelő genom | 99 |
| Nem megfelelő genom | 1 |

A kizárt genom:

| Assembly accession | Törzs | Completeness | Contamination |
|---|---|---:|---:|
| GCF_003010675.1 | AR_0101 | 99,50% | 2,33% |

A genom completeness értéke megfelelő volt, azonban a contamination meghaladta a megengedett 2%-os határértéket.

A további kiválasztás alapját a 99 megfelelő minőségű genom képezte.

## 6. Tíz reprezentatív genom előzetes kiválasztása

A megfelelő minőségű genomok közül Greedy Farthest-First Selection algoritmussal választottunk tíz reprezentáns genomot.

Az algoritmus először a legjobb minőségű genomot választja ki, majd minden további lépésben azt a jelöltet keresi, amely a már kiválasztott genomoktól a legnagyobb minimális genetikai távolságra van.

### Előzetesen kiválasztott genomok

| Sorszám | Assembly accession | Törzs | Completeness | Contamination |
|---|---|---|---:|---:|
| 1 | GCF_001668465.2 | ABUH773 | 99,94% | 0,17% |
| 2 | GCF_003522705.1 | 10324 | 98,80% | 0,50% |
| 3 | GCF_002082785.1 | HWBA8 | 99,73% | 0,53% |
| 4 | GCF_001077555.2 | B8342 | 98,59% | 0,79% |
| 5 | GCF_000746605.1 | AB31 | 99,78% | 0,82% |
| 6 | GCF_002210065.1 | A85 | 99,61% | 0,25% |
| 7 | GCF_001261895.2 | Nincs megadva | 99,16% | 1,35% |
| 8 | GCF_003522665.1 | 9201 | 99,23% | 0,71% |
| 9 | GCF_000814345.1 | 6200 | 97,93% | 0,84% |
| 10 | GCF_002902885.1 | ABNIH28 | 98,98% | 1,58% |

### A kiválasztott genomok közötti hasonlóság

| Mutató | Eredmény |
|---|---:|
| Kiválasztott genomok | 10 |
| Egyedi genompárok | 45 |
| Minimum ANI | 97,3851% |
| Maximum ANI | 97,7604% |
| Átlagos ANI | 97,5854% |
| Minimum kölcsönös coverage | 80,12% |

A legalacsonyabb kölcsönös fragmentumlefedettség 80,12% volt.

A GCF_003522665.1 assembly több alacsonyabb coverage-értékű genompárban is szerepelt. A genom minőségi mutatói azonban megfelelőek voltak (99,23% completeness, 0,71% contamination).

A kiválasztott tíz genomot megtartottuk, mivel mindegyik megfelelt a minőségi kritériumoknak, és a kiválasztás célja a genetikai változatosság reprezentálása volt.

Az előzetes kiválasztás eredményei:

- `results/metrics/abaumannii_representative_10_provisional.tsv`
- `results/metrics/abaumannii_selected_10.txt`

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

A következő baktériumcsoportok feldolgozása ugyanezen módszertani folyamat alapján történik.

A későbbi lépések közé tartozik a szekvenciafragmentálás, a k-mer alapú reprezentáció, a train/validation/test adathalmazok kialakítása, valamint a KAN és MLP modellek tanítása és összehasonlítása.
