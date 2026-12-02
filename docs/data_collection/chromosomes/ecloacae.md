# Enterobacter cloacae – Genomadatok gyűjtése és kiválasztása

## 1. Adatforrás és genomjelöltek kiválasztása

Az adatokat az NCBI RefSeq adatbázisból gyűjtöttük az NCBI Datasets parancssori eszközével.

A lekérdezés során alkalmazott feltételek:

- Organism: Enterobacter cloacae
- Assembly level: Complete Genome
- Assembly source: RefSeq
- Lekérdezési korlát: 100 rekord

A lekérdezés eredményeként 82 egyedi genomassembly metaadatait kaptuk meg.

A rekordok között különböző subspecies megnevezések is előfordultak:

| Organizmuskategória | Rekordok száma |
|---|---:|
| Enterobacter cloacae | 71 |
| Enterobacter cloacae subsp. cloacae | 6 |
| Enterobacter cloacae subsp. dissolvens | 3 |
| Enterobacter cloacae subsp. cloacae ATCC 13047 | 1 |
| Enterobacter cloacae subsp. dissolvens SDM | 1 |
| **Összesen** | **82** |

Fő metadatafájl:

`data/metadata/ecloacae_candidates_100.tsv`

## 2. Genomok letöltése és a kromoszómák elkülönítése

A 82 genomassembly letöltését és a kromoszómaszekvenciák elkülönítését Python-program segítségével végeztük.

Mind a 82 assemblyből sikeresen kinyertük a kromoszómaszekvenciákat.

| Mutató | Eredmény |
|---|---:|
| Feldolgozott assembly | 82 |
| Sikeres kromoszóma-kinyerés | 82 |
| Sikertelen assembly | 0 |

A kinyert kromoszómaszekvenciák a következő könyvtárba kerültek:

`data/processed/chromosomes/ecloacae/`

## 3. Páronkénti genetikai hasonlóság vizsgálata – FastANI

A genomok közötti genetikai hasonlóság vizsgálatára FastANI elemzést alkalmaztunk.

Mind a 82 genomot összehasonlítottuk egymással, mindkét irányban.

Az egyedi genompárok elméleti száma:

82 × 81 / 2 = 3321

Az összes elvárt összehasonlítás rendelkezésre állt.

| Mutató | Eredmény |
|---|---:|
| Vizsgált genomok | 82 |
| Elvárt egyedi genompárok | 3321 |
| Megfigyelt egyedi genompárok | 3321 |
| Mindkét irányú összehasonlítás | 3321 |
| Hiányos genompárok | 0 |
| Önmagukkal végzett összehasonlítások | 82 |

A magas hasonlóságú genompárok azonosítására a következő feltételeket alkalmaztuk:

- ANI ≥ 99,9% mindkét irányban.
- Kölcsönös fragmentumlefedettség ≥ 95%.

Ezek alapján 52 magas hasonlóságú genompárt azonosítottunk.

### ANI-eredmények

| Mutató | Eredmény |
|---|---:|
| Minimum ANI | 85,5277% |
| Maximum ANI | 99,9990% |
| Átlagos ANI | 94,4313% |
| Medián ANI | 98,3482% |

### Hasonlósági eloszlás

| ANI-küszöb | Genompárok száma |
|---|---:|
| ≥ 99,9% | 54 |
| ≥ 99,5% | 97 |
| ≥ 99,0% | 108 |
| ≥ 98,0% | 1791 |
| ≥ 95,0% | 2166 |

Az eredmények jelentős genetikai változatosságot mutattak a vizsgált genomok között. Egyes genompárok ANI-értéke még a 90%-ot sem érte el.

A kapott eredmények alapján feltételezhető, hogy a vizsgált adathalmaz több, egymástól jelentősen eltérő genetikai csoportot tartalmaz.

Főbb eredményfájlok:

- `results/metrics/ecloacae_all_vs_all.tsv`
- `results/metrics/ecloacae_all_vs_all.tsv.matrix`
- `results/metrics/ecloacae_pairwise_summary.tsv`
- `results/metrics/ecloacae_high_similarity_pairs.tsv`
- `results/metrics/ecloacae_ani_pairs.csv`

## 4. ANI-alapú klaszterezés

A páronkénti ANI-értékek alapján genetikai távolságmátrixot készítettünk:

d = 100 - ANI

A genomok csoportosítására hierarchikus klaszterezést alkalmaztunk.

Az elemzést négy különböző ANI-küszöb mellett végeztük.

| ANI-küszöb | Klaszterek száma |
|---|---:|
| 99,9% | 65 |
| 99,5% | 49 |
| 99,0% | 45 |
| 98,0% | 8 |

A 98,0%-os küszöb mellett a legnagyobb klaszter 59 genomot tartalmazott. A további nagyobb klaszterek 12, 5 és 2 genomból álltak, míg négy genom különálló klasztert alkotott.

Az eredmények a genomok jelentős genetikai változatosságát és több elkülönülő genetikai csoport jelenlétét mutatták.

Az eredmények szemléltetésére 82 × 82-es ANI-hőtérképet készítettünk.

Eredményfájlok:

- `results/figures/ecloacae_ani_heatmap.png`
- `results/figures/ecloacae_ani_matrix.tsv`
- `results/figures/ecloacae_ani_cluster_order.tsv`
- `results/metrics/ecloacae_cluster_assignments.tsv`

## 5. Genomminőségi ellenőrzés

A genomok minőségét az NCBI metaadatokban elérhető CheckM completeness és contamination értékek alapján vizsgáltuk.

Az alkalmazott minőségi kritériumok:

- Completeness ≥ 95%
- Contamination ≤ 2%

### Eredmények

| Minőségi kategória | Genomok száma |
|---|---:|
| Megfelelő minőségű (PASS) | 63 |
| Magas contamination | 6 |
| Alacsony completeness | 7 |
| Mindkét kritériumnak nem megfelelő | 6 |
| **Nem megfelelő összesen** | **19** |

A szűrés után 63 genom felelt meg mindkét minőségi kritériumnak.

## 6. További szűrés a típus-törzzsel való ANI-összehasonlítás alapján

Az eredeti adathalmazban tapasztalt jelentős genetikai változatosság miatt további ANI-elemzést végeztünk az *Enterobacter cloacae* típus-törzséhez viszonyítva.

A referencia-genom:

- Törzs: ATCC 13047
- Assembly accession: GCF_000025565.1

A 63 megfelelő minőségű genom ANI-értékeit ehhez a referencia-genomhoz hasonlítottuk.

### Eredmények

| ANI a típus-törzshöz viszonyítva | Genomok száma |
|---|---:|
| ≥ 96% | 52 |
| 95–96% | 5 |
| < 95% | 6 |
| **Összesen** | **63** |

A 95%-os ANI-küszöb alatti hat genomot kizártuk a további, fajspecifikus reprezentánskiválasztásból.

A kizárt genomok:

| Assembly accession | Törzs | ANI |
|---|---|---:|
| GCF_004193715.1 | CZ-1 | 88,14% |
| GCF_905232455.1 | – | 87,7120% |
| GCF_905232515.1 | – | 87,6910% |
| GCF_905232525.1 | – | 87,6705% |
| GCF_905232845.1 | – | 87,6403% |
| GCF_905330775.1 | – | 87,6612% |

A kizárás egy operatív, ANI-alapú szűrési lépés volt, és nem jelent formális taxonómiai átsorolást.

Az 95–96% közötti ANI-értéket mutató öt genomot megtartottuk, de ezeket határérték közeli esetként kezeltük.

A további reprezentánskiválasztás alapját így 57 genom képezte.

Eredményfájlok:

- `results/metrics/ecloacae_type_strain_ani.tsv`
- `results/metrics/ecloacae_quality_pass_ani95.tsv`

## 7. Tíz reprezentatív genom kiválasztása

A megfelelő minőségű és a típus-törzzsel szemben legalább 95%-os ANI-értéket mutató 57 genomból Greedy Farthest-First Selection algoritmussal választottunk ki tíz reprezentáns genomot.

Az algoritmus először egy jó minőségű genomot választ ki, majd minden további lépésben azt a genomot keresi, amely a már kiválasztott genomoktól a legnagyobb minimális genetikai távolságra van.

A módszer célja a genetikai változatosság lehető legjobb reprezentálása a kiválasztott genomok között.

### Kiválasztott reprezentáns genomok

| Sorszám | Assembly accession | Törzs | Completeness | Contamination |
|---:|---|---|---:|---:|
| 1 | GCF_030406505.2 | Ecc8276_LB-HALD | 99,48% | 0,74% |
| 2 | GCF_988234435.1 | AM16-28 | 99,15% | 0,59% |
| 3 | GCF_058409265.1 | 9553 | 99,19% | 1,83% |
| 4 | GCF_053691555.1 | 20AR0121 | 98,78% | 1,44% |
| 5 | GCF_013376815.1 | DSM 30054 | 98,99% | 0,42% |
| 6 | GCF_020882213.5 | POL9 | 98,72% | 1,18% |
| 7 | GCF_058408865.1 | 6486 | 99,24% | 0,84% |
| 8 | GCF_046015535.1 | 2024HL-01377 | 98,70% | 0,67% |
| 9 | GCF_040892575.1 | STK49-C | 98,91% | 0,91% |
| 10 | GCF_058409125.1 | 8477 | 99,01% | 0,36% |

### A kiválasztott genomok közötti hasonlóság

| Mutató | Eredmény |
|---|---:|
| Kiválasztott genomok | 10 |
| Egyedi genompárok | 45 |
| Minimum ANI | 95,2554% |
| Maximum ANI | 98,4812% |
| Átlagos ANI | 97,7914% |
| Minimum kölcsönös coverage | 83,12% |

A legalacsonyabb kölcsönös lefedettség 83,12% volt.

A legalacsonyabb coverage-értékű genompárt alkotó két assembly:

- GCF_040892575.1 (STK49-C)
- GCF_053691555.1 (20AR0121)

Mindkét genom megfelelő completeness és contamination értékkel rendelkezett.

A kiválasztott tíz genomot megtartottuk, mivel mindegyik megfelelt a minőségi kritériumoknak, és a páronkénti ANI-értékük meghaladta a 95%-ot.

A coverage-értékeket kiegészítő ellenőrzési mutatóként használtuk, nem önálló kizárási kritériumként.

Eredményfájlok:

- `results/metrics/ecloacae_representative_10_provisional.tsv`
- `results/metrics/ecloacae_selected_10.txt`

## 8. A feldolgozás során használt Python-programok

| Program | Feladat |
|---|---|
| `download_and_extract_chromosomes.py` | Genomok letöltése és kromoszómák elkülönítése |
| `analyze_pairwise_ani.py` | Páronkénti ANI-elemzés |
| `analyze_ani_matrix.py` | ANI-statisztikák kiszámítása |
| `plot_ani_heatmap.py` | ANI-hőtérkép készítése |
| `cluster_ani.py` | Hierarchikus klaszterezés |
| `select_representative_genomes.py` | Reprezentáns genomok kiválasztása |

## 9. Következő lépések

A hét kórokozó reprezentáns genomjainak kiválasztását követően a következő munkafázis a szekvenciák további feldolgozása.

A tervezett lépések:

- Kromoszómaszekvenciák fragmentálása.
- K-mer alapú szekvenciareprezentáció kialakítása.
- A tanító, validációs és tesztadatbázisok összeállítása.
- A KAN és a hagyományos MLP neurális hálók tanítása.
- A modellek teljesítményének összehasonlítása genomikai szekvenciaosztályozási feladatban.
