# Klebsiella pneumoniae – Genomadatok gyűjtése és kiválasztása

## 1. Adatforrás és genomjelöltek kiválasztása

Az adatokat az NCBI RefSeq adatbázisból gyűjtöttük az NCBI Datasets parancssori eszközével.

Alkalmazott feltételek:

- Organism: Klebsiella pneumoniae
- Assembly level: Complete Genome
- Assembly source: RefSeq
- Lekérdezési korlát: 100 rekord

Összesen 100 egyedi genomassembly metaadatait gyűjtöttük össze.

A metaadatok TSV-formátumban kerültek feldolgozásra.

Fő fájl:

`data/metadata/kpneumoniae_candidates_100.tsv`

## 2. Genomok letöltése és a kromoszómák elkülönítése

A 100 genomassembly letöltését és a kromoszómaszekvenciák elkülönítését Python-programmal végeztük.

A feldolgozás során mind a 100 assemblyből sikeresen kinyertük a kromoszómaszekvenciákat.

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
| Átlagos ANI | 99,1572% |
| Medián ANI | 99,0617% |
| Minimum ANI | 97,9852% |
| Maximum ANI | 100,0000% |

### Hasonlósági eloszlás

| ANI-küszöb | Genompárok száma |
|---|---:|
| ≥ 99,9% | 322 |
| ≥ 99,5% | 831 |
| ≥ 99,0% | 3883 |
| ≥ 98,0% | 4947 |
| ≥ 95,0% | 4950 |

A magas hasonlóságú genomok előzetes azonosítására az alábbi feltételeket alkalmaztuk:

- ANI legalább 99,9% mindkét összehasonlítási irányban;
- minimális kölcsönös fragmentumlefedettség legalább 95%.

Ezekkel a feltételekkel 304 genompárt azonosítottunk.

Főbb eredményfájlok:

- `results/metrics/kpneumoniae_all_vs_all.tsv`
- `results/metrics/kpneumoniae_all_vs_all.tsv.matrix`
- `results/metrics/kpneumoniae_pairwise_summary.tsv`
- `results/metrics/kpneumoniae_high_similarity_pairs.tsv`
- `results/metrics/kpneumoniae_ani_pairs.csv`

## 4. ANI-alapú klaszterezés

A páronkénti ANI-értékekből genetikai távolságmátrixot készítettünk:

d = 100 - ANI

A genomok csoportosítására hierarchikus klaszterezést alkalmaztunk.

A különböző ANI-küszöbök mellett kapott eredmények:

| ANI-küszöb | Klaszterek száma |
|---|---:|
| 99,9% | 41 |
| 99,5% | 25 |
| 99,0% | 3 |
| 98,0% | 1 |

A 99,5%-os küszöb mellett 25 klaszter jött létre. A legnagyobb klaszter 35, a második legnagyobb 18, a harmadik pedig 8 genomot tartalmazott.

A 99,0%-os küszöb mellett már 98 genom egyetlen klaszterbe került, míg a 98,0%-os küszöbnél mind a 100 genom egy klasztert alkotott.

Az eredmények szemléltetésére 100 × 100-as ANI-hőtérképet készítettünk.

Eredményfájlok:

- `results/figures/kpneumoniae_ani_heatmap.png`
- `results/figures/kpneumoniae_ani_matrix.tsv`
- `results/figures/kpneumoniae_ani_cluster_order.tsv`
- `results/metrics/kpneumoniae_cluster_assignments.tsv`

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
| GCF_000764615.1 | PMK1 | 98,25% | 2,62% |

A genom completeness értéke megfelelő volt, azonban a contamination meghaladta a megengedett 2%-os határértéket.

A további kiválasztás alapját a 99 megfelelő minőségű genom képezte.

## 6. Tíz reprezentatív genom előzetes kiválasztása

A megfelelő minőségű genomok közül Greedy Farthest-First Selection algoritmussal választottunk tíz reprezentáns genomot.

Az algoritmus először a legjobb minőségű genomot választja ki, majd minden további lépésben azt a jelöltet keresi, amely a már kiválasztott genomoktól a legnagyobb minimális genetikai távolságra van.

### Előzetesen kiválasztott genomok

| Sorszám | Assembly accession | Törzs | Completeness | Contamination |
|---|---|---|---:|---:|
| 1 | GCF_001185665.2 | MGH83 | 99,27% | 1,86% |
| 2 | GCF_001704235.1 | DHQP1002001 | 97,30% | 1,43% |
| 3 | GCF_001902515.1 | Kp_Goe_71070 | 98,42% | 0,67% |
| 4 | GCF_002180315.1 | AR_0143 | 99,08% | 1,04% |
| 5 | GCF_000968155.1 | Kp52.145 | 97,98% | 0,45% |
| 6 | GCF_001663435.1 | Kpn223 | 98,46% | 0,84% |
| 7 | GCF_001663455.1 | Kpn555 | 98,29% | 0,86% |
| 8 | GCF_001741665.1 | UCLAOXA232KP | 98,55% | 1,57% |
| 9 | GCF_001708225.1 | ED23 | 98,88% | 0,33% |
| 10 | GCF_001456135.1 | CAV1193 | 98,49% | 0,84% |

### A kiválasztott genomok közötti hasonlóság

| Mutató | Eredmény |
|---|---:|
| Kiválasztott genomok | 10 |
| Egyedi genompárok | 45 |
| Minimum ANI | 97,9940% |
| Maximum ANI | 99,0284% |
| Átlagos ANI | 98,7816% |
| Minimum kölcsönös coverage | 86,03% |

A legalacsonyabb kölcsönös fragmentumlefedettség a GCF_001704235.1 és a GCF_001902515.1 genomok összehasonlításakor jelentkezett.

A két genom megfelelő minőségi mutatókkal rendelkezett, és a 99,5%-os ANI-klaszterezés során különböző klaszterekbe kerültek. Mindkettőt megtartottuk a reprezentánsok között a genetikai változatosság megőrzése érdekében.

Az előzetes kiválasztás eredményei:

- `results/metrics/kpneumoniae_representative_10_provisional.tsv`
- `results/metrics/kpneumoniae_selected_10.txt`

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
