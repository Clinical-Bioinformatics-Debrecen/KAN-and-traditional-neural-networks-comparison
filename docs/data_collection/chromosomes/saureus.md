
# Staphylococcus aureus – Genomadatok gyűjtése és kiválasztása

## 1. Áttekintés

Ez a dokumentum a *Staphylococcus aureus* genomadatainak gyűjtését, a kromoszómaszekvenciák elkülönítését, a genomok minőségi ellenőrzését, a genetikai hasonlóság vizsgálatát és a reprezentatív genomok kiválasztását mutatja be.

A cél 100 genomassembly feldolgozása és 10 megfelelő minőségű, genetikailag változatos reprezentáns genom előzetes kiválasztása volt.

## 2. Adatforrás és genomjelöltek kiválasztása

Az adatokat az NCBI RefSeq adatbázisból gyűjtöttük az NCBI Datasets segítségével.

Alkalmazott feltételek:

- Organism: Staphylococcus aureus
- Assembly level: Complete Genome
- Lekérdezési korlát: 100 rekord

Összesen 100 genomassembly metaadatait gyűjtöttük össze.

A metaadatok TSV-formátumban kerültek feldolgozásra.

Fő fájl:

`data/metadata/saureus_candidates_100.tsv`

## 3. Genomok letöltése és a kromoszómák elkülönítése

Az assemblyk letöltését és a kromoszómaszekvenciák elkülönítését Python-programmal végeztük.

A feldolgozás során mind a 100 genomból sikeresen egy-egy kromoszómaszekvenciát nyertünk ki.

Alkalmazott program:

`scripts/download/download_and_extract_chromosomes.py`

## 4. Genetikai hasonlóság vizsgálata – FastANI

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
| Átlagos ANI | 98,7202% |
| Medián ANI | 98,8984% |
| Minimum ANI | 97,2412% |
| Maximum ANI | 99,9998% |

### Hasonlósági eloszlás

| ANI-küszöb | Genompárok száma |
|---|---:|
| ≥ 99,9% | 387 |
| ≥ 99,5% | 816 |
| ≥ 99,0% | 1574 |
| ≥ 98,0% | 3741 |
| ≥ 95,0% | 4950 |

A magas hasonlóságú genomok előzetes azonosítására az alábbi feltételeket alkalmaztuk:

- ANI legalább 99,9% mindkét összehasonlítási irányban;
- minimális kölcsönös fragmentumlefedettség legalább 95%.

## 5. ANI-alapú klaszterezés

A páronkénti ANI-értékekből genetikai távolságmátrixot készítettünk:

d = 100 - ANI

A genomok csoportosítására hierarchikus klaszterezést alkalmaztunk.

A különböző ANI-küszöbök mellett kapott eredmények:

| ANI-küszöb | Klaszterek száma |
|---|---:|
| 99,9% | 43 |
| 99,5% | 18 |
| 99,0% | 12 |
| 98,0% | 4 |

A 99,5%-os küszöb mellett 18 klaszter jött létre. A legnagyobb klaszter 34, a második legnagyobb 19 genomot tartalmazott.

A klaszterezés szemléltetésére 100 × 100-as ANI-hőtérképet készítettünk.

Főbb eredményfájlok:

- `results/figures/saureus_ani_heatmap.png`
- `results/figures/saureus_ani_matrix.tsv`
- `results/metrics/saureus_cluster_assignments.tsv`

## 6. Genomminőségi ellenőrzés

A genomok minőségét az NCBI metaadatokban elérhető CheckM completeness és contamination értékek alapján vizsgáltuk.

Alkalmazott minőségi kritériumok:

- Completeness ≥ 95%
- Contamination ≤ 2%

### Eredmények

| Mutató | Eredmény |
|---|---:|
| Összes genom | 100 |
| Mindkét kritériumnak megfelelő genom | 98 |
| Nem megfelelő genom | 2 |

A két kizárt genom:

| Assembly accession | Completeness | Contamination |
|---|---:|---:|
| GCF_001046095.2 | 98,47% | 2,04% |
| GCF_001558795.2 | 98,75% | 2,01% |

Mindkét genom a megengedettnél magasabb contamination értéket mutatott.

A további reprezentáns-kiválasztás alapját a 98 megfelelő minőségű genom képezte.

## 7. Tíz reprezentatív genom előzetes kiválasztása

A megfelelő minőségű genomok közül Greedy Farthest-First Selection algoritmussal választottunk tíz reprezentáns genomot.

Az algoritmus először a legjobb minőségű genomot választja ki, majd minden további lépésben azt a jelöltet keresi, amely a már kiválasztott genomoktól a legnagyobb minimális genetikai távolságra van.

### Előzetesen kiválasztott genomok

| Sorszám | Assembly accession | Törzs | Completeness | Contamination |
|---|---|---|---:|---:|
| 1 | GCF_001887075.1 | LA-MRSA ST398 | 98,90% | 0,39% |
| 2 | GCF_001717645.1 | 5118.N | 97,99% | 0,39% |
| 3 | GCF_001307235.1 | JS395 | 96,03% | 0,89% |
| 4 | GCF_001018845.2 | FDAARGOS_21 | 98,68% | 0,51% |
| 5 | GCF_001018835.2 | FDAARGOS_19 | 98,82% | 0,39% |
| 6 | GCF_000953255.1 | ILRI_Eymole1/1 | 96,23% | 0,57% |
| 7 | GCF_001880265.1 | SA40TW | 97,26% | 0,39% |
| 8 | GCF_001640905.1 | NCCP14558 | 96,75% | 0,39% |
| 9 | GCF_001298325.2 | BA01611 | 98,14% | 0,61% |
| 10 | GCF_001611385.1 | ST20130943 | 98,33% | 0,39% |

### A kiválasztott genomok közötti hasonlóság

| Mutató | Eredmény |
|---|---:|
| Kiválasztott genomok | 10 |
| Egyedi genompárok | 45 |
| Minimum ANI | 97,3417% |
| Maximum ANI | 98,8879% |
| Átlagos ANI | 97,8991% |
| Minimum kölcsönös coverage | 88,02% |

A kiválasztott genomok között megőriztük a genetikai változatosságot. A legalacsonyabb kölcsönös coverage érték két kiválasztott genom összehasonlításakor jelentkezett; ez további genomösszetételbeli eltérések vizsgálatát indokolhatja.

Az előzetes kiválasztás eredményei:

- `results/metrics/saureus_representative_10_provisional.tsv`
- `results/metrics/saureus_selected_10.txt`

## 8. A feldolgozás során használt Python-programok

| Program | Feladat |
|---|---|
| `download_and_extract_chromosomes.py` | Genomok letöltése és kromoszómák elkülönítése |
| `analyze_pairwise_ani.py` | Kétirányú ANI-elemzés |
| `analyze_ani_matrix.py` | ANI-statisztikák |
| `cluster_ani.py` | Hierarchikus klaszterezés |
| `plot_ani_heatmap.py` | ANI-hőtérkép készítése |
| `select_representative_genomes.py` | Reprezentáns genomok kiválasztása |

## 9. Következő lépések

A következő baktériumcsoportok feldolgozása ugyanezen módszertani folyamat alapján történik.

A későbbi lépések közé tartozik a kromoszóma- és plazmidszekvenciák feldolgozása, a szekvenciafragmentálás, a k-mer alapú reprezentáció, majd a train/validation/test adathalmazok kialakítása és a KAN, illetve MLP modellek összehasonlítása.
