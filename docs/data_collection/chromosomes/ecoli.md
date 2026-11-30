
# Escherichia coli – kromoszóma-adatgyűjtés

**Adatforrás:** NCBI RefSeq  

## 1. Adatforrás és genomjelöltek kiválasztása

Az adatokat az NCBI RefSeq adatbázisból gyűjtöttük.

Adatforrás:
https://www.ncbi.nlm.nih.gov/refseq/

Az NCBI Datasets parancssori eszközével az alábbi feltételekkel kérdeztük le a genomokat:

- Organism: Escherichia coli
- Assembly level: Complete Genome
- Assembly source: RefSeq
- Lekérdezési korlát: 100 rekord

Az alkalmazott parancs:

```bash
datasets summary genome taxon "Escherichia coli" \
    --assembly-level complete \
    --assembly-source RefSeq \
    --limit 100 \
    --as-json-lines
```

Összesen 100 genom-assembly metaadatait gyűjtöttük össze.

**Fontos módszertani megjegyzés:** a `--limit 100` paraméter az első 100 visszaadott rekord lekérdezését korlátozza. 

A metaadatok TSV-formátumban kerültek feltöltésre.

Főbb fájlok:

- `data/metadata/ecoli_candidates_100.tsv`

## 2. Genomok letöltése és a kromoszómák elkülönítése

Egy bakteriális assembly tartalmazhat kromoszómát és plazmidokat is. Mivel a projektben ezek külön osztályokat képviselnek, szükséges volt a különválasztásuk.

A feldolgozáshoz az alábbi Python-programokat készítettük:

- `scripts/download/download_and_extract_chromosomes.py`
- `scripts/preprocessing/extract_chromosomes.py`

A 100 assemblyből kinyert kromoszómaszekvenciákat külön FASTA-fájlokban tároltuk.

## 3. Genetikai hasonlóság vizsgálata – FastANI

A genomok közötti genetikai hasonlóságot FastANI segítségével vizsgáltuk.

A FastANI az Average Nucleotide Identity (ANI) értéket becsüli a két genom összehasonlítható szekvenciafragmentumai alapján.

100 genom esetén:

100 × 99 / 2 = 4950 egyedi genompár hasonlítható össze.

Az elemzés eredményei:

| Mutató | Eredmény |
|---|---:|
| Vizsgált genomok | 100 |
| Egyedi genompárok | 4950 |
| Átlagos ANI | 97,6479% |
| Medián ANI | 97,4933% |
| Minimum ANI | 96,3381% |
| Maximum ANI | 100,0000% |

Az eredmények alapján több, egymáshoz nagyon hasonló genomot is azonosítottunk.

A magas hasonlóságú párok előzetes keresési kritériumai:

- ANI legalább 99,9% mindkét összehasonlítási irányban;
- minimális, kölcsönös fragmentumleképezési arány legalább 95%.

Ezekkel a feltételekkel 105 genompárt azonosítottunk.

A FastANI-eredmények:
- `results/metrics/ecoli_all_vs_all.tsv`
- `results/metrics/ecoli_all_vs_all.tsv.matrix`
- `results/metrics/ecoli_pairwise_summary.tsv`
- `results/metrics/ecoli_high_similarity_pairs.tsv`

## 4. ANI-alapú klaszterezés

A páronkénti ANI-értékekből genetikai távolságmátrixot készítettünk:

d = 100 - ANI

A genomok csoportosítására hierarchikus klaszterezést alkalmaztunk, average linkage módszerrel.

A különböző ANI-küszöbök mellett kapott eredmények:

| ANI-küszöb | Klaszterek száma |
|---|---:|
| 99,9% | 66 |
| 99,5% | 42 |
| 99,0% | 28 |
| 98,0% | 7 |

A 99,5%-os küszöb mellett létrejött 42 klaszter alapján vizsgáltuk a genomok redundanciáját.

A klaszterezés szemléltetésére 100 × 100-as ANI-hőtérképet és dendrogramot készítettünk.

Eredményfájlok:

- `results/figures/ecoli_ani_heatmap.png`
- `results/figures/ecoli_ani_matrix.tsv`
- `results/figures/ecoli_ani_cluster_order.tsv`
- `results/metrics/ecoli_cluster_assignments.tsv`

## 5. Genomminőségi ellenőrzés

A genomok minőségét az NCBI metaadatokban elérhető CheckM completeness és contamination értékek alapján vizsgáltuk.

Előzetes minőségi kritériumok:

- Completeness >= 95%
- Contamination <= 2%

Eredmények:

| Mutató | Eredmény |
|---|---:|
| Összes genom | 100 |
| Completeness átlaga | 98,83% |
| Minimális completeness | 95,98% |
| Contamination átlaga | 0,59% |
| Maximális contamination | 10,92% |
| Legalább 95%-os completeness | 99 |
| Legfeljebb 2%-os contamination | 97 |
| Mindkét kritériumnak megfelelt | 97 |

Két genom magas szennyezettségi értéket mutatott, egynél pedig hiányoztak a szükséges minőségi adatok. A 97 megfelelő minőségű genom alkotta a további kiválasztás alapját.

## 6. Tíz reprezentatív genom előzetes kiválasztása

A megfelelő minőségű jelöltek közül Greedy Farthest-First Selection algoritmussal választottunk tíz genomot.

A módszer először a legjobb minőségű genomot választja ki, majd minden további lépésben azt a jelöltet keresi, amelynek a legnagyobb a minimális genetikai távolsága a már kiválasztott genomoktól.

A genomminőség a kiválasztás kezdeti genomjának meghatározásában, valamint azonos távolság esetén a jelöltek rangsorolásában kapott szerepet.

Az előzetesen kiválasztott genomok:

| Sorszám | Assembly accession | Törzs |
|---:|---|---|
| 1 | GCF_001886895.1 | FORC_029 |
| 2 | GCF_001280405.1 | SF-173 |
| 3 | GCF_000784925.1 | ECONIH1 |
| 4 | GCF_001677475.2 | 06-00048 |
| 5 | GCF_000599705.1 | ST2747 |
| 6 | GCF_001806265.1 | NADC 5570/86-24/6565 |
| 7 | GCF_001420955.1 | 2009C-3133 |
| 8 | GCF_001886755.1 | MRSN346595 |
| 9 | GCF_001900315.1 | C4 |
| 10 | GCF_000931565.1 | MNCRE44 |

## 8. A feldolgozás során létrehozott Python-programok

| Program | Feladat |
|---|---|
| `download_and_extract_chromosomes.py` | Assemblyk letöltése és feldolgozása |
| `extract_chromosomes.py` | Kromoszómák elkülönítése |
| `analyze_ani_matrix.py` | ANI-statisztikák |
| `analyze_pairwise_ani.py` | Páronkénti ANI-elemzés |
| `plot_ani_heatmap.py` | ANI-hőtérkép készítése |
| `cluster_ani.py` | Hierarchikus klaszterezés |
| `check_genome_quality.py` | Genomminőségi mutatók ellenőrzése |
| `screen_genome_quality.py` | Minőségi szűrés |
| `prepare_genome_selection.py` | Kiválasztási táblázat készítése |
| `select_representative_genomes.py` | Reprezentatív genomok előzetes kiválasztása |

## 10. Következő lépések

Az *E. coli* feldolgozása után ugyanezt a módszertani folyamatot alkalmazzuk a további hat baktériumcsoportnál:

1. Enterococcus faecium
2. Staphylococcus aureus
3. Klebsiella pneumoniae
4. Acinetobacter baumannii
5. Pseudomonas aeruginosa
6. Enterobacter spp.

A cél baktériumcsoportonként tíz megfelelő minőségű és kellően változatos genom kiválasztása.
A későbbi feldolgozási lépések közé tartozik a szekvenciafragmentálás, a k-mer alapú reprezentáció, a train/validation/test adathalmazok kialakítása, valamint a KAN és MLP modellek tanítása és összehasonlítása.
