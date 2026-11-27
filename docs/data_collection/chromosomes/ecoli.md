
# Escherichia coli – kromoszóma-adatgyűjtés

**Adatforrás:** NCBI RefSeq  
**Adatgyűjtés állapota:** Előzetes reprezentatív genomkiválasztás elkészült  
**Dátum:** 2026. november

## 1. A vizsgálat célja

A projekt célja olyan gépi tanulási modell kidolgozása, amely rövid DNS-szekvencia-fragmentumok alapján képes megállapítani, hogy azok milyen típusú genetikai elemből származnak.

Az egyik vizsgált osztályt a baktériumkromoszómák alkotják. Ehhez az *Escherichia coli* az elsőként feldolgozott baktériumfaj.

A kiválasztott genomok a későbbi adat-előfeldolgozás és gépi tanulási modellezés alapjául szolgálnak.

## 2. Adatforrás és genomjelöltek kiválasztása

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

**Fontos módszertani megjegyzés:** a `--limit 100` paraméter az első 100 visszaadott rekord lekérdezését korlátozza. Ez nem véletlenszerű mintavétel. A 100 genom egy előzetes jelölthalmazt alkot, és nem tekinthető az *E. coli* teljes genetikai változatosságát reprezentáló mintának.

A metaadatok JSONL- és TSV-formátumban kerültek mentésre.

Főbb fájlok:

- `data/metadata/ecoli_candidates_100.jsonl`
- `data/metadata/ecoli_candidates_100.tsv`
- `data/metadata/ecoli_accessions_100.txt`

## 3. Genomok letöltése és a kromoszómák elkülönítése

A teljes assemblyk letöltése során az NCBI által biztosított szekvenciajelentéseket is felhasználtuk.

Egy bakteriális assembly tartalmazhat kromoszómát és plazmidokat is. Mivel a projektben ezek külön osztályokat képviselnek, szükséges volt a különválasztásuk.

A `sequence_report.jsonl` információi alapján a kromoszómákat elkülönítettük a plazmidszekvenciáktól.

A feldolgozáshoz az alábbi Python-programokat készítettük:

- `scripts/download/download_and_extract_chromosomes.py`
- `scripts/preprocessing/extract_chromosomes.py`

A 100 assemblyből kinyert kromoszómaszekvenciákat külön FASTA-fájlokban tároltuk.

Az eredeti letöltött assemblyk és FASTA-fájlok helyi adatmappában maradnak; a GitHub repositoryban a feldolgozó programok, metaadatok és eredmények kerülnek megőrzésre.

## 4. Genetikai hasonlóság vizsgálata – FastANI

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

## 5. ANI-alapú klaszterezés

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

A klaszterezés feltáró elemzésként szolgált. A klaszterazonosítók nem jelentenek önmagukban biológiailag igazolt leszármazási csoportokat.

## 6. Genomminőségi ellenőrzés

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

Két genom magas szennyezettségi értéket mutatott, egynél pedig hiányoztak a szükséges minőségi adatok.

A három külön kezelendő genom:

- GCF_000967155.2 – hiányzó minőségi adatok
- GCF_001721525.1 – 2,16% contamination
- GCF_001900355.1 – 10,92% contamination

A 97 megfelelő minőségű genom alkotta a további kiválasztás alapját.

## 7. Tíz reprezentatív genom előzetes kiválasztása

A megfelelő minőségű jelöltek közül Greedy Farthest-First Selection algoritmussal választottunk tíz genomot.

A módszer először a legjobb minőségű genomot választja ki, majd minden további lépésben azt a jelöltet keresi, amelynek a legnagyobb a minimális genetikai távolsága a már kiválasztott genomoktól.

A kiválasztás során a páronkénti átlagos ANI-értékeket használtuk.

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

A tíz genom különböző BioSample- és BioProject-azonosítóval rendelkezik, és a 99,5%-os ANI-klaszterezésben is tíz különböző klaszterhez tartoznak.

### A kiválasztott genomok páronkénti hasonlósága

A tíz genom között összesen 45 egyedi genompár található.

| Mutató | Eredmény |
|---|---:|
| Átlagos ANI | 97,1330% |
| Medián ANI | 97,0751% |
| Minimum ANI | 96,4758% |
| Maximum ANI | 98,2946% |
| Átlagos kölcsönös fragmentumlefedettség | 81,08% |
| Medián kölcsönös fragmentumlefedettség | 80,95% |
| Minimális kölcsönös fragmentumlefedettség | 75,14% |
| Maximális kölcsönös fragmentumlefedettség | 87,78% |

A kiválasztott genompárok mindegyikénél rendelkezésre állt mindkét irányú összehasonlítás.

A tízes kiválasztás egyelőre előzetes. A genetikai távolságok és fragmentumlefedettségek megfelelő értelmezése, valamint a kiválasztási stratégia további ellenőrzése még szükséges.

## 8. Ellenőrzés és eredmények tárolása

A tíz kiválasztott kromoszómaszekvenciát külön könyvtárba másoltuk:

`data/processed/selected/ecoli_provisional/`

Az ellenőrző összegeket SHA256 algoritmussal számítottuk ki.

A tíz FASTA-fájl mindegyike sikeresen átment az ellenőrzésen.

Ellenőrző fájl:

`results/metrics/ecoli_selected_10_sha256.txt`

A kiválasztási eredmények további fájljai:

- `results/metrics/ecoli_selected_10.txt`
- `results/metrics/ecoli_representative_10_provisional.tsv`
- `results/metrics/ecoli_selected_10_pairwise_check.tsv`

## 9. A feldolgozás során létrehozott Python-programok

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

A kromoszóma-adatgyűjtés mellett külön megkezdjük a plazmidok (PLSDB2) és bakteriofágok (PhageScope) gyűjtését.

A későbbi feldolgozási lépések közé tartozik a szekvenciafragmentálás, a k-mer alapú reprezentáció, a train/validation/test adathalmazok kialakítása, valamint a KAN és MLP modellek tanítása és összehasonlítása.
