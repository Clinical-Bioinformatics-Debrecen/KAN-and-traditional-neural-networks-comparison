## Központi adatgyűjtési workflow

Az adatgyűjtési lépések központi belépési pontja:

```bash
python3 scripts/run_data_collection.py
```

A futtatót mindig a repository gyökérkönyvtárából kell indítani. A script a kromoszóma-, plazmid- és bakteriofág-adatok előállításának lépéseit egyetlen sorrendezett workflow-ba szervezi. Ellenőrzi a szükséges bemeneti fájlokat és a lépések kimeneteit, naplózza a végrehajtást, hiba esetén leáll, és eltárolja a sikertelen lépés azonosítóját.

### Használat

A workflow lépéseinek és azonosítóinak listázása:

```bash
python3 scripts/run_data_collection.py --list-steps
```

Előfeltételek ellenőrzése fájlmódosítás és letöltés nélkül:

```bash
python3 scripts/run_data_collection.py --check
```

Tervezett lépések megjelenítése végrehajtás nélkül:

```bash
python3 scripts/run_data_collection.py --dry-run
```

Normál futtatás:

```bash
python3 scripts/run_data_collection.py
```

A hiányzó hálózati/letöltési lépések csak kifejezett engedéllyel indulnak el:

```bash
python3 scripts/run_data_collection.py --include-downloads
```

A már meglévő, megfelelő kimenetekkel rendelkező lépéseket a futtató kihagyja. A `--include-downloads` önmagában nem kényszeríti ki a már elkészült adatok újbóli letöltését.

### Folytatás hiba után

A futtató hiba esetén leáll, és elmenti a hibás lépést. A legutóbbi állapot a `logs/data_collection/workflow_status.json` fájlban, a részletes konzolkimenet pedig az időbélyeggel ellátott `logs/data_collection/workflow_YYYYMMDD_HHMMSS.log` naplóban található.

Az állapotfájl `failed_step` mezője megadja, melyik lépésnél állt le a workflow. A hiba kijavítása után a futtatás ettől a lépéstől folytatható. Például:

```bash
python3 scripts/run_data_collection.py --from-step phage-select
```

Ha a folytatáshoz hálózati letöltés is szükséges:

```bash
python3 scripts/run_data_collection.py --from-step phage-download --include-downloads
```

A `--from-step` előtti lépések nem futnak le újra. A kiválasztott lépés újraindul, a későbbi, már meglévő kimenetekkel rendelkező lépések pedig ellenőrzésüknek megfelelően kihagyhatók. Ha a kiválasztott kezdőlépéshez olyan bemenet hiányzik, amelyet egy korábbi, kihagyott lépés állítana elő, az előzetes ellenőrzés ezt hibaként jelzi, és megadja, melyik korábbi lépéstől kell folytatni.

A `--force` minden, a megadott kezdőlépéstől következő lépés újbóli végrehajtását kényszeríti ki (ha nincs megadva `--from-step`, akkor a workflow elejétől). Csak tudatos újrafuttatáskor használandó, mert felülírhatja a meglévő kimeneteket. A hálózati lépések védelme miatt a `--include-downloads` kapcsolóval együtt engedélyezett.

### A workflow fő lépései

1. **Kromoszómák:** a hét célfaj assembly-hozzáférési listája alapján az NCBI Datasets CLI letölti az assemblyket, majd a script kinyeri a kromoszómákat. A kiválasztott assemblyk kromoszóma-FASTA állományait a `results/metrics/{species}_representative_10_provisional.tsv` fájlok alapján egyesíti a `combine_selected_chromosomes.py`. Kimenetek: `data/processed/chromosomes/chromosomes_70.fasta` és `data/metadata/chromosomes/chromosomes_70_manifest.tsv`.
2. **Plazmidok:** a `data/metadata/plasmids/plasmid_representatives_10_provisional.tsv` állományban szereplő 70 reprezentáns szekvenciát az NCBI EFetch szolgáltatásból tölti le, és a PLSDB-ben megadott hosszúságokkal ellenőrzi. Kimenetek: `data/processed/plasmids/plasmids_70.fasta` és `data/metadata/plasmids/plasmid_fasta_download_manifest.tsv`.
3. **Fágjelöltek előkészítése:** a PhageScope metaadatok szűrése a hét célfajra, deduplikálás, több célgazdához rendelt azonosítók elkülönítése, majd fajonként legfeljebb tíz reprezentáns kiválasztása.
4. **vOTU-kapcsolás és letöltési manifest:** a kiválasztott reprezentánsokat a `phagescope_votu_members.tsv.gz` táblázathoz kapcsolja. A `prepare_phage_download_manifest.py` a `phage_representatives_votu_mapping.tsv` állományból készíti a 70 egyedi fágot tartalmazó `phage_download_manifest.tsv` fájlt. A vOTU-kapcsolás több forrássort is megőrizhet ugyanahhoz az accessionhöz; a manifestben az egyedi fágazonosítók egy sorban, az egyedi források pontosvesszővel elválasztva szerepelnek. A `--check` mód újraírás nélkül összehasonlítja az előállítható és a meglévő manifestet.
5. **Fág-FASTA-k letöltése és egyesítése:** a fágletöltő a manifest alapján egyedi FASTA-fájlokat helyez el a `data/raw/phages/fasta/` könyvtárban. A `scripts/download/combine_selected_phages.py` ezután minden manifestrekordhoz megkeresi a megfelelő egyedi FASTA-fájlt, ellenőrzi az egyetlen szekvenciarekord meglétét, az accessiont, a nukleotidszekvencia karaktereit és a manifestben szereplő szekvenciahosszt. A validált szekvenciákat a manifest sorrendjében fűzi össze a `data/processed/phages/phages_70.fasta` állományba. A `--check` mód nem módosít fájlokat: a 70 egyedi FASTA-t a manifesttel, valamint a már meglévő kombinált FASTA-t a forrásfájlok szekvenciáival hasonlítja össze.
6. **Közös metadata:** a `prepare_combined_metadata.py` ellenőrzi, hogy mindhárom adatosztályból 70 FASTA-rekord áll rendelkezésre, majd betölti a három manifestet és a fágok vOTU-hozzárendeléseit. Ellenőrzi a 210 mintaazonosító egyediségét, és létrehozza a `data/metadata/combined_sequence_manifest.tsv` fájlt. Ez a lépés még nem készít train/test felosztást.

### Külső adatfájlok és előzetes bemenetek

A kromoszóma-letöltéshez a hét faj accession listája, az összefűzéshez pedig a hét `*_representative_10_provisional.tsv` fájl szükséges. A plazmidletöltés bemenete a `data/metadata/plasmids/plasmid_representatives_10_provisional.tsv`. Ezek verziókezelt projektbemenetek.

A fágfeldolgozáshoz két külső PhageScope-adatfájl szükséges. Ezeket a repository nem tartalmazza, és a workflow nem tölti le automatikusan:

- `data/raw/phages/all_phage_meta_data_v2.tsv`
- `data/raw/phages/phagescope_votu_members.tsv.gz`

A projektben ellenőrzött SHA-256 értékek:

- `all_phage_meta_data_v2.tsv`: `af72a4d6eabbb886eaafcc1dd1b15509e3ac4e8097e5239a0d87584735920430`
- `phagescope_votu_members.tsv.gz`: `ac82c4b72222a73a704e0c332455e2a122cd7a381a2332ca65f4ff0d3d3f6200`

Az adatbázis hivatalos oldala: https://phagescope.deepomics.org/

A hash-eltérés eltérő adatállományt vagy adatsnapshotot jelezhet, ezért reprodukcióhoz az ellenőrzött projektadatokat kell használni.

### Szükséges külső függőségek

- A kromoszóma-assemblyk letöltéséhez az NCBI **Datasets CLI** (`datasets` parancs) szükséges. A workflow ezt a parancsot ellenőrzi, mielőtt egy hiányzó kromoszóma-letöltési lépést elindítana.
- A PhageAgent-alapú fágletöltőnek szüksége van a `httpx2` és `mcp` Python-csomagokra, valamint a `PHAGEAGENT_MCP_TOKEN` környezeti változóra. Ezeket a fágletöltési lépés tényleges végrehajtása előtt ellenőrzi a workflow.
- A többi felsorolt adatfeldolgozó lépés Python standard library modulokra épül.

A már meglévő és teljes kimenetek ellenőrzése nem igényli a letöltő eszközök vagy a PhageAgent-token használatát, amennyiben az érintett letöltési lépések kihagyhatók.

### Naplók és állapot

- Legutóbbi workflow-állapot: `logs/data_collection/workflow_status.json`
- Időbélyeges futási naplók: `logs/data_collection/workflow_YYYYMMDD_HHMMSS.log`

Az állapotfájl tartalmazza a futás státuszát és az egyes lépések eredményét (`skipped`, `completed`, `failed`, `blocked` vagy `preflight_failed`). Hiba esetén a `failed_step` mező segít meghatározni a folytatás kezdőpontját.
