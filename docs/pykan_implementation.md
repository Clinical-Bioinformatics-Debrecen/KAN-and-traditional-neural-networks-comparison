# PyKAN implementáció és a végleges modellek összehasonlítása

## Célkitűzés

A projekt három modellcsalád teljesítményét hasonlítja össze genomiális szekvenciák osztályozásában: a többrétegű perceptront (Multilayer Perceptron, MLP), az Efficient-KAN-t és az eredeti PyKAN-t. A vizsgálat három szekvenciaosztályra terjed ki: kromoszómákra, plazmidokra és bakteriofágokra.

A modellek bemeneti reprezentációját normalizált k-mer gyakorisági vektorok alkotják, ahol a k értéke 3, 4, 5, 6 és 7.

## Adatok és kiértékelés

Valamennyi modell ugyanazokat a jellemzőmátrixokat és adathalmaz-felosztásokat használta.

| Adathalmaz-rész | Fragmensszám |
|---|---:|
| Illesztéshez használt tanítóhalmaz (Fit-train) | 4 947 |
| Validációs halmaz | 1 233 |
| Független teszthalmaz | 1 143 |

A független teszthalmaz osztályonként 381 fragmenst tartalmaz. A genetikai csoportok szerinti elkülönítést ellenőriztük: a tanító- és validációs halmazban összesen 152, míg a teszthalmazban 40 genetikai csoport szerepelt, átfedés nélkül.

| k-mer | Bemeneti jellemzők száma |
|---|---:|
| 3-mer | 64 |
| 4-mer | 256 |
| 5-mer | 1 024 |
| 6-mer | 4 096 |
| 7-mer | 16 384 |

## PyKAN-architektúra

Csomag: `pykan==0.2.8`

Mindegyik modell a következő architektúrát alkalmazza: `[4**k, hidden_width, 3]`.

| k-mer | Rejtett réteg szélessége | Tanítható paraméterek száma |
|---|---:|---:|
| 3-mer | 18 | 16 884 |
| 4-mer | 11 | 39 886 |
| 5-mer | 10 | 143 780 |
| 6-mer | 9 | 516 474 |
| 7-mer | 9 | 2 064 762 |

A rejtett réteg szélességét úgy választottuk meg, hogy a paraméterszám megközelítőleg megegyezzen az MLP-modellek paraméterszámával. Ez hozzávetőlegesen kontrollálja a modellek méretét, azonban nem jelenti azt, hogy a modellek kapacitása vagy regularizációja azonos lenne.

A PyKAN beállításai:

- Rácsméret (Grid size): 5
- Szplájnrend (Spline order): 3
- Alapfüggvény (Base function): SiLU
- Szimbolikus ág kikapcsolva
- Aktivációk tárolása kikapcsolva
- Numerikus sebességmód engedélyezve
- Automatikus checkpoint-mentés kikapcsolva

Az egyes k-mer reprezentációkhoz tartozó rácsintervallumot kizárólag az illesztéshez használt tanítóhalmaz (Fit-train) jellemzőinek maximumából határoztuk meg, 5%-os biztonsági ráhagyással. A validációs és tesztadatokat nem használtuk fel a rácstartomány meghatározásához.

## Tanítási konfiguráció

| Beállítás | Érték |
|---|---:|
| Optimalizáló | AdamW |
| Tanulási ráta | 0,001 |
| Súlycsökkentés (Weight decay) | 0,0001 |
| Batchméret | 32 |
| Maximális epochok száma | 100 |
| Korai leállítás türelmi értéke (Patience) | 12 |
| Véletlenszám-generátor magja (Random seed) | 42 |
| Gradiensvágás (Gradient clipping) | 1,0 |
| Checkpoint kiválasztása | Validációs makróveszteség alapján |

Az osztálysúlyokat az illesztéshez használt tanítóhalmaz címkéi alapján számítottuk ki. A tanulásirátát-szabályozó ütemező a ReduceLROnPlateau algoritmus volt.

## PyKAN validációs eredmények

| k-mer | Pontosság (Accuracy) | Makró F1 | Kiegyensúlyozott pontosság (Balanced accuracy) | Makró ROC-AUC |
|---|---:|---:|---:|---:|
| 3-mer | 0,6180 | 0,6133 | 0,6190 | 0,7829 |
| 4-mer | 0,5929 | 0,5930 | 0,5930 | 0,7585 |
| 5-mer | 0,6018 | 0,6007 | 0,6024 | 0,7776 |
| 6-mer | 0,5977 | 0,5972 | 0,5981 | 0,7747 |
| 7-mer | 0,5458 | 0,5427 | 0,5468 | 0,7427 |

A k = 3, 4, 5, 6 és 7 esetében a legjobb epochok rendre 11, 12, 28, 32 és 94 voltak.

## Végleges, független teszteredmények

Mind a 15, validációs eredmények alapján kiválasztott checkpointot ugyanazon a független teszthalmazon értékeltük ki.

| Modell | k-mer | Pontosság (Accuracy) | Makró F1 | ROC-AUC | Makró AP |
|---|---:|---:|---:|---:|---:|
| MLP | 3 | 0,6352 | 0,6347 | 0,7814 | 0,6690 |
| MLP | 4 | 0,6457 | 0,6450 | 0,8099 | 0,7016 |
| MLP | 5 | 0,6212 | 0,6202 | 0,7930 | 0,6763 |
| MLP | 6 | 0,6299 | 0,6279 | 0,7933 | 0,6910 |
| MLP | 7 | 0,6535 | 0,6520 | 0,8309 | 0,7372 |
| Efficient-KAN | 3 | 0,6308 | 0,6286 | 0,7931 | 0,6933 |
| Efficient-KAN | 4 | 0,6115 | 0,6095 | 0,7842 | 0,6559 |
| Efficient-KAN | 5 | 0,6273 | 0,6265 | 0,7942 | 0,6808 |
| Efficient-KAN | 6 | 0,6299 | 0,6291 | 0,8107 | 0,7080 |
| Efficient-KAN | 7 | 0,6203 | 0,6194 | 0,8030 | 0,6955 |
| PyKAN | 3 | 0,6080 | 0,6041 | 0,7851 | 0,6763 |
| PyKAN | 4 | 0,6080 | 0,6072 | 0,7747 | 0,6446 |
| PyKAN | 5 | 0,6150 | 0,6132 | 0,7969 | 0,6825 |
| PyKAN | 6 | 0,6404 | 0,6400 | 0,8123 | 0,7103 |
| PyKAN | 7 | 0,5879 | 0,5855 | 0,7653 | 0,6390 |

Az MLP-modellek közül a legjobb teszteredményt a 7-mer reprezentációval értük el (Makró F1 = 0,6520). Az Efficient-KAN esetében a 6-mer reprezentáció bizonyult a legeredményesebbnek (Makró F1 = 0,6291). A PyKAN szintén a 6-mer reprezentációval érte el a legjobb eredményét (Makró F1 = 0,6400).

Ezek leíró jellegű teszteredmények. Nem használhatók utólagos modellkiválasztásra vagy további hiperparaméter-optimalizálásra.

## Értelmezés és korlátok

A különböző modellcsaládok esetében eltérő k-mer reprezentáció bizonyult a legeredményesebbnek. Az MLP a 7-mer, míg a PyKAN a 6-mer reprezentációval teljesített a legjobban. A PyKAN versenyképes teljesítményt nyújtott, azonban a 7-mer reprezentáció esetében teljesítménycsökkenés volt megfigyelhető; különösen a bakteriofágok felismerése bizonyult nehéz feladatnak.

A paraméterszámok egyeztetése nem jelenti a modellek kapacitásának azonosságát. Az eredmények a vizsgált konfigurációkra és egyetlen véletlenszám-magra (random seed) vonatkoznak; ezért nem bizonyítják, hogy valamelyik architektúra általánosságban minden esetben felülmúlná a többit.

## Reprodukálhatóság

Ez a feltöltés tartalmazza a forráskódokat, a környezet telepítéséhez szükséges követelményeket és az eredmények összefoglalóit. A nagy méretű, generált állományokat szándékosan kihagytuk:

- Modell-checkpointok (`.pt`)
- Ritka jellemzőmátrixok (`.npz`)
- Nyers FASTA-adatok
- Fragmensszintű predikciós fájlok

A tanítás vagy a végleges kiértékelés újbóli futtatásához a megfelelő jellemzőmátrixokat és checkpointfájlokat a szkriptek által elvárt elérési útvonalakon kell rendelkezésre bocsátani.

A végleges kiértékelő szkript az eredeti MLP és Efficient-KAN modellek validációs kiválasztási jegyzékét (selection manifest), valamint a hozzájuk tartozó checkpointokat használja. Ha az eredeti munkakönyvtár (worktree) nem a PyKAN munkakönyvtár mellett található, a `KAN_ORIGINAL_ROOT` változót kell beállítani.

## Szoftver- és hardverkörnyezet

A tesztelés a következő környezetben történt:

- Python 3.11.18
- PyTorch 2.2.2+cu121
- NumPy 1.26.4
- pandas 2.2.3
- PyKAN 0.2.8
- NVIDIA GeForce RTX 3050 6 GB Laptop GPU

A PyTorch-ot külön kell telepíteni, a platformmal kompatibilis verzióban.

A teszteléshez használt CUDA 12.1-es verzió telepítése:

```bash
python -m pip install torch==2.2.2 --index-url https://download.pytorch.org/whl/cu121
```

Ezt követően a fennmaradó csomagok telepítése:

```bash
python -m pip install -r requirements-pykan.txt
```

Az Efficient-KAN 0.1.0 verziója a `vendor/efficient_kan/` könyvtárban található, az eredeti MIT licenccel és szerzői jogi nyilatkozattal együtt.
