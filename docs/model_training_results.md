# 3. Eredmények (Results)

## 3.1. Az adatkészlet összetétele és genetikai csoportosítása

A vizsgálat három szekvenciaosztályt foglalt magában: bakteriális kromoszómákat, plazmidokat és bakteriofágokat. Mindhárom osztályból eredetileg 70 FASTA-rekord állt rendelkezésre, így a kezdeti adatkészlet összesen 210 szekvenciát tartalmazott.

A pontos duplikációk ellenőrzése során egy plazmidrekordot azonosítottunk, amelynek szekvenciája teljes hosszában megegyezett egy másik rekordéval. Ezt a rekordot kizártuk a modellezésből, így végül 209 egyedi szekvencia került feldolgozásra: 70 kromoszóma, 69 plazmid és 70 bakteriofág.

A genetikai hasonlóságon alapuló csoportosítás eredményeként a kromoszómák esetében 70, a plazmidok esetében 54, míg a bakteriofágok esetében 68 genetikai csoportot azonosítottunk. Az összesített 192 genetikai csoport szolgált a későbbi adatfelosztás alapjául.

A csoporttudatos train/test felosztás során 167 szekvencia került a kezdeti tanítóhalmazba, míg 42 szekvencia a független teszthalmazba. A tanítóhalmaz további felosztásával 134 szekvenciát használtunk tényleges modellillesztésre, 33 szekvencia pedig validációs célokat szolgált. A genetikai csoportok nem kerültek át a különböző adatpartíciók között.

## 3.2. A szekvenciák fragmentálása és k-mer reprezentációja

A modellezéshez a teljes szekvenciákat 1000 bp hosszúságú, nem átfedő fragmentumokra bontottuk. A fragmentálás során figyelembe vettük az eredeti szekvenciához és genetikai csoporthoz való tartozást, biztosítva, hogy az azonos genetikai csoportba tartozó szekvenciák ne kerüljenek különböző adatpartíciókba.

A fragmentumok kiválasztása és kiegyensúlyozása után összesen 7323 fragmentum állt rendelkezésre. A végleges adatkészlet 6180 tanítási és validációs, valamint 1143 tesztfragmentumot tartalmazott.

A teszthalmaz mindhárom osztályból azonos számú, 381 fragmentumot tartalmazott. A modellillesztés során használt tényleges tanító- és validációs halmazok szintén közel kiegyensúlyozottak voltak.

A DNS-szekvenciák jellemzésére 3-, 4-, 5-, 6- és 7-mer gyakorisági reprezentációkat alkalmaztunk. Az egyes k-mer méretekhez tartozó jellemződimenzió 4^k szerint alakult, így a feature-dimenzió 64 és 16384 között változott. A gyakorisági vektorokat normalizáltuk.

## 3.3. A neurális hálózati modellek és a hiperparaméter-optimalizálás eredményei

A szekvenciaosztályozási feladatban egy hagyományos többrétegű perceptront (MLP) és egy Kolmogorov–Arnold hálózatot (KAN) vizsgáltunk. Mindkét architektúrát öt különböző k-mer reprezentációval értékeltük.

Az MLP két rejtett réteget alkalmazott, 128 és 64 neuronnal, ReLU aktivációval és dropout regularizációval. A KAN modelljeinek rejtett rétegszélességét k-mer méretenként úgy választottuk meg, hogy a két architektúra tanítható paramétereinek száma megközelítőleg azonos legyen.

A hiperparaméter-optimalizálás során több tanulási ráta- és weight decay-kombinációt vizsgáltunk. A végleges modellkonfigurációkat kizárólag a validációs teljesítmény alapján választottuk ki. A legjobb validációs Macro-F1 értéket az MLP 7-mer modell érte el (0,6303), míg a KAN esetében a 3-mer reprezentáció bizonyult a legjobbnak (0,6133).

## 3.4. A modellek teljesítménye a független teszthalmazon

A validáció alapján kiválasztott tíz modell teljesítményét a korábban érintetlenül hagyott, 1143 fragmentumból álló teszthalmazon értékeltük.

A teszteredmények alapján az MLP 7-mer modell érte el a legmagasabb összesített teljesítményt. A Macro-F1 értéke 0,6520, az accuracy 0,6535, a ROC-AUC 0,8309, míg a macro-average precision 0,7372 volt.

A validáció alapján kiválasztott KAN 3-mer modell Macro-F1 értéke 0,6286, accuracy értéke 0,6308, ROC-AUC értéke 0,7931, macro-average precision értéke pedig 0,6933 volt.

A két kiválasztott modell összehasonlításakor az MLP 2,34 százalékpontos előnyt mutatott a Macro-F1 alapján.

A különböző k-mer méretek összehasonlítása során az MLP három esetben (3-, 4- és 7-mer), míg a KAN két esetben (5- és 6-mer) ért el magasabb teszt-Macro-F1 értéket. A legmagasabb egyedi teljesítményt az MLP 7-mer modell biztosította.

## 3.5. Osztályonkénti teljesítmény és hibaanalízis

Az osztályonkénti metrikák alapján az MLP 7-mer modell mindhárom szekvenciaosztály esetében magasabb F1-score értéket ért el, mint a validáció alapján kiválasztott KAN 3-mer modell.

Az MLP esetében a kromoszómák osztályozása bizonyult a legeredményesebbnek (F1 = 0,6809), ezt követték a plazmidok (F1 = 0,6555) és a bakteriofágok (F1 = 0,6196).

A KAN 3-mer modell esetében szintén a kromoszómák osztályozása érte el a legmagasabb F1-értéket (0,6549), míg a plazmidoké 0,6350, a bakteriofágoké pedig 0,5959 volt.

A konfúziós mátrixok alapján mindkét modell esetében jelentős félreosztályozás volt megfigyelhető a bakteriofágok és a kromoszómák között. Az MLP 7-mer modell a 381 bakteriofág-fragmentumból 224-et helyesen azonosított, míg 91 fragmentumot kromoszómaként, 66-ot pedig plazmidként osztályozott.

A KAN 3-mer modell esetében a helyesen felismert bakteriofág-fragmentumok száma 202 volt. További 107 fragmentumot kromoszómaként, 72-t pedig plazmidként azonosított.

Összességében az osztályonkénti eredmények azt mutatták, hogy az MLP 7-mer modell kiegyensúlyozottabb osztályozási teljesítményt nyújtott a vizsgált három szekvenciaosztály esetében.
