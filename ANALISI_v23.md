# Altezze libere v23 – verifica di transito del mezzo speciale

La v23 cambia lo scopo del calcolo: non si chiede più «c'è qualcosa sopra la strada?» ma «**il mezzo speciale passa?**». Interviene sui tre problemi segnalati:

1. il piano bitumato veniva sempre troppo largo;
2. comparivano troppi falsi positivi intorno a 3,5 m;
3. l'intensità non veniva sfruttata.

Il metodo della v22 resta selezionabile, così i risultati si possono confrontare.

![Sezione con camion escluso](docs/v23_altezze_camion.png)

## Cosa cambia

### 1. Piano viabile («Geometria + intensità», nuovo metodo predefinito)
Il piano parte dalla traiettoria, avanza cella per cella seguendo la pendenza trasversale locale e si ferma al primo bordo vero:

- **cordolo o gradino**, e **scarpata** (dislivello oltre 5 cm);
- **barriera** (oggetto a terra più basso di 1,2 m: guardrail, New Jersey, muretto);
- **superficie irregolare** (erba, ghiaia). La soglia si adatta al rumore del laser misurato sull'asfalto vicino all'asse;
- **cambio di materiale indicato dall'intensità**: marciapiedi, aree pavimentate a raso, terreno.

Il piano invece **attraversa**:

- la segnaletica orizzontale (fasce chiare fino a 60 cm);
- piccoli vuoti;
- **i veicoli in transito**: l'impronta sotto un veicolo è strada. Se oltre il veicolo la strada non è visibile, il piano si ferma lì con il motivo «veicolo (oltre non visibile)».

Inoltre:

- la cella si adatta alla densità dei punti, per i rilievi radi o lontani dallo scanner;
- il **motivo di ogni bordo** compare nel grafico, nel riepilogo e nel CSV;
- l'opzione «Fermati alla linea di margine» esclude la banchina.

### 2. Ostacoli come oggetti, non come punti
I punti sopra il piano vengono raggruppati in oggetti connessi. Prima del calcolo dell'altezza:

- **il rumore** (gruppi piccoli e compatti) viene escluso;
- **i veicoli** vengono esclusi. Sono gli oggetti appoggiati sulla carreggiata, alti al massimo 4,3 m e larghi al massimo 3,2 m: per un trasporto eccezionale sono traffico, non ostacoli;
- un punto isolato «appeso» sotto una superficie più densa non definisce l'altezza (es. rumore sotto un impalcato).

**Restano ostacoli** ponti, portali, gallerie, cavi (anche radi), rami e cartelli sporgenti sulla carreggiata.

**Altezza.** È il punto più basso dell'oggetto in ogni cella: una stima prudente.

**Trasparenza.** Il riepilogo riporta anche l'«altezza senza filtri» e l'elenco degli oggetti esclusi.

**Tipo dell'ostacolo critico:**

- struttura sulla carreggiata;
- cavo o linea aerea;
- oggetto sporgente dal bordo;
- oggetto sospeso;
- oggetto a terra da verificare.

L'ostacolo viene confermato se ricompare nelle sezioni adiacenti.

### 3. Verifica del mezzo speciale
Nella sezione «Mezzo speciale» si impostano:

- larghezza e margine laterale (come prima);
- **altezza del mezzo** (predefinita 4,50 m);
- **franco verticale** (predefinito 0,10 m).

Per ogni sezione si ottiene un **esito** e il **margine**:

- **PASSA**: altezza libera ≥ mezzo + franco;
- **AL LIMITE**: tra mezzo e mezzo + franco;
- **NON PASSA**: altezza minore del mezzo, oppure carreggiata più stretta del mezzo.

L'esito compare in più punti:

- colonna «Esito», con righe colorate e filtro;
- riepilogo con i conteggi e il margine minimo;
- **esito dell'itinerario** a fine calcolo;
- sagoma del mezzo nel grafico;
- colore dei nodi critici nel KML;
- colonne del CSV.

### 4. Intensità
- In Estrazione, l'opzione «**Salva anche sezioni LAS con intensità**» è attiva per impostazione predefinita. Accanto a ogni DXF viene scritto un LAS con intensità e georeferenziazione.
- La scheda Altezze libere legge sezioni **LAS, CSV e DXF**. Se una sezione esiste in più formati usa il LAS.
- Il DXF non contiene l'intensità: funziona ancora, ma solo con la geometria.

### 5. Correzioni alla classificazione v22
- La densità degli oggetti veniva contata solo fino a 4,5 m sopra il piano: ponti e portali risultavano «BASSA DENSITÀ, sospetto».
- Nel calcolo sull'intero bitume il corridoio era centrato sull'asse, non sulla carreggiata: risultavano falsi «FUORI CORRIDOIO».

## Risultati misurati
Il test usa 200 sezioni sintetiche realistiche:

- **tipi di strada:** urbana con cordoli e marciapiedi, extraurbana con erba e guardrail, bordi a raso;
- **elementi di disturbo:** camion e auto sulla corsia opposta (con zone d'ombra), cartelli, alberi, rumore;
- **ostacoli reali:** ponti, portali, cavi e rami.

L'esito di riferimento usa un mezzo di 4,50 m con franco di 0,10 m.

| | v22 | v23 con intensità | v23 solo DXF |
|---|---|---|---|
| Piano oltre il bordo reale (media) | 1,99 m | **0,03 m** | 1,12 m |
| Sezioni con piano oltre il bordo > 0,5 m | 66% | **0%** | 33% |
| Esito corretto, corridoio del mezzo | 76% | **99%** | 99% |
| Falsi «NON PASSA», corridoio del mezzo | 20% (mediana 3,12 m) | **0%** | 0% |
| Esito corretto, intero piano | 40% | **98%** | 84% |
| Errore sull'altezza degli ostacoli reali, corridoio | fino a 3,4 m | **max 6 cm** | max 12 cm |

Restano due tipi di casi:

- **«AL LIMITE» al confine del franco (2 sezioni su 200):** l'altezza differisce da quella vera di pochi centimetri.
- **Un ramo rado (1 caso, solo calcolo sull'intero piano):** è misurato 4 cm più alto, perché il laser non ne ha campionato il punto più basso. Il franco verticale serve proprio a coprire questo margine.

Il confronto si rilancia con:

```
python tests/benchmark/valuta_motore.py Scarica_point_cloud_LAS_only_v23 "Geometria + intensità" int
```

## Come usarlo
1. **Estrazione:** esporta le sezioni (DXF o altro) lasciando attivo «Salva anche sezioni LAS con intensità».
2. **Altezze libere:**
   - scegli la cartella delle sezioni (o usa «Usa le sezioni DXF estratte»);
   - imposta altezza del mezzo e franco;
   - lascia il metodo «Geometria + intensità».
3. **Calcolo:** premi «Calcola altezze libere». Leggi l'esito dell'itinerario, poi filtra «NON PASSA» e «AL LIMITE» per controllare le sezioni critiche nel grafico. Il grafico mostra:
   - i bordi del piano con il loro motivo;
   - gli oggetti esclusi (croci);
   - la sagoma del mezzo.

## Parametri da tarare sui rilievi reali
- **Gradino cordolo (0,05 m):** abbassarlo se i cordoli bassi o le cunette non fermano il piano.
- **Tolleranza intensità (3,0):** ridurla se il piano entra in aree pavimentate a raso; aumentarla se si ferma su asfalto rappezzato o bagnato.
- **Altezza max barriere (1,2 m):**
  - un oggetto a terra più basso ferma il piano;
  - uno più alto e largo almeno 1 m viene attraversato come veicolo.
- **Altezza e larghezza max dei veicoli esclusi (4,3 m e 3,2 m)**, e **punti minimi per oggetto (10)**.
- **Posizione ottimale del corridoio:** presuppone che il mezzo possa usare tutta la carreggiata, quindi anche l'altra corsia (circolazione chiusa al transito). Con «Centrata sulla traiettoria» si verifica solo la corsia percorsa dal rilievo.

## Limiti
- La validazione è su dati sintetici: le soglie vanno confermate su qualche rilievo reale controllato a mano.
- Senza intensità (solo DXF) i bordi a raso, cioè con pavimentazione alla stessa quota, non si possono distinguere.
- Dove la strada è nascosta da un veicolo fino al bordo, il piano si ferma al veicolo: scelta prudente.
- La regola sui veicoli esclude oggetti appoggiati fino a 4,3 m di altezza. Un ostacolo reale che tocca la carreggiata ed è così basso viene segnalato solo nell'«altezza senza filtri».
