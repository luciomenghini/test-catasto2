# Scarica_point_cloud_LAS_only – v22

La v22 riorganizza il programma in due livelli. Il primo contiene i **motori di calcolo**: funzioni pure, senza interfaccia, eseguibili in parallelo su tutti i core e verificate da test automatici. Il secondo è l'**interfaccia**, riprogettata. Gli algoritmi di calcolo sono gli stessi della v21: sugli stessi dati i risultati sono identici, verificati confronto per confronto.

![Estrazione sezioni](docs/v22_estrazione.png)
![Altezze libere](docs/v22_altezze.png)

## Novità della v22.1: coordinate nel riepilogo CSV e metadati nel KML

**Problema risolto.** Fino alla v22.0 il riepilogo CSV delle altezze libere prendeva le coordinate solo dalle sezioni ancora in memoria. Calcolando le altezze in una sessione successiva, o su una cartella di DXF, le colonne delle coordinate restavano vuote e il KML non si poteva generare.

**Come funziona ora.** Ogni DXF di sezione contiene in testa i propri metadati, come commenti DXF (codice 999) che i programmi CAD ignorano: profilo, progressiva, origine X/Y/Z, azimut, estremi della sezione, larghezza e spessore, punti, CRS, strada, km e data di estrazione. Il calcolo delle altezze ricava le coordinate da tre fonti, in quest'ordine:

1. i metadati del DXF (sezioni estratte con la v22.1);
2. il file `report_coordinate` presente nella cartella dei DXF, anche nel formato v20/v21: la direzione della sezione viene ricavata dalle sezioni adiacenti;
3. le sezioni calcolate nella sessione in corso, con lo stesso numero di profilo.

**Riepilogo CSV.** Contiene le coordinate del profilo per ogni sezione, raggruppate subito dopo il file:

- progressiva;
- X/Y/quota dell'asse, longitudine e latitudine WGS84, CRS;
- azimut ed estremi della sezione;
- fonte delle coordinate.

Le coordinate dell'ostacolo critico (X/Y e WGS84, quota del piano sotto l'ostacolo) seguono la quota dell'ostacolo. In fondo sono aggiunti larghezza, spessore e punti della sezione e la data di estrazione.

**KML, cartella «Nodi critici».** Ogni nodo riporta come etichetta l'altezza libera critica. Contiene inoltre fascia di altezza, classe dell'ostacolo e tutti i metadati presenti, in due forme:

- una tabella nel fumetto di Google Earth;
- attributi `ExtendedData`, letti come campi da QGIS e dagli altri GIS.

Il documento KML riporta strada, km, CRS, numero di nodi critici, altezza minima e data di generazione.

**Altro:**

- Il report coordinate dell'estrazione ora include longitudine e latitudine WGS84 e il CRS.
- Il CSV di ogni profilo include le coordinate di mappa di ogni punto, proiettato sulla traccia della sezione.

**Verifiche.**

- Sessione nuova, senza dati in memoria: coordinate presenti in tutte le 62 righe e 46 metadati per ogni nodo critico (10/10 controlli superati).
- Cartella in stile v20: coordinate dell'asse identiche, punto critico entro 1,3 cm.
- Test automatici: 26 superati.
- Scenario completo dell'interfaccia: 33/33.

## Motori

| Motore | v21 | v22 | Note |
|---|---|---|---|
| Altezze libere, calcolo multi-sezione | thread (limitati dal GIL) | **processi paralleli su tutti i core** | 1,6× su 4 core (cresce con i core); ripiego automatico sui thread |
| Lettura DXF sezione (47k punti) | 128 ms | **75 ms** | parser a struttura fissa; v20 con ezdxf: 1.230 ms |
| Persistenza longitudinale, caso peggiore (5.000 sezioni) | 21,8 s | **5,5 ms** | algoritmo O(n log n), stessa regola (300 casi casuali identici) |
| Estrazione RAM (62 sezioni, 2M punti) | 0,09 s | **0,04 s** | un'unica interrogazione KD-tree multi-thread per lotto |
| Estrazione Low RAM | 1,88 s | **1,20 s** | stesso risultato al punto |
| Low RAM con riproiezione | 0,57 s | **0,38 s** | si trasformano solo i punti vicini alle sezioni |
| Export immagini (60 profili) | 13,8 s | **6,4 s** | rendering in processi paralleli (da 20 immagini in su) |
| Lettura LAZ | backend predefinito | **lazrs multi-thread** se installato | decomprime solo XYZ/intensità/classe (LAZ 1.4) |
| Interfaccia durante i calcoli | `root.after` dai thread | **coda thread-safe** | nessun accesso a Tk dai thread di lavoro |

L'anteprima di una sezione in modalità Low RAM ora gira in background (in v21 bloccava la finestra). Con clic rapidi viene calcolata solo l'ultima richiesta.

## Funzioni nuove

- **Interruzione** di qualunque operazione lunga (pulsante nella barra di stato o tasto Esc).
- **Esclusione classi LAS**, per esempio `7, 18` (rumore) oppure `3-5`, applicata al caricamento.
- **Scala intensità coerente** tra anteprima ed export: automatica (2–98° percentile) oppure fissa 0–100, 0–255 o 0–65535.
- **Immagini** con titolo (profilo, progressiva, punti) e con assi metrici e griglia, entrambi opzionali. Nuovi formati PDF e SVG.
- **Planimetria DXF** in coordinate reali: asse, tracce delle sezioni e numeri delle sezioni.
- **Report coordinate**: aggiunte le colonne progressiva, azimut ed estremi della sezione. Le colonne esistenti restano invariate e nello stesso ordine.
- **Altezze libere**:
  - Calcolo concatenabile all'estrazione DXF: al termine viene chiesto se procedere.
  - Pulsante «Usa le sezioni DXF estratte».
  - Il riepilogo CSV contiene anche le coordinate reali e WGS84 del punto critico.
- **KML**: i tratti consecutivi dello stesso colore sono uniti (file molto più leggero). Nuova cartella «Punti critici» con un segnaposto colorato per ogni ostacolo.
- **Configurazioni**: le impostazioni e la finestra vengono salvate e ripristinate automaticamente. Le configurazioni si possono salvare e caricare come file `.json` (utile per avere preset per strada o per committente). È possibile ripristinare i valori predefiniti.
- **Registro**: scheda dedicata con orari e livelli colorati, salvabile su file. Gli errori finiscono anche in un file di registro persistente.

## Interfaccia

- Barra dei menu e **scorciatoie**:
  - Ctrl+O apre la traiettoria, Ctrl+L la nuvola, Ctrl+D la cartella di destinazione.
  - F5 mostra l'anteprima, Ctrl+E estrae, Esc interrompe.
  - ←/→ passano tra i profili.
- **Barra di stato** sempre visibile con messaggio, avanzamento, pulsante Interrompi e informazioni su nuvola, asse, sezioni e CRS.
- **Pannelli ridimensionabili**. Controlli in pannelli scorrevoli con la rotella. Con la rotella le combobox non cambiano più valore per errore.
- **Strumenti di zoom e spostamento** su mappa e profilo.
- **Mappa**:
  - Sezione selezionata evidenziata con il suo numero.
  - Selezione precisa della sezione più vicina al clic.
  - Nuvola colorabile per intensità.
  - Disegno rapido anche con migliaia di sezioni.
- **Navigazione profili** ◀ ▶, con salto al numero e indicazione della progressiva e dei punti.
- **Validazione dei campi**: l'etichetta diventa rossa mentre si digita. Prima di avviare un'operazione viene mostrato l'elenco degli errori. È accettata la virgola decimale.
- **Suggerimenti** (tooltip) su tutti i parametri.
- **Tabella altezze libere**:
  - Righe colorate per classe di altezza e colonne ordinabili (clic sull'intestazione).
  - Riepilogo con altezza minima, file e conteggi per classe.
  - Barra di scorrimento.
- Schermi Windows ad alta risoluzione: testo e grafici nitidi.
- Al termine di un'esportazione il programma propone di aprire la cartella.

## Cambiamenti di comportamento da conoscere

- La scala intensità predefinita è **Automatica**. Per riprodurre l'anteprima della v21 scegliere «Fissa 0-100».
- I file DXF delle sezioni sono in formato R12 (come nella v21). Il calcolo delle altezze ignora `*planimetria_sezioni.dxf`.
- Se il delimitatore del report è «,», i decimali vengono scritti con il punto. In v20 e v21 virgola decimale e separatore coincidevano e il CSV risultava illeggibile.
- Il riepilogo altezze libere ha 5 colonne in più, aggiunte in fondo. I riepiloghi v20 e v21 si ricaricano senza problemi.

## Requisiti

- **Obbligatori**: Python ≥ 3.8, numpy, scipy, pandas, matplotlib, laspy.
- **Facoltativi**:
  - `pyproj`: CRS, riproiezione, KML.
  - `ezdxf`: DXF generati da altri programmi.
  - `lazrs`: lettura dei file LAZ, multi-thread.

```
pip install numpy scipy pandas matplotlib laspy pyproj ezdxf lazrs
```

Impostazioni e registro errori si trovano in `~/.estrattore_profili/`.

## Verifiche eseguite

- **Motori**: confronto diretto con la v21 sugli stessi dati. Profili, estrazione RAM e Low RAM (anche con riproiezione 32633→32632), altezze libere, asse da LAS e lettura DXF danno risultati identici.
- **Test automatici**: `tests/test_motori_v22.py`, 26 test superati in circa 4 secondi, su Python 3.12 e 3.13 anche senza Tkinter. Comando: `python -m pytest -q tests`.
- **Interfaccia reale** (Tk sotto Xvfb), scenario completo di 33 controlli, tutti superati. Lo scenario copre:
  - CSV con virgola decimale ed esclusione della classe 7;
  - anteprima e navigazione;
  - validazione dei campi;
  - estrazione DXF concatenata al calcolo delle altezze in processi paralleli (ponte a 4,8 m rilevato a 4,76–4,77 m);
  - ordinamento, filtri, KML, grafici e ricarica del riepilogo;
  - planimetria;
  - Low RAM con immagini in parallelo;
  - interruzione, configurazioni e chiusura.
- **Processi paralleli**: verificati anche con il programma avviato come script principale, che è il caso reale su Windows.

Non è stato possibile provarlo su Windows né su nuvole reali dell'utente: i test usano dati sintetici.
