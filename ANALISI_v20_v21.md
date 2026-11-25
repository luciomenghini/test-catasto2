# Analisi e ottimizzazione – Scarica_point_cloud_LAS_only v20 → v21

## Valutazione complessiva della v20

| Aspetto | Voto | Note |
|---|---|---|
| Funzionalità | 8/10 | Copertura ampia: CRS, LAS-only, Low RAM a passaggio singolo, altezze libere, KML, report |
| Algoritmi | 7/10 | Asse LAS da grafo/Dijkstra, RANSAC, corridoio veicolo: ben pensati |
| Correttezza | 5/10 | Diversi bug reali (sotto), alcuni silenziosi sui dati |
| Prestazioni | 6/10 | Low RAM buona; lettura DXF e query RAM erano i colli di bottiglia |
| Robustezza / thread | 5/10 | Widget Tk e pyplot usati da thread secondari |
| Manutenibilità | 4/10 | Classe unica da circa 2.900 righe, codice duplicato e morto, nessun test |

## Bug corretti (verificati con test)

| # | Problema v20 | Effetto | Correzione v21 |
|---|---|---|---|
| 1 | `_find_coord_columns` cerca per sottostringa | `Easting;Northing;Height` → Z = **Northing**; `Index;…;X;Y;Z` → X = **Index**; `E;N;H` non riconosciuto | Nome esatto, poi parola iniziale; colonne distinte |
| 2 | Tangente/progressiva in 3D | Con traiettoria in pendenza la normale non è unitaria: al 20% di pendenza l'errore è circa il 2% sulle ascisse trasversali (circa 20 cm a 10 m) e la sezione risulta più corta | Tangente planimetrica unitaria, progressiva 2D |
| 3 | Modalità Low RAM letta dalla casella al momento dell'estrazione | Cambiandola dopo il caricamento: crash (`kdtree` None) o sezioni vuote salvate senza errori | Si usa la modalità di caricamento effettiva |
| 4 | Cache anteprima/query non invalidate | Dopo il caricamento di una nuova nuvola o il cambio di larghezza o spessore, l'export poteva usare punti vecchi | Cache azzerate al caricamento, riuso solo con gli stessi parametri |
| 5 | `_toggle_controls('normal')` | Le combobox `readonly` diventavano campi di testo libero; le opzioni immagine venivano riabilitate anche per DXF/LAS/CSV | Ripristino di `readonly` e dello stato per tipo di export |
| 6 | Riepilogo salvato con prefisso strada/km | Il report non veniva più trovato al ricaricamento | Ricerca anche di `*_riepilogo_altezze_transitabili.csv` |
| 7 | Stato `LIBERO SU BITUME` al ricaricamento | Altezza persa (cella vuota invece di LIBERA) | `startswith('LIBERO')` |
| 8 | `bool("False")`, `bool(NaN)` = True | Flag del report letti come veri | Interpretazione esplicita |
| 9 | Coordinate del report sovrascritte dai profili in memoria | Possibili coordinate di un'altra traiettoria nel CSV o nel KML | Le coordinate del report hanno la precedenza |
| 10 | `crs_asse` ignorava il CRS del report | Dopo il ricaricamento il CSV riesportato perdeva il CRS | Si usa anche il CRS del report |
| 11 | LAS senza CRS e traiettoria con CRS | Il CRS della traiettoria veniva azzerato, quindi niente KML/WGS84 | Le LAS assumono il CRS della traiettoria |
| 12 | Errore nel salvataggio CSV a fine calcolo | Pulsante "Calcola" disabilitato per sempre | `try/finally` |
| 13 | `picked_artist` non azzerato | IndexError dopo la ricostruzione delle sezioni | Indice di selezione azzerato |
| 14 | DXF dichiarato AC1024 (2010) senza handle, CLASSES e OBJECTS | ezdxf deve correggerlo (audit: 1 fix); AutoCAD può rifiutarlo | Formato R12 (AC1009), audit pulito |
| 15 | Export immagine: `bg_color` ignorato | "transparent" e "black" non avevano effetto | Applicato (JPEG trasparente → bianco) |
| 16 | `ttk.Progressbar` creata e pyplot usato in un thread secondario | Tkinter e pyplot non sono thread-safe: crash casuali | Barra creata nel thread principale; `Figure` senza pyplot |
| 17 | Variabili Tk lette nei thread | Comportamento non garantito | Lette nel thread principale e passate al thread |
| 18 | `__main__` creava due `tk.Tk()` | Doppia istanza Tcl; messaggio errato (l'export DXF non usa ezdxf) | Istanza unica, messaggio corretto |
| 19 | Virgola decimale non accettata | `0,5` nei parametri o nel CSV traiettoria causava errore | Accettata |
| 20 | `_stop_processing` mai impostato | Interruzione impossibile | Pulsante "Interrompi estrazione" |

## Ottimizzazioni (misurate su dati sintetici)

| Area | v20 | v21 | Guadagno |
|---|---|---|---|
| Lettura DXF sezione (47k punti) | 1,23 s (ezdxf) | 0,12 s (parser POINT, fallback ezdxf) | **circa 10×** (circa 50× su file da 200k punti) |
| Calcolo altezze, 12 sezioni | 16,2 s | 2,2 s | **7×**, risultati identici (diff 0,0 m) |
| Estrazione RAM, 62 profili / 3M punti | 2,65 s, picco 155 MB | 0,29 s, picco 3 MB | **9× più veloce, circa 50× meno memoria**, punti identici |
| Scrittura DXF (235k punti) | 0,22 s | 0,11 s | 2× |
| Asse da LAS | 0,34 s | 0,18 s | 2×, asse identico |
| Caricamento RAM | `LasData` completo + `concatenate` | Preallocazione a blocchi | Picco circa ½ |
| KD-tree | Bilanciato | `balanced_tree=False` | Costruzione più rapida |
| Mappa con N sezioni | N oggetti `Line2D` | Una `LineCollection` | Ridisegno e selezione fluidi anche con migliaia di sezioni |

Estrazione RAM: v20 interrogava un cerchio di raggio circa larghezza/2 (circa 314 m² per una sezione di 20 × 0,5 m) e teneva in cache gli indici di **tutti** i profili come liste Python. v21 copre la sola striscia con piccoli cerchi (circa 16 m²) e lavora a lotti di 50 profili.

## Pulizia
- Rimosso il codice morto: `_extract_profiles_low_ram_batch`, `_clearance_kml_class`, `_attach_clearance_map_coordinates` (unificata), import non usati (`askcolor`, `cm`), parametro `for_export`.
- `_calculate_clearances` riusa `_current_clearance_params()` invece di duplicarlo.
- Anche i risultati caricati da report sono esportabili come grafici (rilettura DXF).

## Da valutare (non modificato)
- **Scala intensità**: l'anteprima fissa la scala a 0–100 e taglia i valori oltre 100, l'export usa una scala automatica. Con intensità LAS a 16 bit (0–65535) l'anteprima è satura. Serve sapere quale scala usano i tuoi dati.
- **Architettura**: separare la logica (geometria, altezze, I/O) dalla GUI in moduli testabili. Il calcolo altezze potrebbe poi usare `ProcessPoolExecutor` (oggi i thread sono limitati dal GIL).
- **Low RAM con riproiezione**: ogni chunk viene trasformato per intero prima del filtro. Si può prefiltrare nel CRS sorgente.
- **Persistenza longitudinale**: O(n²) nel caso peggiore (ininfluente col valore predefinito 1).
- Nota: con traiettoria in pendenza le sezioni v21 differiscono leggermente dalla v20. È la correzione voluta (bug 2).
