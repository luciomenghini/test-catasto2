import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import pandas as pd
import numpy as np
import laspy
import os
import glob
import threading
import tempfile
from collections import OrderedDict
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from xml.sax.saxutils import escape
import xml.etree.ElementTree as ET
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
# Prova a importare ezdxf e avvisa l'utente se manca
try:
    import ezdxf
except ImportError:
    ezdxf = None

# Supporto CRS: verifica e trasformazione automatica senza modifiche alla GUI
try:
    from pyproj import CRS, Transformer
except ImportError:
    CRS = None
    Transformer = None


# --- FUNZIONI DI SUPPORTO (indipendenti dalla GUI, sicure nei thread) ---
def _new_figure(figsize=(12, 8)):
    """Figura matplotlib senza pyplot: utilizzabile nei thread di lavoro e non resta in memoria."""
    fig = Figure(figsize=figsize)
    FigureCanvasAgg(fig)
    return fig, fig.add_subplot(111)


def _parse_float(text):
    """Converte un numero accettando anche la virgola decimale italiana."""
    return float(str(text).strip().replace(',', '.'))


def _fast_read_point_dxf(path):
    """Lettore rapido per DXF ASCII che contengono solo entita POINT (come quelli generati
    da questo programma). Restituisce un array Nx2 oppure None se il file richiede ezdxf."""
    try:
        with open(path, 'r', encoding='ascii', errors='strict') as stream:
            lines = stream.read().splitlines()
    except (UnicodeDecodeError, OSError):
        return None
    if len(lines) < 4 or len(lines) % 2:
        return None
    codes = [c.strip() for c in lines[0::2]]
    values = lines[1::2]
    start = None
    for i in range(len(codes) - 1):
        if codes[i] == '0' and values[i].strip() == 'SECTION' and codes[i + 1] == '2' \
                and values[i + 1].strip() == 'ENTITIES':
            start = i + 2
            break
    if start is None:
        return None
    try:
        end = start + next(k for k, (c, v) in enumerate(zip(codes[start:], values[start:]))
                           if c == '0' and v.strip() == 'ENDSEC')
    except StopIteration:
        return None
    codes, values = codes[start:end], values[start:end]
    entity_types = {values[k].strip() for k, c in enumerate(codes) if c == '0'}
    # Qualsiasi altra entita (o spazio carta, codice 67) viene delegata a ezdxf.
    if entity_types != {'POINT'} or '67' in codes:
        return None
    n_points = sum(1 for c in codes if c == '0')
    xs = [values[k] for k, c in enumerate(codes) if c == '10']
    ys = [values[k] for k, c in enumerate(codes) if c == '20']
    if len(xs) != n_points or len(ys) != n_points:
        return None
    try:
        return np.column_stack((np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)))
    except ValueError:
        return None

# --- CLASSE PRINCIPALE DELL'APPLICAZIONE ---
class ProfileExtractorApp:
    """
    Classe principale che definisce l'interfaccia grafica e la logica 
    per l'estrazione di profili da nuvole di punti.
    """
    def __init__(self, root):
        self.root = root
        self.root.title("Estrattore di Profili da Nuvole di Punti")
        self.root.geometry("1600x950")
        self.root.minsize(1280, 780)
        style = ttk.Style(self.root)
        for name in ("TLabel", "TButton", "TCheckbutton"):
            style.configure(name, font=("Segoe UI", 10))
        style.configure("TLabelframe.Label", font=("Segoe UI", 10, "bold"))
        style.configure("Treeview", font=("Segoe UI", 9), rowheight=24)
        style.configure("Treeview.Heading", font=("Segoe UI", 9, "bold"))

        # Inizializzazione delle variabili di stato
        self.trajectory_data = None
        self.trajectory_crs = None
        self.point_cloud_crs = None
        self._las_crs_by_path = {}
        self._las_transformers = {}
        self.point_cloud_bounds = None
        self.crs_geometry_compatible = None
        self.trajectory_source = None  # 'CSV' oppure 'LAS_ONLY'
        self.output_dir = ""
        self.profiles = []
        self.profile_collection = None   # LineCollection unica per tutte le sezioni
        self.selected_profile_index = None
        self.pc_overview_data = None # Dati per l'anteprima sulla mappa
        self._stop_processing = False
        self.low_ram_chunk_size = 1_000_000
        self.ram_profile_batch_size = 50  # profili per query KD-tree in modalita RAM
        self.loaded_low_ram = False       # modalita con cui la nuvola e stata effettivamente caricata

        # Variabili per le modalità di caricamento
        self.point_cloud = None # Usato in modalità RAM (ora con intensità)
        self.kdtree = None      # Usato in modalità RAM
        self.las_files_indexed = [] # Usato in modalità Low RAM
        self.point_cloud_source_files = []
        self.reproject_utm_var = tk.StringVar(value='UTM 32N - EPSG:32632')
        self.reproject_progress_var = tk.StringVar(value='')
        self.export_point_cloud_crs = None
        self.export_point_cloud_target_epsg = None
        self.low_ram_mode = tk.BooleanVar(value=False)
        self.color_by_intensity = tk.BooleanVar(value=False)
        self.show_pc_on_map = tk.BooleanVar(value=False)
        
        # Variabili per opzioni di ANTEPRIMA
        self.preview_point_size_var = tk.StringVar(value='0.1')
        self.preview_bg_color_var = tk.StringVar(value='white')
        self.preview_point_color_var = tk.StringVar(value='black')

        # Variabili per opzioni di OUTPUT
        self.export_type_var = tk.StringVar(value='Immagine')
        self.colormap_var = tk.StringVar(value='viridis')
        self.image_format_var = tk.StringVar(value='.jpg')
        self.report_format_var = tk.StringVar(value='.txt')
        self.report_delimiter_var = tk.StringVar(value=';')
        self.generate_report_var = tk.BooleanVar(value=True)
        self.profile_range_start = tk.StringVar()
        self.profile_range_end = tk.StringVar()
        self.output_point_size_var = tk.StringVar(value='0.1')
        self.dpi_var = tk.StringVar(value='150')
        self.output_bg_color_var = tk.StringVar(value='white')
        self.output_point_color_var = tk.StringVar(value='black')
        self.interval_var = tk.StringVar(value='10.0')
        self.width_var = tk.StringVar(value='20.0')
        self.thickness_var = tk.StringVar(value='0.5')
        self.road_name_var = tk.StringVar()
        self.km_start_var = tk.StringVar()
        self.km_end_var = tk.StringVar()
        self._clearance_dxf_cache = OrderedDict()
        # Stato scheda Altezze libere
        self.cl_input_var = tk.StringVar()
        self.cl_output_var = tk.StringVar()
        self.cl_filter_status_var = tk.StringVar(value="Tutti")
        self.cl_filter_class_var = tk.StringVar(value="Tutte")
        self.cl_filter_height_var = tk.StringVar(value="Tutte")
        self.cl_filter_hmin_var = tk.StringVar()
        self.cl_filter_hmax_var = tk.StringVar()
        self.cl_filter_file_var = tk.StringVar()
        self.clearance_filtered_indices = []
        self.clearance_report_mode = False
        self.clearance_report_crs = None
        self.cl_xmin_var = tk.StringVar(value='-7.5')
        self.cl_xmax_var = tk.StringVar(value='7.5')
        self.cl_road_bin_var = tk.StringVar(value='0.25')
        self.cl_percentile_var = tk.StringVar(value='10')
        self.cl_tolerance_var = tk.StringVar(value='0.08')
        self.cl_hmin_var = tk.StringVar(value='1.5')
        self.cl_hmax_var = tk.StringVar(value='10.0')
        self.cl_obstacle_bin_var = tk.StringVar(value='0.10')
        self.cl_min_points_var = tk.StringVar(value='2')
        self.cl_detection_mode_var = tk.StringVar(value='Automatico da traiettoria')
        self.cl_seed_halfwidth_var = tk.StringVar(value='1.25')
        self.cl_cell_width_var = tk.StringVar(value='0.10')
        self.cl_max_step_var = tk.StringVar(value='0.12')
        self.cl_max_slope_var = tk.StringVar(value='0.20')
        self.cl_model_tolerance_var = tk.StringVar(value='0.20')
        self.cl_gap_cells_var = tk.StringVar(value='2')
        self.cl_vehicle_width_var = tk.StringVar(value='2.55')
        self.cl_lateral_margin_var = tk.StringVar(value='0.15')
        self.cl_vehicle_mode_var = tk.StringVar(value='Posizione ottimale')
        self.cl_enable_vehicle_corridor_var = tk.BooleanVar(value=True)
        self.cl_center_step_var = tk.StringVar(value='0.05')
        self.cl_persistence_var = tk.StringVar(value='1')
        self.cl_persistence_tolerance_var = tk.StringVar(value='0.50')
        self.cl_plot_xmin_var = tk.StringVar(value='-8')
        self.cl_plot_xmax_var = tk.StringVar(value='12')
        self.cl_plot_y_offset_var = tk.StringVar(value='10')
        self.cl_section_display_mode_var = tk.StringVar(value='Leggibile')
        self.cl_graph_export_format_var = tk.StringVar(value='.png')
        self.cl_graph_export_dpi_var = tk.StringVar(value='200')
        self.cl_show_road_var = tk.BooleanVar(value=True)
        self.cl_show_road_bounds_var = tk.BooleanVar(value=True)
        self.cl_show_vehicle_var = tk.BooleanVar(value=True)
        self.cl_show_critical_var = tk.BooleanVar(value=True)
        self.cl_show_raw_points_var = tk.BooleanVar(value=True)
        self.cl_bridge_gaps_var = tk.BooleanVar(value=True)
        self.cl_bridge_max_gap_var = tk.StringVar(value='1.20')
        self.cl_bridge_max_dz_var = tk.StringVar(value='0.18')
        self.clearance_results = []
        self.cl_progress_var = tk.DoubleVar(value=0.0)
        self.cl_progress_text_var = tk.StringVar(value="Pronto")
        self._clearance_running = False


        # Scala di intensità globale e fissa, normalizzata su 0-100
        self.intensity_min = 0
        self.intensity_max = 100

        # Configurazione dell'interfaccia grafica
        self._setup_gui()
        self._on_export_type_change() # Chiama per impostare lo stato iniziale dei widget
        self.root.protocol("WM_DELETE_WINDOW", self._on_closing)


    def _setup_gui(self):
        """Crea e organizza tutti i widget della GUI."""
        
        main_frame = ttk.Frame(self.root, padding="10")
        main_frame.pack(expand=True, fill=tk.BOTH)

        self.notebook = ttk.Notebook(main_frame)
        self.notebook.pack(expand=True, fill=tk.BOTH)
        extraction_tab = ttk.Frame(self.notebook)
        clearance_tab = ttk.Frame(self.notebook)
        self.notebook.add(extraction_tab, text="Estrazione sezioni")
        self.notebook.add(clearance_tab, text="Altezze libere")

        controls_frame = ttk.LabelFrame(extraction_tab, text="Controlli", padding="10")
        controls_frame.pack(side=tk.LEFT, fill=tk.Y, padx=10, pady=10)
        controls_frame.columnconfigure(0, weight=1)

        # --- Contenitore per sezioni 1 e 2 ---
        top_container = ttk.Frame(controls_frame)
        top_container.pack(fill=tk.X, pady=5, anchor="n")
        top_container.columnconfigure(0, weight=1)
        top_container.columnconfigure(1, weight=1, pad=5)

        # --- SEZIONE 1: OPZIONI GENERALI ---
        generali_frame = ttk.LabelFrame(top_container, text="1. Generali", padding="10")
        generali_frame.grid(row=0, column=0, sticky="nsew")
        
        self.low_ram_checkbox = ttk.Checkbutton(generali_frame, text="Modalità Basso Consumo RAM", variable=self.low_ram_mode)
        self.low_ram_checkbox.pack(anchor="w", pady=2)
        
        self.color_checkbox = ttk.Checkbutton(generali_frame, text="Colora per Intensità", variable=self.color_by_intensity, command=self._update_previews)
        self.color_checkbox.pack(anchor="w", pady=2)
        
        self.show_pc_checkbox = ttk.Checkbutton(generali_frame, text="Visualizza Nuvola su Mappa", variable=self.show_pc_on_map, command=self._redraw_map)
        self.show_pc_checkbox.pack(anchor="w", pady=2)

        self.report_checkbox = ttk.Checkbutton(generali_frame, text="Genera Report Coordinate", variable=self.generate_report_var)
        self.report_checkbox.pack(anchor="w", pady=2)

        self.generate_las_axis_button = ttk.Button(
            generali_frame,
            text="Calcola traiettoria dal LAS",
            command=self._start_generate_las_axis
        )
        self.generate_las_axis_button.pack(anchor="w", pady=2)
        ttk.Label(generali_frame, text="Nome strada:").pack(anchor="w", pady=(8,0))
        ttk.Entry(generali_frame, textvariable=self.road_name_var, width=22).pack(fill=tk.X)
        ttk.Label(generali_frame, text="Km iniziale:").pack(anchor="w", pady=(4,0))
        ttk.Entry(generali_frame, textvariable=self.km_start_var, width=22).pack(fill=tk.X)
        ttk.Label(generali_frame, text="Km finale:").pack(anchor="w", pady=(4,0))
        ttk.Entry(generali_frame, textvariable=self.km_end_var, width=22).pack(fill=tk.X)

        # --- SEZIONE 2: FILE ---
        input_frame = ttk.LabelFrame(top_container, text="2. Seleziona File", padding="10")
        input_frame.grid(row=0, column=1, sticky="nsew")

        # Traiettoria
        ttk.Label(input_frame, text="Traiettoria (.csv):").pack(anchor=tk.W)
        traj_frame = ttk.Frame(input_frame)
        traj_frame.pack(fill=tk.X)
        self.traj_path_var = tk.StringVar()
        ttk.Entry(traj_frame, textvariable=self.traj_path_var).pack(side=tk.LEFT, expand=True, fill=tk.X)
        self.load_traj_button = ttk.Button(traj_frame, text="...", command=self._load_trajectory, width=3)
        self.load_traj_button.pack(side=tk.LEFT, padx=(5,0))

        # Nuvola di Punti
        ttk.Label(input_frame, text="Nuvola/e (.las):").pack(anchor=tk.W, pady=(10,0))
        pc_frame = ttk.Frame(input_frame)
        pc_frame.pack(fill=tk.X)
        self.pc_path_var = tk.StringVar()
        ttk.Entry(pc_frame, textvariable=self.pc_path_var).pack(side=tk.LEFT, expand=True, fill=tk.X)
        self.load_pc_button = ttk.Button(pc_frame, text="...", command=self._start_load_point_cloud, width=3)
        self.load_pc_button.pack(side=tk.LEFT, padx=(5,0))
        ttk.Label(input_frame, text="Riproiezione nuvola:").pack(anchor=tk.W, pady=(10,0))
        reproj_frame = ttk.Frame(input_frame)
        reproj_frame.pack(fill=tk.X)
        self.reproject_utm_combo = ttk.Combobox(
            reproj_frame, textvariable=self.reproject_utm_var, state='readonly', width=24,
            values=['UTM 32N - EPSG:32632', 'UTM 33N - EPSG:32633', 'UTM 34N - EPSG:32634'])
        self.reproject_utm_combo.pack(side=tk.LEFT, expand=True, fill=tk.X)
        self.reproject_button = ttk.Button(
            reproj_frame, text="Riproietta nuvola", command=self._start_reproject_point_cloud)
        self.reproject_button.pack(side=tk.LEFT, padx=(5,0))
        self.export_pc_button = ttk.Button(
            reproj_frame, text="Esporta nuvola", command=self._start_export_point_cloud)
        self.export_pc_button.pack(side=tk.LEFT, padx=(5,0))
        ttk.Label(input_frame, textvariable=self.reproject_progress_var).pack(anchor=tk.W)
        
        ttk.Label(input_frame, text="Cartella Destinazione:").pack(anchor=tk.W, pady=(10,0))
        out_frame = ttk.Frame(input_frame)
        out_frame.pack(fill=tk.X)
        self.out_dir_var = tk.StringVar()
        ttk.Entry(out_frame, textvariable=self.out_dir_var).pack(side=tk.LEFT, expand=True, fill=tk.X)
        self.select_out_button = ttk.Button(out_frame, text="...", command=self._select_output_dir, width=3)
        self.select_out_button.pack(side=tk.LEFT, padx=(5,0))
        
        # --- Contenitore per sezioni 3 e 4 ---
        middle_container = ttk.Frame(controls_frame)
        middle_container.pack(fill=tk.X, pady=15, anchor="n")
        middle_container.columnconfigure(0, weight=1)
        middle_container.columnconfigure(1, weight=1, pad=5)

        # --- SEZIONE 3: PARAMETRI PROFILI ---
        params_frame = ttk.LabelFrame(middle_container, text="3. Parametri Profili", padding="10")
        params_frame.grid(row=0, column=0, sticky="nsew")
        self.interval_entry = self._create_param_entry(params_frame, "Intervallo (m):", self.interval_var)
        self.width_entry = self._create_param_entry(params_frame, "Larghezza (m):", self.width_var)
        self.thickness_entry = self._create_param_entry(params_frame, "Spessore (m):", self.thickness_var)
        
        # --- SEZIONE 4: OPZIONI ANTEPRIMA ---
        preview_options_frame = ttk.LabelFrame(middle_container, text="4. Opzioni Anteprima", padding="10")
        preview_options_frame.grid(row=0, column=1, sticky="nsew")
        self.preview_point_size_entry = self._create_param_entry(preview_options_frame, "Dimensione Punti:", self.preview_point_size_var)
        self.preview_bg_color_combo = self._create_combobox(preview_options_frame, "Colore Sfondo:", self.preview_bg_color_var, ['white', 'black', 'gray'], command=self._update_previews)
        self.preview_point_color_combo = self._create_combobox(preview_options_frame, "Colore Punti (Def):", self.preview_point_color_var, ['black', 'blue', 'green', 'red'], command=self._update_previews)


        # --- SEZIONE 5: OPZIONI DI OUTPUT ---
        output_options_frame = ttk.LabelFrame(controls_frame, text="5. Opzioni di Output", padding="10")
        output_options_frame.pack(fill=tk.X, pady=15, anchor="n")
        output_options_frame.columnconfigure(0, weight=1)
        output_options_frame.columnconfigure(1, weight=1)

        # Tipo di Esportazione
        export_types = ['Immagine', 'Dati Geometrici (DXF)', 'Dati Geometrici (LAS)', 'Dati Geometrici (CSV)']
        self.export_type_combo = self._create_combobox(output_options_frame, "Tipo Esportazione:", self.export_type_var, export_types, grid_row=0, grid_col=0, command=self._on_export_type_change)

        # Colonna Sinistra
        self.output_point_size_entry = self._create_param_entry(output_options_frame, "Dimensione Punti:", self.output_point_size_var, grid_row=1, grid_col=0)
        self.output_bg_color_combo = self._create_combobox(output_options_frame, "Colore Sfondo:", self.output_bg_color_var, ['white', 'black', 'transparent'], grid_row=2, grid_col=0)
        self.colormap_combo = self._create_combobox(output_options_frame, "Mappa Colori:", self.colormap_var, ['viridis', 'plasma', 'inferno', 'magma', 'gray'], grid_row=3, grid_col=0)
        self.report_format_combo = self._create_combobox(output_options_frame, "Formato Report:", self.report_format_var, ['.txt', '.csv'], grid_row=4, grid_col=0)

        # Colonna Destra
        self.dpi_combo = self._create_combobox(output_options_frame, "Risoluzione (DPI):", self.dpi_var, ['150', '300', '600'], grid_row=1, grid_col=1)
        self.output_point_color_combo = self._create_combobox(output_options_frame, "Colore Punti (Def):", self.output_point_color_var, ['black', 'blue', 'green', 'red'], grid_row=2, grid_col=1)
        self.image_format_combo = self._create_combobox(output_options_frame, "Formato Immagine:", self.image_format_var, ['.jpg', '.png', '.tif'], grid_row=3, grid_col=1)
        self.delimiter_combo = self._create_combobox(output_options_frame, "Delimitatore Report:", self.report_delimiter_var, [';', ',', 'Tab'], grid_row=4, grid_col=1)


        # --- SEZIONE 6: AZIONI ---
        actions_frame = ttk.LabelFrame(controls_frame, text="6. Azioni", padding="10")
        actions_frame.pack(fill=tk.X, pady=15, anchor="n")
        self.preview_button = ttk.Button(actions_frame, text="Visualizza Anteprima Profili", command=self._preview_profiles)
        self.preview_button.pack(fill=tk.X, pady=(0, 5))
        self.extract_button = ttk.Button(actions_frame, text="Estrai e Salva Profili Selezionati", command=self._start_extract_and_save_all)
        self.extract_button.pack(fill=tk.X)
        self.stop_button = ttk.Button(actions_frame, text="Interrompi estrazione",
                                      command=self._request_stop, state="disabled")
        self.stop_button.pack(fill=tk.X, pady=(5, 0))
        self.extract_progress = ttk.Progressbar(actions_frame, orient="horizontal",
                                                mode="determinate", maximum=100)
        self.extract_progress.pack(fill=tk.X, pady=(5, 0))

        # Intervallo profili
        range_frame = ttk.Frame(actions_frame)
        range_frame.pack(fill=tk.X, pady=5)
        ttk.Label(range_frame, text="Da Profilo N:").pack(side=tk.LEFT)
        self.range_start_entry = ttk.Entry(range_frame, textvariable=self.profile_range_start, width=8)
        self.range_start_entry.pack(side=tk.LEFT, padx=5)
        ttk.Label(range_frame, text="A:").pack(side=tk.LEFT)
        self.range_end_entry = ttk.Entry(range_frame, textvariable=self.profile_range_end, width=8)
        self.range_end_entry.pack(side=tk.LEFT, padx=5)


        log_frame = ttk.LabelFrame(controls_frame, text="Log", padding="10")
        log_frame.pack(fill=tk.BOTH, expand=True, pady=5, anchor="n")
        self.log_text = tk.Text(log_frame, height=10, state='disabled', wrap=tk.WORD)
        log_scrollbar = ttk.Scrollbar(log_frame, orient="vertical", command=self.log_text.yview)
        self.log_text.config(yscrollcommand=log_scrollbar.set)
        log_scrollbar.pack(side=tk.RIGHT, fill=tk.Y)
        self.log_text.pack(fill=tk.BOTH, expand=True)

        plots_frame = ttk.Frame(extraction_tab, padding="10")
        plots_frame.pack(side=tk.RIGHT, expand=True, fill=tk.BOTH)

        map_frame = ttk.LabelFrame(plots_frame, text="Mappa 2D - Anteprima Traiettoria e Profili", padding="10")
        map_frame.pack(fill=tk.BOTH, expand=True, pady=(0, 10))
        self.fig_map, self.ax_map = plt.subplots()
        self.ax_map.set_aspect('equal', adjustable='box')
        self.ax_map.axis('off')
        self.fig_map.tight_layout()
        self.canvas_map = FigureCanvasTkAgg(self.fig_map, master=map_frame)
        self.canvas_map.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.canvas_map.mpl_connect('pick_event', self._on_pick)

        profile_plot_frame = ttk.LabelFrame(plots_frame, text="Grafico del Profilo Selezionato", padding="10")
        profile_plot_frame.pack(fill=tk.BOTH, expand=True)
        
        self.fig_profile, self.ax_profile = plt.subplots()
        self.ax_profile.set_aspect('equal', adjustable='box')
        self.ax_profile.axis('off')
        self.fig_profile.tight_layout()
        self.canvas_profile = FigureCanvasTkAgg(self.fig_profile, master=profile_plot_frame)
        self.canvas_profile.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        
        self.save_single_button = ttk.Button(profile_plot_frame, text="Salva Profilo Attuale", command=self._save_single_profile, state="disabled")
        self.save_single_button.pack(pady=5)

        # Costruzione effettiva della seconda scheda
        self._setup_clearance_tab(clearance_tab)

    def _setup_clearance_tab(self, parent):
        parent.columnconfigure(1, weight=1)
        parent.rowconfigure(0, weight=1)
        controls_container = ttk.Frame(parent)
        controls_container.grid(row=0, column=0, sticky="ns")
        controls_canvas = tk.Canvas(controls_container, width=470, highlightthickness=0)
        controls_scroll = ttk.Scrollbar(controls_container, orient="vertical", command=controls_canvas.yview)
        controls = ttk.Frame(controls_canvas, padding=10)
        controls.bind("<Configure>", lambda e: controls_canvas.configure(scrollregion=controls_canvas.bbox("all")))
        controls_canvas.create_window((0, 0), window=controls, anchor="nw")
        controls_canvas.configure(yscrollcommand=controls_scroll.set)
        controls_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        controls_scroll.pack(side=tk.RIGHT, fill=tk.Y)
        display = ttk.Frame(parent, padding=10)
        display.grid(row=0, column=1, sticky="nsew")

        files = ttk.LabelFrame(controls, text="1. Sezioni DXF", padding=10)
        files.pack(fill=tk.X, pady=(0, 8))
        for label, var, command in (("Cartella input:", self.cl_input_var, self._choose_cl_input),
                                    ("Cartella output:", self.cl_output_var, self._choose_cl_output)):
            ttk.Label(files, text=label).pack(anchor="w")
            row = ttk.Frame(files); row.pack(fill=tk.X, pady=(0, 5))
            ttk.Entry(row, textvariable=var, width=38).pack(side=tk.LEFT, fill=tk.X, expand=True)
            ttk.Button(row, text="...", width=3, command=command).pack(side=tk.LEFT, padx=(5, 0))

        ttk.Label(files, text="Nome strada:").pack(anchor="w")
        ttk.Entry(files, textvariable=self.road_name_var).pack(fill=tk.X, pady=(0,4))
        km_row = ttk.Frame(files); km_row.pack(fill=tk.X, pady=(0,5))
        ttk.Label(km_row, text="Km iniziale:").pack(side=tk.LEFT)
        ttk.Entry(km_row, textvariable=self.km_start_var, width=12).pack(side=tk.LEFT, padx=(4,10))
        ttk.Label(km_row, text="Km finale:").pack(side=tk.LEFT)
        ttk.Entry(km_row, textvariable=self.km_end_var, width=12).pack(side=tk.LEFT, padx=(4,0))

        road = ttk.LabelFrame(controls, text="2. Riconoscimento piano bitumato", padding=10)
        road.pack(fill=tk.X, pady=(0, 8))
        self._create_combobox(road, "Metodo:", self.cl_detection_mode_var,
                              ["Automatico da traiettoria", "Intervallo manuale"])
        for label, var in [
            ("Limite ricerca SX [m]:", self.cl_xmin_var), ("Limite ricerca DX [m]:", self.cl_xmax_var),
            ("Semilarghezza seed [m]:", self.cl_seed_halfwidth_var), ("Cella trasversale [m]:", self.cl_cell_width_var),
            ("Percentile superficie:", self.cl_percentile_var), ("Tolleranza RANSAC [m]:", self.cl_tolerance_var),
            ("Salto quota max [m]:", self.cl_max_step_var), ("Pendenza locale max:", self.cl_max_slope_var),
            ("Residuo modello max [m]:", self.cl_model_tolerance_var), ("Celle vuote ammesse:", self.cl_gap_cells_var)]:
            self._create_param_entry(road, label, var)

        vehicle = ttk.LabelFrame(controls, text="3. Corridoio mezzo pesante", padding=10)
        vehicle.pack(fill=tk.X, pady=(0, 8))
        ttk.Checkbutton(vehicle, text="Attiva calcolo corridoio mezzo pesante",
                        variable=self.cl_enable_vehicle_corridor_var).pack(anchor="w", pady=(0, 5))
        self._create_combobox(vehicle, "Posizione:", self.cl_vehicle_mode_var,
                              ["Centrata sulla traiettoria", "Posizione ottimale"])
        for label, var in [("Larghezza mezzo [m]:", self.cl_vehicle_width_var),
                           ("Margine per lato [m]:", self.cl_lateral_margin_var),
                           ("Passo traslazione [m]:", self.cl_center_step_var)]:
            self._create_param_entry(vehicle, label, var)

        obstacle = ttk.LabelFrame(controls, text="4. Ricerca ostacoli", padding=10)
        obstacle.pack(fill=tk.X, pady=(0, 8))
        for label, var in [("H ricerca min [m]:", self.cl_hmin_var), ("H ricerca max [m]:", self.cl_hmax_var),
                           ("Bin ostacoli [m]:", self.cl_obstacle_bin_var), ("Punti minimi/bin:", self.cl_min_points_var),
                           ("Persistenza sezioni:", self.cl_persistence_var),
                           ("Tolleranza H persist. [m]:", self.cl_persistence_tolerance_var)]:
            self._create_param_entry(obstacle, label, var)

        gaps = ttk.LabelFrame(controls, text="5. Superamento interferenze", padding=10)
        gaps.pack(fill=tk.X, pady=(0, 8))
        ttk.Checkbutton(gaps, text="Ricostruisci buchi compatibili nel bitume", variable=self.cl_bridge_gaps_var).pack(anchor="w")
        self._create_param_entry(gaps, "Buco max [m]:", self.cl_bridge_max_gap_var)
        self._create_param_entry(gaps, "Dislivello max [m]:", self.cl_bridge_max_dz_var)

        view = ttk.LabelFrame(controls, text="6. Visualizzazione", padding=10)
        view.pack(fill=tk.X, pady=(0, 8))
        self._create_param_entry(view, "Asse X min [m]:", self.cl_plot_xmin_var)
        self._create_param_entry(view, "Asse X max [m]:", self.cl_plot_xmax_var)
        self._create_param_entry(view, "Offset verticale ± [m]:", self.cl_plot_y_offset_var)
        self._create_combobox(view, "Scala sezione:", self.cl_section_display_mode_var, ["Leggibile", "Metrica 1:1"], command=lambda e: self._refresh_clearance_plot())
        for text, var in [("Punti sezione", self.cl_show_raw_points_var), ("Piano bitumato", self.cl_show_road_var),
                          ("Bordi bitume", self.cl_show_road_bounds_var), ("Corridoio mezzo", self.cl_show_vehicle_var),
                          ("Altezza/ostacolo critico", self.cl_show_critical_var)]:
            ttk.Checkbutton(view, text=text, variable=var, command=self._refresh_clearance_plot).pack(anchor="w")

        self.calculate_clearance_button = ttk.Button(
            controls, text="Calcola altezza transitabile", command=self._calculate_clearances)
        self.calculate_clearance_button.pack(fill=tk.X, pady=4)
        ttk.Button(controls, text="Esporta riepilogo CSV", command=self._export_clearance_csv).pack(fill=tk.X, pady=4)
        ttk.Button(controls, text="Esporta punti critici KML", command=self._export_clearance_kml).pack(fill=tk.X, pady=4)
        self.cl_progress_bar = ttk.Progressbar(
            controls, variable=self.cl_progress_var, maximum=100, mode="determinate")
        self.cl_progress_bar.pack(fill=tk.X, pady=(8, 2))
        ttk.Label(controls, textvariable=self.cl_progress_text_var).pack(anchor="w", pady=(0, 4))

        table_box = ttk.LabelFrame(display, text="Risultati", padding=8)
        table_box.pack(fill=tk.X)
        filter_bar = ttk.Frame(table_box)
        filter_bar.pack(fill=tk.X, pady=(0, 6))
        ttk.Label(filter_bar, text="Stato:").pack(side=tk.LEFT)
        self.cl_filter_status_combo = ttk.Combobox(filter_bar, textvariable=self.cl_filter_status_var,
            values=["Tutti"], state="readonly", width=18)
        self.cl_filter_status_combo.pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="Classe:").pack(side=tk.LEFT)
        self.cl_filter_class_combo = ttk.Combobox(filter_bar, textvariable=self.cl_filter_class_var,
            values=["Tutte"], state="readonly", width=20)
        self.cl_filter_class_combo.pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="Altezza:").pack(side=tk.LEFT)
        ttk.Combobox(filter_bar, textvariable=self.cl_filter_height_var, state="readonly", width=17,
            values=["Tutte", "< 4.00 m", "4.00 - 4.50 m", "4.50 - 5.00 m",
                    "5.00 - 5.50 m", ">= 5.50 m", "LIBERA"]).pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="H min:").pack(side=tk.LEFT)
        ttk.Entry(filter_bar, textvariable=self.cl_filter_hmin_var, width=7).pack(side=tk.LEFT, padx=(3, 5))
        ttk.Label(filter_bar, text="H max:").pack(side=tk.LEFT)
        ttk.Entry(filter_bar, textvariable=self.cl_filter_hmax_var, width=7).pack(side=tk.LEFT, padx=(3, 8))
        ttk.Label(filter_bar, text="File:").pack(side=tk.LEFT)
        ttk.Entry(filter_bar, textvariable=self.cl_filter_file_var, width=15).pack(side=tk.LEFT, padx=(3, 8))
        ttk.Button(filter_bar, text="Applica", command=self._apply_clearance_filters).pack(side=tk.LEFT, padx=2)
        ttk.Button(filter_bar, text="Azzera", command=self._reset_clearance_filters).pack(side=tk.LEFT, padx=2)

        cols = ("file", "left", "right", "width", "height", "offset", "critical", "class", "status")
        self.clearance_tree = ttk.Treeview(table_box, columns=cols, show="headings", height=5)
        definitions = [("file", "File DXF", 175), ("left", "Bitume SX", 75), ("right", "Bitume DX", 75),
                       ("width", "Largh. [m]", 75), ("height", "H libera [m]", 90),
                       ("offset", "Offset mezzo", 85), ("critical", "X critico", 75),
                       ("class", "Classe ostacolo", 145), ("status", "Stato", 145)]
        for col, title, width in definitions:
            self.clearance_tree.heading(col, text=title)
            self.clearance_tree.column(col, width=width, anchor="center")
        self.clearance_tree.pack(fill=tk.X, expand=True)
        self.clearance_tree.bind("<<TreeviewSelect>>", self._show_clearance_result)

        graph_actions = ttk.LabelFrame(display, text="Grafico sezione", padding=6)
        graph_actions.pack(fill=tk.X, pady=(8, 0))
        ttk.Label(graph_actions, text="Formato:").pack(side=tk.LEFT)
        ttk.Combobox(graph_actions, textvariable=self.cl_graph_export_format_var,
                     values=['.png', '.jpg', '.tif'], state='readonly', width=7).pack(side=tk.LEFT, padx=(4, 10))
        ttk.Label(graph_actions, text="DPI:").pack(side=tk.LEFT)
        ttk.Combobox(graph_actions, textvariable=self.cl_graph_export_dpi_var,
                     values=['150', '200', '300', '600'], state='readonly', width=7).pack(side=tk.LEFT, padx=(4, 10))
        ttk.Button(graph_actions, text="Esporta grafico selezionato", command=self._export_selected_clearance_graph).pack(side=tk.LEFT, padx=4)
        ttk.Button(graph_actions, text="Esporta tutti i grafici", command=self._export_all_clearance_graphs).pack(side=tk.LEFT, padx=4)

        section_box = ttk.LabelFrame(display, text="Sezione trasversale e altezza libera", padding=5)
        section_box.pack(fill=tk.BOTH, expand=True, pady=(8, 0))
        self.fig_clearance, self.ax_clearance = plt.subplots(figsize=(11, 7))
        self.canvas_clearance = FigureCanvasTkAgg(self.fig_clearance, master=section_box)
        self.section_toolbar_frame = ttk.Frame(section_box)
        self.section_toolbar_frame.pack(side=tk.TOP, fill=tk.X)
        self.section_toolbar = NavigationToolbar2Tk(self.canvas_clearance, self.section_toolbar_frame, pack_toolbar=False)
        self.section_toolbar.update(); self.section_toolbar.pack(side=tk.LEFT, fill=tk.X)
        ttk.Button(self.section_toolbar_frame, text="Ripristina vista", command=self._refresh_clearance_plot).pack(side=tk.RIGHT, padx=4)
        self.canvas_clearance.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.ax_clearance.set_xlabel("Ascissa trasversale [m]")
        self.ax_clearance.set_ylabel("Quota [m]")
        self.ax_clearance.grid(True, alpha=0.3); self.canvas_clearance.draw()

    def _safe_route_token(self, value):
        value = re.sub(r"[^A-Za-z0-9._+-]+", "_", str(value).strip())
        return value.strip("_.")

    def _route_reference(self):
        road = self._safe_route_token(self.road_name_var.get())
        km0 = self._safe_route_token(self.km_start_var.get())
        km1 = self._safe_route_token(self.km_end_var.get())
        parts = [p for p in (road, ("KM_"+km0) if km0 else "", km1) if p]
        return "_".join(parts) if parts else ""

    def _route_fields(self):
        return {"nome_strada": self.road_name_var.get().strip(),
                "km_iniziale": self.km_start_var.get().strip(),
                "km_finale": self.km_end_var.get().strip()}

    def _find_clearance_dxf(self, filename):
        root = self.cl_input_var.get().strip()
        if not root or not os.path.isdir(root): return None
        direct = os.path.join(root, filename)
        if os.path.isfile(direct): return direct
        target = filename.lower()
        for current, _, files in os.walk(root):
            for name in files:
                if name.lower() == target:
                    return os.path.join(current, name)
        return None

    def _current_clearance_params(self):
        f = lambda var: _parse_float(var.get())
        i = lambda var: int(str(var.get()).strip())
        return {"xmin": f(self.cl_xmin_var), "xmax": f(self.cl_xmax_var),
                "seed_halfwidth": f(self.cl_seed_halfwidth_var), "cell": f(self.cl_cell_width_var),
                "percentile": f(self.cl_percentile_var), "ransac": f(self.cl_tolerance_var),
                "max_step": f(self.cl_max_step_var), "max_slope": f(self.cl_max_slope_var),
                "model_tolerance": f(self.cl_model_tolerance_var), "gap_cells": i(self.cl_gap_cells_var),
                "vehicle_enabled": self.cl_enable_vehicle_corridor_var.get(),
                "vehicle_width": f(self.cl_vehicle_width_var), "margin": f(self.cl_lateral_margin_var),
                "vehicle_mode": self.cl_vehicle_mode_var.get(), "center_step": f(self.cl_center_step_var),
                "hmin": f(self.cl_hmin_var), "hmax": f(self.cl_hmax_var),
                "obstacle_bin": f(self.cl_obstacle_bin_var), "min_points": i(self.cl_min_points_var),
                "persistence": i(self.cl_persistence_var),
                "persistence_tolerance": f(self.cl_persistence_tolerance_var),
                "bridge_gaps": self.cl_bridge_gaps_var.get(), "bridge_max_gap": f(self.cl_bridge_max_gap_var),
                "bridge_max_dz": f(self.cl_bridge_max_dz_var), "detection_mode": self.cl_detection_mode_var.get()}

    def _load_existing_profile_for_result(self, result_index):
        result = self.clearance_results[result_index]
        filename = result.get("file", "")
        cached = self._clearance_dxf_cache.get(filename)
        if cached is not None:
            self._clearance_dxf_cache.move_to_end(filename)
            result.update(cached); return True
        path = self._find_clearance_dxf(filename)
        if path is None: return False
        try:
            full = self._analyze_clearance_dxf(path, self._current_clearance_params())
            # Keep authoritative report values, restore only arrays needed by the graph.
            graph_keys = ("points", "road_x", "road_z", "road_bridged", "obstacle_x", "clearance", "obstacle_z")
            payload = {k: full[k] for k in graph_keys if k in full}
            # Borders from report remain preferred; use calculated only when missing.
            for k in ("road_left", "road_right", "road_width", "corridor_width"):
                if not np.isfinite(result.get(k, np.nan)): payload[k] = full.get(k, np.nan)
            self._clearance_dxf_cache[filename] = payload
            while len(self._clearance_dxf_cache) > 20:
                self._clearance_dxf_cache.popitem(last=False)
            result.update(payload); return True
        except Exception as exc:
            self.cl_progress_text_var.set(f"Profilo {filename} non visualizzabile: {exc}")
            return False

    def _choose_cl_input(self):
        folder = filedialog.askdirectory(title="Seleziona la cartella delle sezioni DXF")
        if folder:
            self.cl_input_var.set(folder)
            self._clearance_dxf_cache.clear()
            if not self.cl_output_var.get():
                self.cl_output_var.set(os.path.join(folder, "ALTEZZE_LIBERE"))
            self._load_clearance_report_from_folder(folder)

    def _find_clearance_report(self, folder):
        """Trova il riepilogo anche quando il nome ha il prefisso strada/km (v20 non lo trovava)."""
        candidates = []
        for sub in (folder, os.path.join(folder, "ALTEZZE_LIBERE")):
            exact = os.path.join(sub, "riepilogo_altezze_transitabili.csv")
            if os.path.isfile(exact):
                candidates.append(exact)
            candidates.extend(sorted(glob.glob(os.path.join(glob.escape(sub), "*_riepilogo_altezze_transitabili.csv")),
                                     key=os.path.getmtime, reverse=True))
            if candidates:
                break
        return candidates[0] if candidates else None

    def _load_clearance_report_from_folder(self, folder):
        """Carica il riepilogo esistente senza ricalcolare le sezioni DXF."""
        report = self._find_clearance_report(folder)
        if report is None:
            count = len([f for f in os.listdir(folder) if f.lower().endswith('.dxf')])
            self.cl_progress_text_var.set(f"Cartella caricata: {count} DXF; nessun report disponibile")
            return
        try:
            df = pd.read_csv(report, sep=';', decimal=',')
            required = {'file', 'stato'}
            if not required.issubset(df.columns):
                raise ValueError("colonne obbligatorie mancanti: file, stato")
            results = []
            def flag(value):
                # bool(NaN) e bool("False") valgono True: interpretazione esplicita.
                if isinstance(value, (bool, np.bool_)): return bool(value)
                if value is None or (isinstance(value, float) and np.isnan(value)): return False
                return str(value).strip().lower() in ("true", "1", "si", "sì", "yes", "vero")
            for _, row in df.iterrows():
                def number(name, default=np.nan):
                    value = row.get(name, default)
                    try: return float(value) if pd.notna(value) else default
                    except Exception: return default
                h = number('altezza_transitabile_m')
                offset = number('offset_centro_mezzo_m')
                critical = number('x_ostacolo_critico_m')
                critical_z = number('quota_ostacolo_critico_m')
                # Anche "LIBERO SU BITUME" e un risultato libero (v20 lo perdeva al ricaricamento).
                is_free = str(row.get('stato', '')).strip().upper().startswith('LIBERO')
                vehicle = None if not np.isfinite(h) and not is_free else (
                    np.inf if is_free and not np.isfinite(h) else h,
                    offset, critical, critical_z)
                results.append({'file': str(row['file']), 'road_left': number('bordo_bitume_sx_m'),
                    'road_right': number('bordo_bitume_dx_m'), 'road_width': number('larghezza_bitume_m'),
                    'corridor_width': number('larghezza_corridoio_m'), 'vehicle': vehicle,
                    'vehicle_enabled': flag(row.get('calcolo_corridoio_attivo', False)),
                    'calculation_mode': str(row.get('modalita_calcolo_altezza','')),
                    'rmse': number('rmse_piano_stradale_m'),
                    'persistent': flag(row.get('ostacolo_persistente', False)),
                    'obstacle_class': str(row.get('classe_ostacolo','NON CLASSIFICATO')),
                    'filter_reason': str(row.get('motivo_classificazione','')),
                    'false_positive_suspect': flag(row.get('sospetto_falso_positivo', False)),
                    'profile_index': int(number('indice_profilo', len(results)+1))-1,
                    'map_x': number('coordinata_x_asse'), 'map_y': number('coordinata_y_asse'),
                    'map_z': number('quota_z_asse'), 'longitude_wgs84': number('longitudine_wgs84'),
                    'latitude_wgs84': number('latitudine_wgs84'),
                    'status': str(row.get('stato','')), 'report_only': True})
            self.clearance_results = results
            if len(df):
                for column, variable in (("nome_strada", self.road_name_var),
                                         ("km_iniziale", self.km_start_var),
                                         ("km_finale", self.km_end_var)):
                    if column in df.columns and pd.notna(df.iloc[0].get(column)):
                        variable.set(str(df.iloc[0][column]))
            self.clearance_report_crs = None
            for crs_column in ("crs_asse", "epsg", "crs"):
                if crs_column in df.columns and len(df) and pd.notna(df.iloc[0].get(crs_column)):
                    try: self.clearance_report_crs = CRS.from_user_input(str(df.iloc[0][crs_column])) if CRS is not None else None
                    except Exception: self.clearance_report_crs = None
                    break
            self.clearance_report_mode = True
            self._refresh_clearance_status_values()
            self._apply_clearance_filters()
            self.cl_progress_var.set(100.0)
            self.cl_progress_text_var.set(f"Report caricato: {len(results)} risultati - {os.path.basename(report)}")
        except Exception as exc:
            self.cl_progress_text_var.set("Errore caricamento report")
            messagebox.showerror("Report Altezze Libere", f"Impossibile caricare il report:\n{exc}")

    def _refresh_clearance_status_values(self):
        statuses = sorted({str(r.get('status','')).strip() for r in self.clearance_results if str(r.get('status','')).strip()})
        self.cl_filter_status_combo['values'] = ['Tutti'] + statuses
        classes = sorted({str(r.get('obstacle_class','')).strip() for r in self.clearance_results if str(r.get('obstacle_class','')).strip()})
        self.cl_filter_class_combo['values'] = ['Tutte'] + classes
        if self.cl_filter_status_var.get() not in self.cl_filter_status_combo['values']:
            self.cl_filter_status_var.set('Tutti')

    def _clearance_result_height(self, result):
        vehicle = result.get('vehicle')
        return float(vehicle[0]) if vehicle and np.isfinite(vehicle[0]) else (np.inf if vehicle else np.nan)

    def _apply_clearance_filters(self):
        try:
            hmin = float(self.cl_filter_hmin_var.get().replace(',', '.')) if self.cl_filter_hmin_var.get().strip() else None
            hmax = float(self.cl_filter_hmax_var.get().replace(',', '.')) if self.cl_filter_hmax_var.get().strip() else None
        except ValueError:
            messagebox.showerror("Filtri", "H min e H max devono essere numeri validi"); return
        status_filter = self.cl_filter_status_var.get()
        class_filter = self.cl_filter_class_var.get()
        height_filter = self.cl_filter_height_var.get()
        file_filter = self.cl_filter_file_var.get().strip().lower()
        selected = []
        for i, result in enumerate(self.clearance_results):
            status = str(result.get('status',''))
            h = self._clearance_result_height(result)
            if status_filter != 'Tutti' and status != status_filter: continue
            if class_filter != 'Tutte' and str(result.get('obstacle_class','')) != class_filter: continue
            if file_filter and file_filter not in str(result.get('file','')).lower(): continue
            if hmin is not None and (not np.isfinite(h) or h < hmin): continue
            if hmax is not None and (not np.isfinite(h) or h > hmax): continue
            if height_filter == '< 4.00 m' and not (np.isfinite(h) and h < 4.0): continue
            if height_filter == '4.00 - 4.50 m' and not (np.isfinite(h) and 4.0 <= h < 4.5): continue
            if height_filter == '4.50 - 5.00 m' and not (np.isfinite(h) and 4.5 <= h < 5.0): continue
            if height_filter == '5.00 - 5.50 m' and not (np.isfinite(h) and 5.0 <= h < 5.5): continue
            if height_filter == '>= 5.50 m' and not (np.isfinite(h) and h >= 5.5): continue
            if height_filter == 'LIBERA' and not np.isinf(h): continue
            selected.append(i)
        self.clearance_filtered_indices = selected
        self._populate_clearance_tree(selected)
        self.cl_progress_text_var.set(f"Visualizzati {len(selected)} di {len(self.clearance_results)} risultati")

    def _reset_clearance_filters(self):
        self.cl_filter_status_var.set('Tutti'); self.cl_filter_class_var.set('Tutte'); self.cl_filter_height_var.set('Tutte')
        self.cl_filter_hmin_var.set(''); self.cl_filter_hmax_var.set(''); self.cl_filter_file_var.set('')
        self._apply_clearance_filters()

    def _populate_clearance_tree(self, indices=None):
        children = self.clearance_tree.get_children()
        if children: self.clearance_tree.delete(*children)  # una sola chiamata Tcl
        indices = list(range(len(self.clearance_results))) if indices is None else indices
        for i in indices:
            result = self.clearance_results[i]; vehicle = result.get('vehicle')
            h = self._clearance_result_height(result)
            h_text = 'LIBERA' if np.isinf(h) else (f'{h:.3f}' if np.isfinite(h) else '')
            def fmt(name):
                value = result.get(name, np.nan)
                return f'{value:.2f}' if np.isfinite(value) else ''
            values = (result.get('file',''), fmt('road_left'), fmt('road_right'), fmt('road_width'), h_text,
                      f'{vehicle[1]:.2f}' if vehicle and np.isfinite(vehicle[1]) else '',
                      f'{vehicle[2]:.2f}' if vehicle and np.isfinite(vehicle[2]) else '', result.get('obstacle_class',''), result.get('status',''))
            self.clearance_tree.insert('', tk.END, iid=str(i), values=values)
        if indices:
            iid = str(indices[0]); self.clearance_tree.selection_set(iid); self.clearance_tree.focus(iid); self.clearance_tree.see(iid)

    def _choose_cl_output(self):
        folder = filedialog.askdirectory(title="Seleziona la cartella dei risultati")
        if folder: self.cl_output_var.set(folder)

    def _read_section_dxf(self, path):
        # Percorso rapido (circa 30-50x piu veloce di ezdxf) per i DXF di soli POINT.
        array = _fast_read_point_dxf(path)
        if array is not None:
            array = array[np.isfinite(array).all(axis=1)]
            array = np.unique(np.round(array, 6), axis=0)
            if len(array) < 3: raise ValueError("DXF con meno di 3 punti distinti e finiti")
            return array
        if ezdxf is None: raise RuntimeError("Installare ezdxf con: pip install ezdxf")
        try: doc = ezdxf.readfile(path)
        except Exception as exc: raise ValueError(f"DXF non leggibile ({os.path.basename(path)}): {exc}") from exc
        points=[]
        for entity in doc.modelspace():
            kind=entity.dxftype()
            try:
                if kind=="POINT":
                    q=entity.dxf.location; points.append((float(q.x),float(q.y)))
                elif kind=="LINE":
                    points.extend((float(q.x),float(q.y)) for q in (entity.dxf.start,entity.dxf.end))
                elif kind=="LWPOLYLINE": points.extend((float(q[0]),float(q[1])) for q in entity.get_points("xy"))
                elif kind=="POLYLINE": points.extend((float(v.dxf.location.x),float(v.dxf.location.y)) for v in entity.vertices)
                elif kind=="3DFACE":
                    points.extend((float(getattr(entity.dxf,a).x),float(getattr(entity.dxf,a).y)) for a in ("vtx0","vtx1","vtx2","vtx3"))
                elif kind=="MESH": points.extend((float(q.x),float(q.y)) for q in entity.vertices)
            except (AttributeError,TypeError,ValueError): continue
        if not points:
            kinds=sorted({e.dxftype() for e in doc.modelspace()})
            raise ValueError("DXF senza entita utilizzabili. Entita presenti: "+(", ".join(kinds) if kinds else "nessuna"))
        array=np.asarray(points,dtype=float); array=array[np.isfinite(array).all(axis=1)]
        array=np.unique(np.round(array,6),axis=0)
        if len(array)<3: raise ValueError("DXF con meno di 3 punti distinti e finiti")
        return array

    def _fit_road_ransac(self, x, z, tolerance, trials=500):
        """RANSAC vettoriale: stessa logica, meno overhead Python."""
        if len(x) < 3: raise ValueError("Candidati stradali insufficienti")
        x = np.asarray(x, dtype=float); z = np.asarray(z, dtype=float)
        # Piccoli seed: 500 modelli; seed densi: 250 sono sufficienti e dimezzano il costo.
        trials = min(trials, 250 if len(x) >= 5000 else 500)
        rng = np.random.default_rng(42)
        # Coppie distinte estratte in un'unica chiamata vettoriale (niente ciclo Python).
        first = rng.integers(0, len(x), trials)
        second = (first + rng.integers(1, len(x), trials)) % len(x)
        pairs = np.column_stack((first, second)).astype(np.intp)
        dx = x[pairs[:, 1]] - x[pairs[:, 0]]
        valid = np.abs(dx) >= 1e-12
        if not np.any(valid): raise ValueError("RANSAC non convergente")
        pairs = pairs[valid]; dx = dx[valid]
        slopes = (z[pairs[:, 1]] - z[pairs[:, 0]]) / dx
        intercepts = z[pairs[:, 0]] - slopes*x[pairs[:, 0]]
        # Blocchi per limitare la memoria su sezioni molto dense.
        best_count, best_mean, best_mask = -1, np.inf, None
        block = 128
        for first in range(0, len(slopes), block):
            a = slopes[first:first+block, None]
            b = intercepts[first:first+block, None]
            residuals = np.abs(z[None, :] - (a*x[None, :] + b))
            masks = residuals <= tolerance
            counts = masks.sum(axis=1)
            sums = np.where(masks, residuals, 0.0).sum(axis=1)
            means = np.divide(sums, counts, out=np.full(len(counts), np.inf), where=counts > 0)
            # Massimo numero di inlier; a parita, residuo medio minimo.
            order = np.lexsort((means, -counts))
            k = int(order[0])
            if counts[k] > best_count or (counts[k] == best_count and means[k] < best_mean):
                best_count = int(counts[k]); best_mean = float(means[k]); best_mask = masks[k].copy()
        if best_mask is None or best_mask.sum() < 2: raise ValueError("RANSAC non convergente")
        a, b = np.polyfit(x[best_mask], z[best_mask], 1)
        rmse = float(np.sqrt(np.mean((z[best_mask]-(a*x[best_mask]+b))**2)))
        return float(a), float(b), rmse

    def _build_surface_bins(self, x, z, p):
        """Algoritmo adattivo: maschere V13 su sezioni normali, grouping su sezioni dense."""
        edges = np.arange(p["xmin"], p["xmax"] + p["cell"], p["cell"])
        centers = (edges[:-1] + edges[1:]) * 0.5
        surface = np.full(len(centers), np.nan, dtype=float)
        counts = np.zeros(len(centers), dtype=np.int32)
        # Sotto 50k punti le semplici maschere NumPy hanno overhead inferiore al sort.
        if len(x) < 50000:
            for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
                mask = (x >= lo) & (x < hi)
                count = int(np.count_nonzero(mask))
                counts[i] = count
                if count:
                    surface[i] = float(np.percentile(z[mask], p["percentile"]))
            return centers, surface, counts
        ids = np.floor((x - p["xmin"]) / p["cell"]).astype(np.int32)
        valid = (ids >= 0) & (ids < len(centers))
        if not np.any(valid):
            return centers, surface, counts
        ids_valid, z_valid = ids[valid], z[valid]
        order = np.argsort(ids_valid, kind='stable')
        ids_sorted, z_sorted = ids_valid[order], z_valid[order]
        unique, starts, nums = np.unique(ids_sorted, return_index=True, return_counts=True)
        counts[unique] = nums
        for cell_id, first, num in zip(unique, starts, nums):
            surface[cell_id] = float(np.percentile(z_sorted[first:first + num], p["percentile"]))
        return centers, surface, counts

    def _bridge_surface_gaps(self, centers, surface, counts, p):
        """Ricostruisce soltanto lacune interne, delimitate da bitume valido sui due lati."""
        if not p.get("bridge_gaps", True):
            return surface.copy(), np.zeros(len(surface), dtype=bool)
        out = surface.copy(); bridged = np.zeros(len(surface), dtype=bool)
        valid = np.isfinite(surface) & (counts > 0)
        valid_ids = np.where(valid)[0]
        if len(valid_ids) < 2: return out, bridged
        max_cells = max(1, int(np.floor(p["bridge_max_gap"] / p["cell"] + 1e-9)))
        for left, right in zip(valid_ids[:-1], valid_ids[1:]):
            missing = right-left-1
            if missing <= 0 or missing > max_cells: continue
            span = centers[right]-centers[left]
            if span <= 0: continue
            dz = abs(surface[right]-surface[left])
            slope = dz/span
            if dz <= p["bridge_max_dz"] and slope <= p["max_slope"]:
                ids = np.arange(left+1, right)
                out[ids] = np.interp(centers[ids], [centers[left], centers[right]], [surface[left], surface[right]])
                bridged[ids] = True
        return out, bridged

    def _detect_bituminous_road(self, centers, surface, counts, p):
        surface, bridged = self._bridge_surface_gaps(centers, surface, counts, p)
        seed = (np.abs(centers) <= p["seed_halfwidth"]) & np.isfinite(surface)
        if seed.sum() < 3: raise ValueError("Punti insufficienti intorno alla traiettoria per inizializzare il bitume")
        a, b, rmse = self._fit_road_ransac(centers[seed], surface[seed], p["ransac"])
        compatible = (np.isfinite(surface) &
                      (np.abs(surface-(a*centers+b)) <= p["model_tolerance"]))
        seed_ids = np.where(seed & compatible)[0]
        if len(seed_ids) == 0: raise ValueError("Il seed centrale non è compatibile con il piano stradale")
        accepted = set(seed_ids.tolist())
        left = int(seed_ids.min()); right = int(seed_ids.max())
        for direction in (-1, 1):
            current = left if direction < 0 else right; previous = current; gaps = 0
            while True:
                current += direction
                if current < 0 or current >= len(centers): break
                if not compatible[current]:
                    gaps += 1
                    if gaps > p["gap_cells"]: break
                    continue
                dx = abs(centers[current]-centers[previous])
                dz = abs(surface[current]-surface[previous])
                local_slope = dz/dx if dx > 0 else np.inf
                if dz > p["max_step"] or local_slope > p["max_slope"]:
                    gaps += 1
                    if gaps > p["gap_cells"]: break
                    continue
                accepted.add(current); previous = current; gaps = 0
        accepted = np.array(sorted(accepted), dtype=int)
        if len(accepted) < 3: raise ValueError("Superficie bitumata non riconosciuta")
        left_x = float(centers[accepted.min()] - p["cell"]/2.0)
        right_x = float(centers[accepted.max()] + p["cell"]/2.0)
        road_x = centers[accepted]; road_z = surface[accepted]
        order = np.argsort(road_x); road_x, road_z = road_x[order], road_z[order]
        road_bridged = bridged[accepted][order]
        return left_x, right_x, road_x, road_z, road_bridged, a, b, rmse

    def _road_height(self, values, road_x, road_z):
        return np.interp(values, road_x, road_z, left=road_z[0], right=road_z[-1])

    def _build_obstacle_profile(self, x, z, road_x, road_z, left_x, right_x, p):
        """Profilo ostacoli adattivo con gli stessi criteri della V13."""
        road_at_points = self._road_height(x, road_x, road_z)
        heights = z - road_at_points
        mask = ((x >= left_x) & (x <= right_x) &
                (heights >= p["hmin"]) & (heights <= p["hmax"]))
        edges = np.arange(left_x, right_x + p["obstacle_bin"], p["obstacle_bin"])
        centers = (edges[:-1] + edges[1:]) * 0.5
        clearance = np.full(len(centers), np.nan, dtype=float)
        obstacle_z = np.full(len(centers), np.nan, dtype=float)
        xo, zo, ho = x[mask], z[mask], heights[mask]
        if len(xo) == 0:
            return centers, clearance, obstacle_z
        if len(xo) < 50000:
            for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
                inside = (xo >= lo) & (xo < hi)
                if np.count_nonzero(inside) < p["min_points"]:
                    continue
                local_h = ho[inside]; local_z = zo[inside]
                target = float(np.percentile(local_h, 5.0))
                pos = int(np.argmin(np.abs(local_h - target)))
                clearance[i] = float(local_h[pos]); obstacle_z[i] = float(local_z[pos])
            return centers, clearance, obstacle_z
        ids = np.floor((xo - left_x) / p["obstacle_bin"]).astype(np.int32)
        valid = (ids >= 0) & (ids < len(centers))
        ids, zo, ho = ids[valid], zo[valid], ho[valid]
        order = np.argsort(ids, kind='stable')
        ids, zo, ho = ids[order], zo[order], ho[order]
        unique, starts, nums = np.unique(ids, return_index=True, return_counts=True)
        for bin_id, first, num in zip(unique, starts, nums):
            if num < p["min_points"]: continue
            local_h = ho[first:first + num]
            target = float(np.percentile(local_h, 5.0))
            pos = first + int(np.argmin(np.abs(local_h - target)))
            clearance[bin_id] = float(ho[pos]); obstacle_z[bin_id] = float(zo[pos])
        return centers, clearance, obstacle_z

    def _evaluate_vehicle_corridor(self, obstacle_x, clearance, obstacle_z, left_x, right_x, p):
        """Valutazione adattiva del corridoio, senza cambiare scelta e classificazione."""
        corridor_width = p["vehicle_width"] + 2.0 * p["margin"]
        if right_x - left_x < corridor_width:
            return None, "CARREGGIATA TROPPO STRETTA"
        if p["vehicle_mode"] == "Centrata sulla traiettoria":
            centers = np.asarray([0.0])
        else:
            centers = np.arange(left_x + corridor_width/2.0,
                                right_x - corridor_width/2.0 + p["center_step"]*0.5,
                                p["center_step"])
        centers = centers[((centers-corridor_width/2.0) >= left_x) &
                          ((centers+corridor_width/2.0) <= right_x)]
        if centers.size == 0:
            return None, "CORRIDOIO NON POSIZIONABILE"
        best = None
        # Per poche posizioni/punti, le maschere V13 sono più rapide.
        if centers.size * len(obstacle_x) < 200000:
            for center in centers:
                inside = ((obstacle_x >= center-corridor_width/2.0) &
                          (obstacle_x <= center+corridor_width/2.0) & np.isfinite(clearance))
                if not np.any(inside):
                    candidate = (np.inf, float(center), np.nan, np.nan)
                else:
                    ids = np.where(inside)[0]; pos = ids[int(np.argmin(clearance[inside]))]
                    candidate = (float(clearance[pos]), float(center),
                                 float(obstacle_x[pos]), float(obstacle_z[pos]))
                if best is None or candidate[0] > best[0]: best = candidate
        else:
            finite = np.isfinite(clearance)
            fx, fc, fz = obstacle_x[finite], clearance[finite], obstacle_z[finite]
            if fx.size == 0:
                best = (np.inf, float(centers[0]), np.nan, np.nan)
            else:
                starts = np.searchsorted(fx, centers-corridor_width/2.0, side='left')
                ends = np.searchsorted(fx, centers+corridor_width/2.0, side='right')
                best_h, best_center, best_x, best_z = -np.inf, None, np.nan, np.nan
                for center, first, last in zip(centers, starts, ends):
                    if first >= last:
                        h, cx, cz = np.inf, np.nan, np.nan
                    else:
                        pos = first + int(np.argmin(fc[first:last]))
                        h, cx, cz = float(fc[pos]), float(fx[pos]), float(fz[pos])
                    if h > best_h:
                        best_h, best_center, best_x, best_z = h, float(center), cx, cz
                best = (best_h, best_center, best_x, best_z)
        return best, "LIBERO" if np.isinf(best[0]) else "OK"

    def _evaluate_bitumen_clearance(self, obstacle_x, clearance, obstacle_z, left_x, right_x):
        """Altezza libera minima sull'intera superficie bitumata riconosciuta."""
        inside = (obstacle_x >= left_x) & (obstacle_x <= right_x) & np.isfinite(clearance)
        ids = np.where(inside)[0]
        if len(ids) == 0:
            return (np.inf, 0.0, np.nan, np.nan), "LIBERO SU BITUME"
        local = ids[int(np.argmin(clearance[ids]))]
        # Stessa struttura tuple del risultato corridoio: H, centro/riferimento, X critico, quota ostacolo.
        return (float(clearance[local]), 0.0, float(obstacle_x[local]), float(obstacle_z[local])), "OK - ALTEZZA SU BITUME"

    def _analyze_clearance_dxf(self, path, p):
        pts = self._read_section_dxf(path); x, z = pts[:, 0], pts[:, 1]
        centers, surface, counts = self._build_surface_bins(x, z, p)
        if p["detection_mode"] == "Intervallo manuale":
            valid = np.isfinite(surface) & (counts > 0)
            if valid.sum() < 3: raise ValueError("Piano stradale manuale privo di punti sufficienti")
            road_x, road_z = centers[valid], surface[valid]
            road_bridged = np.zeros(len(road_x), dtype=bool)
            left_x, right_x = p["xmin"], p["xmax"]
            a, b, rmse = self._fit_road_ransac(road_x, road_z, p["ransac"])
        else:
            left_x, right_x, road_x, road_z, road_bridged, a, b, rmse = self._detect_bituminous_road(centers, surface, counts, p)
        obstacle_x, clearance, obstacle_z = self._build_obstacle_profile(x, z, road_x, road_z, left_x, right_x, p)
        if p.get("vehicle_enabled", True):
            vehicle, status = self._evaluate_vehicle_corridor(obstacle_x, clearance, obstacle_z, left_x, right_x, p)
            corridor_width = p["vehicle_width"] + 2*p["margin"]
            calculation_mode = "CORRIDOIO MEZZO"
        else:
            vehicle, status = self._evaluate_bitumen_clearance(obstacle_x, clearance, obstacle_z, left_x, right_x)
            corridor_width = right_x - left_x
            calculation_mode = "INTERO PIANO BITUMATO"
        return {"file": os.path.basename(path), "points": pts, "road_x": road_x, "road_z": road_z, "road_bridged": road_bridged,
                "road_left": left_x, "road_right": right_x, "road_width": right_x-left_x,
                "a": a, "b": b, "rmse": rmse, "obstacle_x": obstacle_x, "clearance": clearance,
                "obstacle_z": obstacle_z, "vehicle": vehicle, "status": status, "persistent": True,
                "corridor_width": corridor_width, "calculation_mode": calculation_mode,
                "vehicle_enabled": p.get("vehicle_enabled", True)}

    def _classify_clearance_candidate(self, result, p):
        """Classificazione prudente: segnala i sospetti senza modificare l'altezza calcolata."""
        vehicle = result.get("vehicle")
        if not vehicle or not np.isfinite(vehicle[0]):
            result["obstacle_class"] = "LIBERO"
            result["filter_reason"] = "Nessun ostacolo finito rilevato"
            result["false_positive_suspect"] = False
            return
        height, center, critical_x, critical_z = vehicle
        left, right = result.get("road_left", np.nan), result.get("road_right", np.nan)
        corridor_width = result.get("corridor_width", 0.0)
        corridor_left = center - corridor_width/2.0
        corridor_right = center + corridor_width/2.0
        edge_distance = min(abs(critical_x-left), abs(right-critical_x)) if np.isfinite(left) and np.isfinite(right) else np.inf
        points = result.get("points")
        ground_connected = False
        cluster_width = np.nan
        local_count = 0
        if points is not None and len(points) and np.isfinite(critical_x):
            x, z = points[:,0], points[:,1]
            road_z = self._road_height(x, result["road_x"], result["road_z"])
            rel = z-road_z
            local = np.abs(x-critical_x) <= 1.6
            object_band = local & (rel >= 0.05) & (rel <= min(4.5, max(2.2, height+0.5)))
            local_count = int(np.count_nonzero(object_band))
            if local_count:
                ox = x[object_band]
                cluster_width = float(np.percentile(ox,95)-np.percentile(ox,5))
            support = local & (rel >= 0.05) & (rel <= 0.45)
            ground_connected = np.count_nonzero(support) >= 5
        # Fuori dal corridoio solo se il punto critico è effettivamente esterno.
        if np.isfinite(critical_x) and (critical_x < corridor_left-0.15 or critical_x > corridor_right+0.15):
            cls, reason, suspect = "LATERALE / FUORI CORRIDOIO", "Punto critico esterno al corridoio del mezzo", True
        elif edge_distance <= 0.25 and not result.get("vehicle_enabled", True):
            cls, reason, suspect = "OGGETTO LATERALE", "Criticità entro 0,25 m dal bordo bitumato", True
        elif ground_connected and np.isfinite(cluster_width) and 1.2 <= cluster_width <= 3.2 and height <= 4.5:
            cls, reason, suspect = "POSSIBILE VEICOLO", f"Cluster collegato al piano; larghezza stimata {cluster_width:.2f} m", True
        elif local_count < max(3, p.get("min_points",2)):
            cls, reason, suspect = "BASSA DENSITA", f"Solo {local_count} punti locali coerenti", True
        else:
            cls, reason, suspect = "OSTACOLO DA VERIFICARE", "Geometria non riconducibile con prudenza a un falso positivo", False
        result["obstacle_class"] = cls
        result["filter_reason"] = reason
        result["false_positive_suspect"] = suspect
        result["ground_connected"] = ground_connected
        result["estimated_object_width"] = cluster_width

    def _refine_false_positive_classification(self, results, p):
        """Integra persistenza, posizione X e quota senza eliminare risultati."""
        tol_h = p.get("persistence_tolerance", 0.40)
        for i, result in enumerate(results):
            self._classify_clearance_candidate(result, p)
            vehicle = result.get("vehicle")
            if not vehicle or not np.isfinite(vehicle[0]):
                continue
            neighbors = []
            for j in (i-1, i+1):
                if 0 <= j < len(results):
                    other = results[j].get("vehicle")
                    if other and np.isfinite(other[0]):
                        same_x = np.isfinite(vehicle[2]) and np.isfinite(other[2]) and abs(other[2]-vehicle[2]) <= 0.50
                        same_h = abs(other[0]-vehicle[0]) <= tol_h
                        same_z = (not np.isfinite(vehicle[3]) or not np.isfinite(other[3]) or abs(other[3]-vehicle[3]) <= 0.40)
                        if same_x and same_h and same_z: neighbors.append(j)
            if not neighbors and result.get("obstacle_class") == "POSSIBILE VEICOLO":
                result["filter_reason"] += "; assenza di continuità geometrica nelle sezioni adiacenti"
            elif neighbors and result.get("obstacle_class") == "OSTACOLO DA VERIFICARE":
                result["obstacle_class"] = "OSTACOLO PERSISTENTE"
                result["filter_reason"] = "Continuità di X, altezza e quota nelle sezioni adiacenti"
                result["false_positive_suspect"] = False

    def _apply_longitudinal_persistence(self, results, p):
        required = p["persistence"]
        if required <= 1: return
        finite = [i for i, r in enumerate(results) if r.get("vehicle") and np.isfinite(r["vehicle"][0])]
        valid = set()
        for i in finite:
            h = results[i]["vehicle"][0]; run = [i]
            j = i-1
            while j >= 0 and results[j].get("vehicle") and np.isfinite(results[j]["vehicle"][0]) and abs(results[j]["vehicle"][0]-h) <= p["persistence_tolerance"]:
                run.append(j); j -= 1
            j = i+1
            while j < len(results) and results[j].get("vehicle") and np.isfinite(results[j]["vehicle"][0]) and abs(results[j]["vehicle"][0]-h) <= p["persistence_tolerance"]:
                run.append(j); j += 1
            if len(run) >= required: valid.update(run)
        for i in finite:
            if i not in valid:
                results[i]["persistent"] = False
                results[i]["status"] = "OSTACOLO ISOLATO"

    def _calculate_clearances(self):
        if self._clearance_running:
            messagebox.showinfo("Calcolo in corso", "Il calcolo delle altezze libere e gia in esecuzione.")
            return
        folder = self.cl_input_var.get().strip()
        if not os.path.isdir(folder): messagebox.showwarning("Input mancante", "Seleziona una cartella DXF valida"); return
        try:
            p = self._current_clearance_params()
            if p["xmin"] >= p["xmax"] or min(p["cell"], p["obstacle_bin"]) <= 0: raise ValueError
            if p["vehicle_enabled"] and min(p["vehicle_width"], p["center_step"]) <= 0: raise ValueError
        except ValueError:
            messagebox.showerror("Parametri", "Inserire parametri numerici validi e positivi"); return
        files = sorted(os.path.join(folder, f) for f in os.listdir(folder) if f.lower().endswith(".dxf"))
        if not files: messagebox.showwarning("DXF", "Nessun file DXF trovato"); return
        self.clearance_results = []
        self._clearance_dxf_cache.clear()
        children = self.clearance_tree.get_children()
        if children: self.clearance_tree.delete(*children)
        self._clearance_running = True
        self.calculate_clearance_button.config(state='disabled')
        self.cl_progress_var.set(0.0)
        self.cl_progress_text_var.set(f"Avvio: 0/{len(files)} sezioni (0%)")
        threading.Thread(target=self._thread_calculate_clearances,
                         args=(files, p), daemon=True).start()

    def _thread_calculate_clearances(self, files, p):
        """Calcola in parallelo su CPU e aggiorna la barra a ogni sezione terminata."""
        total = len(files)
        results = [None] * total
        workers = min(6, max(1, os.cpu_count() or 1), total)
        def analyze(index, path):
            try:
                return index, self._analyze_clearance_dxf(path, p)
            except Exception as exc:
                return index, {"file": os.path.basename(path), "vehicle": None,
                               "status": "ERRORE: "+str(exc), "persistent": False}
        try:
            with ThreadPoolExecutor(max_workers=workers) as executor:
                futures = [executor.submit(analyze, i, path) for i, path in enumerate(files)]
                completed = 0
                for future in as_completed(futures):
                    index, result = future.result()
                    results[index] = result
                    completed += 1
                    percent = completed * 100.0 / total
                    self.root.after(0, self._update_clearance_progress,
                                    completed, total, percent)
            self._apply_longitudinal_persistence(results, p)
            self._refine_false_positive_classification(results, p)
            # Assegnazione solo a risultati completi: la GUI non vede mai uno stato parziale.
            self.clearance_results = results
            self._attach_clearance_report_coordinates()
            self.root.after(0, self._finish_clearance_calculation, total)
        except Exception as exc:
            self.root.after(0, self._fail_clearance_calculation, str(exc))

    def _update_clearance_progress(self, completed, total, percent):
        self.cl_progress_var.set(percent)
        self.cl_progress_text_var.set(
            f"Calcolo altezze: {completed}/{total} sezioni ({percent:.0f}%)")

    def _finish_clearance_calculation(self, total):
        # try/finally: in v20 un errore nel salvataggio CSV lasciava il pulsante disabilitato per sempre.
        try:
            self.clearance_report_mode = False
            self._refresh_clearance_status_values()
            self._reset_clearance_filters()
            if self.clearance_results:
                self._show_clearance_result()
            try:
                self._export_clearance_csv(silent=True)
            except Exception as exc:
                messagebox.showerror("Salvataggio riepilogo", f"Calcolo completato ma CSV non salvato:\n{exc}")
            self.cl_progress_var.set(100.0)
            self.cl_progress_text_var.set(f"Completato: {total}/{total} sezioni (100%)")
        finally:
            self._clearance_running = False
            self.calculate_clearance_button.config(state='normal')
        messagebox.showinfo("Completato", f"Analizzate {total} sezioni DXF")

    def _fail_clearance_calculation(self, error):
        self._clearance_running = False
        self.calculate_clearance_button.config(state='normal')
        self.cl_progress_text_var.set("Errore durante il calcolo")
        messagebox.showerror("Errore altezze libere", error)

    def _clearance_reference_z(self, result):
        """Quota di riferimento grafica: piano bitumato in corrispondenza di X=0."""
        if len(result.get("road_x", [])):
            return float(self._road_height(np.asarray([0.0]), result["road_x"], result["road_z"])[0])
        if "points" in result and len(result["points"]):
            return float(np.nanmedian(result["points"][:, 1]))
        return 0.0

    def _refresh_clearance_plot(self):
        selected = self.clearance_tree.selection() if hasattr(self, "clearance_tree") else ()
        if selected: self._show_clearance_result()

    def _show_clearance_result(self, event=None):
        selected = self.clearance_tree.selection()
        if not selected: return
        result_index = int(selected[0]); r = self.clearance_results[result_index]
        if "points" not in r and not self._load_existing_profile_for_result(result_index):
            self.ax_clearance.clear()
            self.ax_clearance.text(0.5, 0.5, "Risultato caricato dal report.\nDXF associato non trovato o non leggibile.",
                                   ha='center', va='center', transform=self.ax_clearance.transAxes)
            self.ax_clearance.set_axis_off(); self.canvas_clearance.draw_idle(); return
        self._draw_clearance_result_on_axes(self.ax_clearance, r, result_index)
        self.fig_clearance.tight_layout(); self.canvas_clearance.draw_idle()

    def _draw_clearance_result_on_axes(self, ax, r, result_index):
        """Disegna un risultato su un asse; usato sia dalla GUI sia dall'export."""
        x, z = r["points"][:, 0], r["points"][:, 1]
        ax.clear()
        if self.cl_show_raw_points_var.get():
            ax.scatter(x, z, s=1, c="0.70", label="Punti sezione")
        if self.cl_show_road_var.get():
            normal = ~r.get("road_bridged", np.zeros(len(r["road_x"]), dtype=bool))
            ax.plot(r["road_x"], r["road_z"], color="green", lw=2.5, label="Piano bitumato")
            bridged = ~normal
            if bridged.any():
                ax.scatter(r["road_x"][bridged], r["road_z"][bridged], s=22, c="orange", marker="s", label="Bitume ricostruito")
        if self.cl_show_road_bounds_var.get():
            ax.axvline(r["road_left"], color="green", ls="--", lw=1)
            ax.axvline(r["road_right"], color="green", ls="--", lw=1)
        vehicle = r.get("vehicle")
        if vehicle:
            h, center, critical_x, critical_z = vehicle
            half = r["corridor_width"] / 2.0
            if r.get("vehicle_enabled", True) and self.cl_show_vehicle_var.get():
                ax.axvspan(center-half, center+half, color="royalblue", alpha=0.12, label="Corridoio mezzo")
                ax.axvline(center, color="royalblue", lw=1, ls=":")
            if self.cl_show_critical_var.get() and np.isfinite(h):
                road_z = self._road_height(np.asarray([critical_x]), r["road_x"], r["road_z"])[0]
                ax.plot([critical_x, critical_x], [road_z, critical_z], color="red", lw=3, label=f"H libera = {h:.3f} m")
                ax.scatter([critical_x], [critical_z], c="red", s=50)
        try:
            xmin, xmax = float(self.cl_plot_xmin_var.get()), float(self.cl_plot_xmax_var.get())
            if xmin >= xmax: raise ValueError
        except ValueError:
            xmin, xmax = -8.0, 12.0
        ax.set_xlim(xmin, xmax)
        try:
            vertical_offset = abs(float(self.cl_plot_y_offset_var.get()))
            if vertical_offset <= 0: raise ValueError
        except ValueError:
            vertical_offset = 10.0
        reference_z = self._clearance_reference_z(r)
        ax.set_ylim(reference_z-vertical_offset, reference_z+vertical_offset)
        ax.set_aspect('equal', adjustable='box') if self.cl_section_display_mode_var.get() == 'Metrica 1:1' else ax.set_aspect('auto')
        ax.set_title(r["file"] + " - " + r["status"])
        ax.set_xlabel("Ascissa trasversale [m]"); ax.set_ylabel("Quota [m]")
        ax.grid(True, alpha=0.3)
        handles, labels = ax.get_legend_handles_labels()
        if handles: ax.legend(loc="best")

    def _export_selected_clearance_graph(self):
        selected = self.clearance_tree.selection()
        if not selected:
            messagebox.showwarning("Grafico", "Selezionare prima una sezione nella tabella."); return
        idx = int(selected[0]); r = self.clearance_results[idx]
        if "points" not in r and not self._load_existing_profile_for_result(idx):
            messagebox.showwarning("Grafico", "La sezione selezionata non contiene un risultato grafico valido."); return
        ext = self.cl_graph_export_format_var.get(); dpi = int(self.cl_graph_export_dpi_var.get())
        default_name = os.path.splitext(r["file"])[0] + "_altezza" + ext
        path = filedialog.asksaveasfilename(initialdir=self.cl_output_var.get().strip() or self.cl_input_var.get().strip(),
            initialfile=default_name, defaultextension=ext,
            filetypes=[("PNG", "*.png"), ("JPEG", "*.jpg"), ("TIFF", "*.tif")])
        if not path: return
        fig, ax = _new_figure((12, 8))
        self._draw_clearance_result_on_axes(ax, r, idx)
        fig.tight_layout(); fig.savefig(path, dpi=dpi, bbox_inches="tight")
        messagebox.showinfo("Grafico esportato", "Grafico salvato in:\n" + path)

    def _export_all_clearance_graphs(self):
        if not self.clearance_results:
            messagebox.showwarning("Grafici", "Eseguire prima il calcolo delle altezze."); return
        base = self.cl_output_var.get().strip() or self.cl_input_var.get().strip()
        out = os.path.join(base, "GRAFICI")
        os.makedirs(out, exist_ok=True)
        ext = self.cl_graph_export_format_var.get(); dpi = int(self.cl_graph_export_dpi_var.get())
        # Una sola figura riutilizzata (Figure senza pyplot: nessun accumulo in memoria).
        fig, ax = _new_figure((12, 8))
        exported, skipped = 0, 0
        total = len(self.clearance_results)
        for idx, r in enumerate(self.clearance_results):
            # Anche i risultati caricati da report vengono esportati, rileggendo il DXF.
            if "points" not in r and not self._load_existing_profile_for_result(idx):
                skipped += 1; continue
            self._draw_clearance_result_on_axes(ax, r, idx)
            fig.tight_layout()
            path = os.path.join(out, os.path.splitext(r["file"])[0] + "_altezza" + ext)
            fig.savefig(path, dpi=dpi, bbox_inches="tight"); exported += 1
            self.cl_progress_var.set((idx + 1) * 100.0 / total)
            self.cl_progress_text_var.set(f"Esportazione grafici: {idx + 1}/{total}")
            self.root.update_idletasks()
        messagebox.showinfo("Grafici esportati",
                            f"Esportati {exported} grafici in:\n{out}" + (f"\nNon disponibili: {skipped}" if skipped else ""))

    def _profile_index_from_clearance_file(self, filename, fallback_index):
        """Associa il DXF al profilo; usa il numero finale del nome, altrimenti l'ordine."""
        stem = os.path.splitext(os.path.basename(filename))[0]
        match = re.search(r"(\d+)(?!.*\d)", stem)
        if match:
            candidate = int(match.group(1)) - 1
            if 0 <= candidate < len(self.profiles): return candidate
        return fallback_index if 0 <= fallback_index < len(self.profiles) else None

    def _clearance_source_crs(self):
        return self.trajectory_crs or self.point_cloud_crs or self.clearance_report_crs

    def _attach_clearance_report_coordinates(self):
        """Associa coordinate asse e WGS84. Le coordinate gia lette da un report non vengono
        sovrascritte da profili in memoria (in v20 potevano provenire da un'altra traiettoria)."""
        source_crs = self._clearance_source_crs()
        to_wgs84 = None
        if source_crs is not None and CRS is not None and Transformer is not None:
            try: to_wgs84 = Transformer.from_crs(source_crs, CRS.from_epsg(4326), always_xy=True)
            except Exception: to_wgs84 = None
        for i, result in enumerate(self.clearance_results):
            vehicle = result.get('vehicle')
            result['critical_transverse_x'] = float(vehicle[2]) if vehicle and np.isfinite(vehicle[2]) else np.nan
            has_report_xy = (result.get('report_only') and np.isfinite(result.get('map_x', np.nan))
                             and np.isfinite(result.get('map_y', np.nan)))
            if not has_report_xy:
                idx = self._profile_index_from_clearance_file(result.get("file", ""), i)
                if idx is not None and idx < len(self.profiles):
                    origin = np.asarray(self.profiles[idx]['origin'], dtype=float)
                    result['profile_index'] = idx
                    result['map_x'], result['map_y'] = float(origin[0]), float(origin[1])
                    result['map_z'] = float(origin[2]) if len(origin) > 2 else np.nan
            has_wgs = np.isfinite(result.get('longitude_wgs84', np.nan)) and np.isfinite(result.get('latitude_wgs84', np.nan))
            if to_wgs84 is not None and not (has_report_xy and has_wgs) \
                    and np.isfinite(result.get('map_x', np.nan)) and np.isfinite(result.get('map_y', np.nan)):
                lon, lat = to_wgs84.transform(result['map_x'], result['map_y'])
                result['longitude_wgs84'], result['latitude_wgs84'] = float(lon), float(lat)

    def _export_clearance_kml(self):
        """KML autonomo: usa WGS84 dal report, oppure X/Y + CRS, oppure profili in memoria."""
        if not self.clearance_results:
            messagebox.showwarning("KML", "Nessun risultato disponibile."); return
        if CRS is None or Transformer is None:
            messagebox.showerror("KML", "Per esportare il KML installare pyproj: pip install pyproj"); return

        # Integra coordinate da profili solo quando disponibili; non sovrascrive quelle del report.
        self._attach_clearance_report_coordinates()
        source_crs = self._clearance_source_crs()
        transformer = None
        if source_crs is not None:
            transformer = Transformer.from_crs(source_crs, CRS.from_epsg(4326), always_xy=True)

        nodes = []
        missing = []
        for order, result in enumerate(self.clearance_results):
            lon = result.get('longitude_wgs84', np.nan)
            lat = result.get('latitude_wgs84', np.nan)
            if not (np.isfinite(lon) and np.isfinite(lat)):
                x, y = result.get('map_x', np.nan), result.get('map_y', np.nan)
                if transformer is not None and np.isfinite(x) and np.isfinite(y):
                    lon, lat = transformer.transform(float(x), float(y))
            if not (np.isfinite(lon) and np.isfinite(lat) and -180 <= lon <= 180 and -90 <= lat <= 90):
                missing.append(result.get('file', f'risultato_{order+1}')); continue
            vehicle = result.get('vehicle')
            height = float(vehicle[0]) if vehicle and np.isfinite(vehicle[0]) else np.inf
            idx = result.get('profile_index', order)
            nodes.append((int(idx) if np.isfinite(idx) else order, result, height, float(lon), float(lat)))
        nodes.sort(key=lambda item: item[0])
        if len(nodes) < 2:
            details = "\n".join(missing[:10])
            messagebox.showerror("KML", "Coordinate valide insufficienti. Servono almeno 2 nodi.\n"
                                 f"CRS sorgente: {self._crs_label(source_crs)}\n"
                                 f"Righe senza coordinate valide: {len(missing)}\n{details}")
            return

        def color_for_height(height):
            if not np.isfinite(height): return "ff00aa00"
            h=float(np.clip(height,3.5,6.0))
            stops=[(3.5,(255,0,0)),(4.5,(255,165,0)),(5.0,(255,255,0)),
                   (5.5,(0,192,0)),(6.0,(0,160,255))]
            for (h0,c0),(h1,c1) in zip(stops[:-1],stops[1:]):
                if h<=h1:
                    t=(h-h0)/(h1-h0); r=round(c0[0]+(c1[0]-c0[0])*t)
                    g=round(c0[1]+(c1[1]-c0[1])*t); b=round(c0[2]+(c1[2]-c0[2])*t)
                    return f"ff{b:02x}{g:02x}{r:02x}"
            return "ffffa000"

        # Geometria continua: sottosegmenti interpolati, massimo 100 parti per intervallo.
        segments=[]; styles={}
        for interval in range(len(nodes)-1):
            _,r1,h1,lon1,lat1=nodes[interval]; _,r2,h2,lon2,lat2=nodes[interval+1]
            x1,y1=r1.get('map_x',np.nan),r1.get('map_y',np.nan)
            x2,y2=r2.get('map_x',np.nan),r2.get('map_y',np.nan)
            distance=float(np.hypot(x2-x1,y2-y1)) if all(np.isfinite(v) for v in (x1,y1,x2,y2)) else 10.0
            parts=max(2,min(100,int(np.ceil(distance))))
            for part in range(parts):
                t0,t1=part/parts,(part+1)/parts; tm=(t0+t1)*0.5
                if np.isfinite(h1) and np.isfinite(h2): hm=h1+(h2-h1)*tm
                elif np.isfinite(h1): hm=h1
                elif np.isfinite(h2): hm=h2
                else: hm=np.inf
                q=round(hm,1) if np.isfinite(hm) else np.inf
                key='free' if not np.isfinite(q) else ('h'+f'{q:.1f}'.replace('.','_').replace('-','m'))
                styles[key]=color_for_height(q)
                segments.append((interval,part,key,lon1+(lon2-lon1)*t0,lat1+(lat2-lat1)*t0,
                                 lon1+(lon2-lon1)*t1,lat1+(lat2-lat1)*t1,hm,r1,r2))

        default_dir=self.cl_output_var.get().strip() or self.cl_input_var.get().strip()
        path=filedialog.asksaveasfilename(initialdir=default_dir,
            initialfile=((self._route_reference()+"_") if self._route_reference() else "")+"altezze_libere_gradiente.kml",
            defaultextension=".kml",filetypes=[("KML","*.kml")])
        if not path:return
        lines=['<?xml version="1.0" encoding="UTF-8"?>','<kml xmlns="http://www.opengis.net/kml/2.2"><Document>',
               f'<name>{escape(self._route_reference() or "Altezze libere")} - gradiente</name>']
        for key,color in sorted(styles.items()):
            lines.append(f'<Style id="{key}"><LineStyle><color>{color}</color><width>6</width></LineStyle></Style>')
        lines.append('<Folder><name>Tracciato altezze libere</name>')
        for interval,part,key,lon0,lat0,lon1,lat1,hm,r1,r2 in segments:
            ht='LIBERA' if not np.isfinite(hm) else f'{hm:.3f} m'
            desc=(f'<![CDATA[<b>Da:</b> {escape(r1.get("file",""))}<br/>'
                  f'<b>A:</b> {escape(r2.get("file",""))}<br/><b>Altezza interpolata:</b> {ht}<br/>'
                  f'<b>Classe iniziale:</b> {escape(str(r1.get("obstacle_class","")))}<br/>'
                  f'<b>Classe finale:</b> {escape(str(r2.get("obstacle_class","")))}]]>')
            lines.extend([f'<Placemark><name>Tratto {interval+1}.{part+1}</name><styleUrl>#{key}</styleUrl>',
                          f'<description>{desc}</description>',
                          '<LineString><tessellate>1</tessellate><altitudeMode>clampToGround</altitudeMode>',
                          f'<coordinates>{lon0:.9f},{lat0:.9f},0 {lon1:.9f},{lat1:.9f},0</coordinates>',
                          '</LineString></Placemark>'])
        lines.append('</Folder></Document></kml>')
        xml='\n'.join(lines)
        try: ET.fromstring(xml)
        except ET.ParseError as exc:
            messagebox.showerror("KML",f"Validazione XML fallita: {exc}");return
        with open(path,'w',encoding='utf-8',newline='\n') as stream:stream.write(xml)
        messagebox.showinfo("KML esportato",
            f"Nodi validi: {len(nodes)}\nRighe escluse: {len(missing)}\nSegmenti creati: {len(segments)}\n"
            f"CRS sorgente: {self._crs_label(source_crs)}\nFile: {path}")

    def _export_clearance_csv(self, silent=False):
        if not self.clearance_results:
            if not silent: messagebox.showwarning("Risultati", "Eseguire prima il calcolo")
            return
        out = self.cl_output_var.get().strip() or os.path.join(self.cl_input_var.get(), "ALTEZZE_LIBERE")
        os.makedirs(out, exist_ok=True); rows = []
        self._attach_clearance_report_coordinates()
        route_fields = self._route_fields()
        source_crs = self._clearance_source_crs()
        crs_text = self._crs_label(source_crs) if source_crs is not None else ""
        for i, r in enumerate(self.clearance_results, start=1):
            v = r.get("vehicle"); h = v[0] if v and np.isfinite(v[0]) else np.nan
            rows.append({**route_fields, "progressivo_sezione": i, "file": r["file"],
                         "indice_profilo": r.get("profile_index", i-1) + 1,
                         "coordinata_x_asse": r.get("map_x", np.nan),
                         "coordinata_y_asse": r.get("map_y", np.nan),
                         "quota_z_asse": r.get("map_z", np.nan),
                         "longitudine_wgs84": r.get("longitude_wgs84", np.nan),
                         "latitudine_wgs84": r.get("latitude_wgs84", np.nan),
                         "crs_asse": crs_text,
                         "calcolo_corridoio_attivo": r.get("vehicle_enabled", False),
                         "modalita_calcolo_altezza": r.get("calculation_mode", ""),
                         "bordo_bitume_sx_m": r.get("road_left", np.nan),
                         "bordo_bitume_dx_m": r.get("road_right", np.nan), "larghezza_bitume_m": r.get("road_width", np.nan),
                         "larghezza_corridoio_m": r.get("corridor_width", np.nan), "altezza_transitabile_m": h,
                         "offset_centro_mezzo_m": v[1] if v else np.nan, "x_ostacolo_critico_m": v[2] if v else np.nan,
                         "quota_ostacolo_critico_m": v[3] if v else np.nan, "rmse_piano_stradale_m": r.get("rmse", np.nan),
                         "ostacolo_persistente": r.get("persistent", False),
                         "classe_ostacolo": r.get("obstacle_class", "NON CLASSIFICATO"),
                         "sospetto_falso_positivo": r.get("false_positive_suspect", False),
                         "motivo_classificazione": r.get("filter_reason", ""),
                         "collegato_al_piano": r.get("ground_connected", False),
                         "larghezza_oggetto_stimata_m": r.get("estimated_object_width", np.nan),
                         "stato": r["status"]})
        prefix = (self._route_reference()+"_") if self._route_reference() else ""
        path = os.path.join(out, prefix + "riepilogo_altezze_transitabili.csv")
        pd.DataFrame(rows).to_csv(path, index=False, sep=";", decimal=",")
        if not silent: messagebox.showinfo("Esportato", "Riepilogo salvato in:\n"+path)

    def _request_stop(self):
        self._stop_processing = True
        self._log("Interruzione richiesta: l'elaborazione si fermera al prossimo blocco.")

    def _on_closing(self):
        """Gestisce l'evento di chiusura della finestra."""
        if messagebox.askokcancel("Esci", "Vuoi uscire dall'applicazione?"):
            self._stop_processing = True
            self.root.quit()
            self.root.destroy()

    def _create_param_entry(self, parent, label_text, string_var, grid_row=None, grid_col=None):
        frame = ttk.Frame(parent)
        if grid_row is not None:
            frame.grid(row=grid_row, column=grid_col, sticky="ew", padx=2, pady=2)
        else:
            frame.pack(fill=tk.X, pady=2)

        ttk.Label(frame, text=label_text, width=27, anchor="w").pack(side=tk.LEFT, padx=(0, 6))
        entry = ttk.Entry(frame, textvariable=string_var, width=18)
        entry.pack(side=tk.LEFT, expand=True, fill=tk.X)
        return entry

    def _create_combobox(self, parent, label_text, variable, values, grid_row=None, grid_col=None, command=None):
        frame = ttk.Frame(parent)
        if grid_row is not None:
            frame.grid(row=grid_row, column=grid_col, sticky="ew", padx=2, pady=2)
        else:
            frame.pack(fill=tk.X, pady=2)
            
        ttk.Label(frame, text=label_text, width=27, anchor="w").pack(side=tk.LEFT, padx=(0, 6))
        combo = ttk.Combobox(frame, textvariable=variable, values=values, state='readonly', width=24)
        if command:
            combo.bind("<<ComboboxSelected>>", command)
        combo.pack(side=tk.LEFT, expand=True, fill=tk.X)
        return combo

    def _log(self, message):
        self.log_text.config(state='normal')
        self.log_text.insert(tk.END, message + "\n")
        self.log_text.see(tk.END)
        self.log_text.config(state='disabled')

    def _toggle_controls(self, state='disabled'):
        """Disabilita o abilita i controlli principali durante le operazioni."""
        for widget in [self.load_traj_button, self.load_pc_button, self.select_out_button, 
                       self.preview_button, self.extract_button, self.low_ram_checkbox, 
                       self.color_checkbox, self.show_pc_checkbox, self.colormap_combo,
                       self.image_format_combo, self.report_format_combo, self.delimiter_combo,
                       self.report_checkbox, self.generate_las_axis_button, self.reproject_utm_combo, self.reproject_button, self.export_pc_button, self.range_start_entry, self.range_end_entry,
                       self.output_point_size_entry, self.preview_point_size_entry,
                       self.preview_bg_color_combo, self.preview_point_color_combo,
                       self.output_bg_color_combo, self.dpi_combo, self.output_point_color_combo,
                       self.interval_entry, self.width_entry, self.thickness_entry, self.export_type_combo]:
            # In v20 le combobox tornavano 'normal' (testo libero): restano 'readonly'.
            if state == 'normal' and isinstance(widget, ttk.Combobox):
                widget.config(state='readonly')
            else:
                widget.config(state=state)
        if state == 'normal':
            self._on_export_type_change()  # ripristina le opzioni immagine disabilitate

        if state == 'normal' and self.selected_profile_index is not None:
            self.save_single_button.config(state='normal')
        else:
            self.save_single_button.config(state='disabled')

    def _crs_log(self, message):
        """Invia i messaggi CRS al log GUI anche quando la verifica gira nel thread LAS."""
        if threading.current_thread() is threading.main_thread():
            self._log(message)
        else:
            self.root.after(0, self._log, message)

    def _read_trajectory_crs(self, filepath, dataframe=None):
        """Rileva il CRS della traiettoria da colonna EPSG/CRS/SRID o file sidecar .prj/.wkt/.crs."""
        if CRS is None:
            return None
        if dataframe is not None:
            for col in dataframe.columns:
                if str(col).strip().lower() in ("epsg", "crs", "srid", "sistema_riferimento"):
                    values = dataframe[col].dropna()
                    if not values.empty:
                        try:
                            return CRS.from_user_input(str(values.iloc[0]).strip())
                        except Exception:
                            pass
        base = os.path.splitext(filepath)[0]
        for ext in (".prj", ".wkt", ".crs"):
            sidecar = base + ext
            if os.path.isfile(sidecar):
                try:
                    return CRS.from_user_input(open(sidecar, "r", encoding="utf-8-sig").read().strip())
                except Exception as exc:
                    self._crs_log(f"CRS traiettoria non leggibile da {os.path.basename(sidecar)}: {exc}")
        return None

    def _crs_label(self, crs):
        if crs is None:
            return "non definito"
        auth = crs.to_authority()
        return f"{auth[0]}:{auth[1]}" if auth else crs.name

    def _transform_xyz(self, xyz, transformer):
        """Trasforma un array Nx3 conservando forma e precisione floating point."""
        if transformer is None or len(xyz) == 0:
            return np.asarray(xyz, dtype=float)
        x, y, z = transformer.transform(xyz[:, 0], xyz[:, 1], xyz[:, 2])
        return np.column_stack((x, y, z))

    def _distance_to_bbox_xy(self, xy, bbox):
        """Distanza planimetrica di ogni punto da un bounding box; zero se interno."""
        dx = np.maximum.reduce((bbox[0] - xy[:, 0], np.zeros(len(xy)), xy[:, 0] - bbox[2]))
        dy = np.maximum.reduce((bbox[1] - xy[:, 1], np.zeros(len(xy)), xy[:, 1] - bbox[3]))
        return np.hypot(dx, dy)

    def _verify_trajectory_geometry(self):
        """Verifica geometricamente una traiettoria priva di CRS rispetto all'estensione LAS."""
        if self.trajectory_data is None or self.point_cloud_bounds is None:
            return None
        xy = np.asarray(self.trajectory_data[:, :2], dtype=float)
        xy = xy[np.isfinite(xy).all(axis=1)]
        if len(xy) == 0:
            raise ValueError("La traiettoria non contiene coordinate XY valide.")

        bbox = np.asarray(self.point_cloud_bounds, dtype=float)
        cloud_diag = float(np.hypot(bbox[2] - bbox[0], bbox[3] - bbox[1]))
        tolerance = max(10.0, min(100.0, cloud_diag * 0.01))
        distances = self._distance_to_bbox_xy(xy, bbox)
        inside_fraction = float(np.mean(distances == 0.0))
        near_fraction = float(np.mean(distances <= tolerance))
        median_distance = float(np.median(distances))
        minimum_distance = float(np.min(distances))

        traj_min = np.min(xy, axis=0)
        traj_max = np.max(xy, axis=0)
        traj_diag = float(np.hypot(*(traj_max - traj_min)))
        scale_ratio = traj_diag / cloud_diag if cloud_diag > 0 else 0.0

        # Una traiettoria puo iniziare/terminare fuori dalla campagna: basta che una parte
        # significativa intercetti l'estensione LAS. La scala evita falsi positivi evidenti.
        compatible = ((inside_fraction >= 0.10 or near_fraction >= 0.25 or minimum_distance <= tolerance)
                      and 1e-6 <= scale_ratio <= 100.0)
        self.crs_geometry_compatible = compatible

        self._crs_log(
            f"Verifica geometrica CRS: punti interni {inside_fraction:.1%}, "
            f"punti entro {tolerance:.1f} m {near_fraction:.1%}, "
            f"distanza mediana {median_distance:.2f} m."
        )
        if compatible:
            if self.point_cloud_crs is None and self.trajectory_crs is not None:
                # LAS senza CRS ma traiettoria dichiarata: si adotta il CRS della traiettoria
                # (v20 lo azzerava, rendendo impossibile l'export KML/WGS84).
                self.point_cloud_crs = self.trajectory_crs
                self._crs_log("Compatibilita geometrica OK: le LAS prive di CRS vengono assunte nel CRS "
                              f"della traiettoria ({self._crs_label(self.trajectory_crs)}).")
                return True
            self.trajectory_crs = self.point_cloud_crs
            self._crs_log(
                "Compatibilita geometrica OK: la traiettoria, pur senza CRS dichiarato, "
                f"viene assunta nel CRS delle LAS ({self._crs_label(self.point_cloud_crs)}). "
                "Nessuna trasformazione applicata."
            )
            return True

        crs_name = self._crs_label(self.point_cloud_crs)
        raise ValueError(
            "La traiettoria non dichiara il CRS e le coordinate non sono geometricamente "
            f"compatibili con la point cloud ({crs_name}). "
            f"Distanza minima dall'estensione LAS: {minimum_distance:.2f} m; "
            f"distanza mediana: {median_distance:.2f} m. "
            "Per sicurezza l'estrazione e stata interrotta: non e possibile determinare "
            "automaticamente il CRS sorgente della traiettoria."
        )

    def _ensure_crs_compatibility(self):
        """Armonizza CRS dichiarati o valida geometricamente la traiettoria senza CRS."""
        if self.trajectory_data is None or self.point_cloud_bounds is None:
            return
        if self.trajectory_crs is None:
            self._verify_trajectory_geometry()
            return
        if self.point_cloud_crs is None:
            self._verify_trajectory_geometry()
            return
        if self.trajectory_crs.equals(self.point_cloud_crs):
            self.crs_geometry_compatible = True
            self._crs_log("Verifica CRS completata: traiettoria e point cloud sono compatibili (" +
                          self._crs_label(self.point_cloud_crs) + ").")
            return
        if Transformer is None:
            raise RuntimeError("CRS differenti ma pyproj non e installato. Eseguire: pip install pyproj")
        source = self._crs_label(self.trajectory_crs)
        target = self._crs_label(self.point_cloud_crs)
        transformer = Transformer.from_crs(self.trajectory_crs, self.point_cloud_crs, always_xy=True)
        self.trajectory_data = self._transform_xyz(self.trajectory_data, transformer)
        self.trajectory_crs = self.point_cloud_crs
        self.crs_geometry_compatible = True
        self._reset_profiles()
        self._crs_log(f"CRS armonizzati: traiettoria trasformata da {source} a {target}.")

    def _prepare_las_crs(self, filepaths, forced_target_crs=None):
        """Legge i CRS LAS, definisce il CRS comune e calcola l'estensione di lavoro."""
        self._las_crs_by_path = {}
        self._las_transformers = {}
        self.point_cloud_bounds = None
        detected = []
        raw_bounds = {}
        for fp in filepaths:
            with laspy.open(fp) as reader:
                try:
                    crs = reader.header.parse_crs()
                except Exception:
                    crs = None
                raw_bounds[fp] = [reader.header.x_min, reader.header.y_min,
                                  reader.header.x_max, reader.header.y_max]
            self._las_crs_by_path[fp] = crs
            if crs is not None:
                detected.append(crs)
        self.point_cloud_crs = forced_target_crs or (detected[0] if detected else None)
        if self.point_cloud_crs is None:
            self._crs_log("AVVISO CRS: nessun LAS dichiara un CRS; la compatibilita sara verificata solo geometricamente.")

        transformed_bounds = []
        for fp, source_crs in self._las_crs_by_path.items():
            transformer = None
            if self.point_cloud_crs is not None and source_crs is None:
                self._crs_log(f"AVVISO CRS: {os.path.basename(fp)} non dichiara un CRS; assunto {self._crs_label(self.point_cloud_crs)}.")
            elif self.point_cloud_crs is not None and not source_crs.equals(self.point_cloud_crs):
                if Transformer is None:
                    raise RuntimeError("I file LAS hanno CRS differenti ma pyproj non e installato. Eseguire: pip install pyproj")
                transformer = Transformer.from_crs(source_crs, self.point_cloud_crs, always_xy=True)
                self._crs_log(f"CRS LAS: {os.path.basename(fp)} sara trasformato da {self._crs_label(source_crs)} a {self._crs_label(self.point_cloud_crs)}.")
            self._las_transformers[fp] = transformer
            b = raw_bounds[fp]
            if transformer is not None:
                left, bottom, right, top = transformer.transform_bounds(*b, densify_pts=21)
                b = [left, bottom, right, top]
            transformed_bounds.append(b)

        if transformed_bounds:
            self.point_cloud_bounds = [min(b[0] for b in transformed_bounds),
                                       min(b[1] for b in transformed_bounds),
                                       max(b[2] for b in transformed_bounds),
                                       max(b[3] for b in transformed_bounds)]

    def _transform_las_arrays(self, fp, x, y, z):
        transformer = self._las_transformers.get(fp)
        if transformer is None:
            return np.asarray(x), np.asarray(y), np.asarray(z)
        tx, ty, tz = transformer.transform(x, y, z)
        return np.asarray(tx), np.asarray(ty), np.asarray(tz)

    def _load_trajectory(self):
        filepath = filedialog.askopenfilename(title="Seleziona il file della traiettoria", filetypes=[("CSV Files", "*.csv"), ("All files", "*.*")])
        if not filepath: return
        self.traj_path_var.set(filepath)
        self._log(f"Caricamento traiettoria da: {os.path.basename(filepath)}")
        try:
            df = pd.read_csv(filepath, delimiter=';')
            if df.shape[1] == 1:  # file separato da virgole
                df = pd.read_csv(filepath, delimiter=',')
            coord_cols = self._find_coord_columns(df.columns)
            if len(coord_cols) != 3: raise ValueError(f"Impossibile trovare le 3 colonne di coordinate (X,Y,Z). Trovate: {coord_cols}")
            coords = df[coord_cols].apply(
                lambda s: pd.to_numeric(s.astype(str).str.strip().str.replace(',', '.', regex=False), errors='coerce')
                if not pd.api.types.is_numeric_dtype(s) else s)  # accetta la virgola decimale
            data = coords.to_numpy(dtype=float)
            data = data[np.isfinite(data).all(axis=1)]
            if len(data) < 2: raise ValueError("La traiettoria contiene meno di 2 punti numerici validi.")
            self.trajectory_data = data
            self.trajectory_source = 'CSV'
            self._reset_profiles()
            self.trajectory_crs = self._read_trajectory_crs(filepath, df)
            self._log("Traiettoria caricata con successo. CRS: " + self._crs_label(self.trajectory_crs))
            self._ensure_crs_compatibility()
            self._redraw_map()
        except Exception as e:
            messagebox.showerror("Errore Caricamento", f"Impossibile leggere il file di traiettoria:\n{e}")
            self._log(f"Errore: {e}")

    def _find_coord_columns(self, columns):
        """Riconosce X/Y/Z. In v20 la ricerca per sottostringa sbagliava: 'h' in 'Northing'
        dava Z=Northing e 'x' in 'Index' dava X=Index. Ora: nome esatto, poi parola iniziale."""
        roles = (('x', 'east', 'easting', 'est', 'e'),
                 ('y', 'north', 'northing', 'nord', 'n'),
                 ('z', 'h', 'height', 'elevation', 'alt', 'altitude', 'quota', 'elev', 'ellipsoidal_height'))
        def tokens(name):
            return [t for t in re.split(r'[^a-z0-9]+', str(name).strip().lower()) if t]
        chosen = []
        for keys in roles:
            found = None
            for strict in (True, False):
                for col in columns:
                    if col in chosen: continue
                    toks = tokens(col)
                    if not toks: continue
                    joined = '_'.join(toks)
                    if (joined in keys) if strict else (toks[0] in keys):
                        found = col; break
                if found is not None: break
            if found is not None: chosen.append(found)
        return chosen

    def _start_load_point_cloud(self):
        filepaths = filedialog.askopenfilenames(title="Seleziona uno o più file di nuvola di punti", filetypes=[("LAS/LAZ Files", "*.las *.laz"), ("All files", "*.*")])
        if not filepaths: return
        self.point_cloud_source_files = list(filepaths)
        
        use_low_ram = self.low_ram_mode.get()
        
        self._toggle_controls('disabled')
        thread = threading.Thread(target=self._thread_load_point_cloud, args=(filepaths, use_low_ram))
        thread.daemon = True
        thread.start()

    def _selected_utm_crs(self):
        code = {'UTM 32N - EPSG:32632': 32632,
                'UTM 33N - EPSG:32633': 32633,
                'UTM 34N - EPSG:32634': 32634}[self.reproject_utm_var.get()]
        return CRS.from_epsg(code)

    def _start_reproject_point_cloud(self):
        """Riproietta la nuvola di lavoro nel software, senza esportare file."""
        if not self.point_cloud_source_files:
            messagebox.showwarning("Riproiezione", "Carica prima uno o piu file LAS/LAZ.")
            return
        if CRS is None or Transformer is None:
            messagebox.showerror("Riproiezione", "Per la riproiezione installare pyproj: pip install pyproj")
            return
        target_crs = self._selected_utm_crs()
        for source_path in self.point_cloud_source_files:
            source_crs = self._las_crs_by_path.get(source_path)
            if source_crs is None:
                try:
                    with laspy.open(source_path) as reader: source_crs = reader.header.parse_crs()
                except Exception: source_crs = None
            if source_crs is None:
                messagebox.showerror("Riproiezione",
                    f"CRS sorgente assente in {os.path.basename(source_path)}. Operazione annullata.")
                return
        self.export_point_cloud_crs = target_crs
        self.export_point_cloud_target_epsg = int(target_crs.to_epsg())
        self._toggle_controls('disabled')
        self.reproject_progress_var.set(
            f"Riproiezione interna verso EPSG:{self.export_point_cloud_target_epsg}...")
        use_low_ram = self.low_ram_mode.get()
        threading.Thread(target=self._thread_load_point_cloud,
                         args=(list(self.point_cloud_source_files), use_low_ram, target_crs, True),
                         daemon=True).start()

    def _start_export_point_cloud(self):
        """Esporta la nuvola. La riproiezione e applicata solo se configurata separatamente."""
        if not self.point_cloud_source_files:
            messagebox.showwarning("Esportazione", "Carica prima uno o piu file LAS/LAZ.")
            return
        output_dir = filedialog.askdirectory(title="Cartella di esportazione della nuvola")
        if not output_dir: return
        target_crs = self.export_point_cloud_crs
        self._toggle_controls('disabled')
        if target_crs is None:
            self.reproject_progress_var.set("Esportazione nel sistema di riferimento originale...")
        else:
            self.reproject_progress_var.set(f"Esportazione riproiettata EPSG:{target_crs.to_epsg()}...")
        threading.Thread(target=self._thread_export_point_cloud,
                         args=(list(self.point_cloud_source_files), output_dir, target_crs),
                         daemon=True).start()

    def _thread_export_point_cloud(self, filepaths, output_dir, target_crs):
        """Esporta in streaming: copia se non riproiettata, trasforma se configurata."""
        import copy, shutil
        try:
            total_files = len(filepaths)
            for file_number, source_path in enumerate(filepaths, start=1):
                stem = os.path.splitext(os.path.basename(source_path))[0]
                if target_crs is None:
                    ext = os.path.splitext(source_path)[1].lower()
                    output_path = os.path.join(output_dir, f"{stem}_export{ext}")
                    shutil.copy2(source_path, output_path)
                    overall = file_number * 100.0 / total_files
                    self.root.after(0, self.reproject_progress_var.set,
                        f"Esportazione {file_number}/{total_files}: {os.path.basename(source_path)} (totale {overall:.0f}%)")
                    continue
                target_epsg = int(target_crs.to_epsg())
                with laspy.open(source_path) as reader:
                    try: source_crs = reader.header.parse_crs()
                    except Exception: source_crs = None
                    if source_crs is None: source_crs = self._las_crs_by_path.get(source_path)
                    if source_crs is None:
                        raise ValueError(f"CRS sorgente assente in {os.path.basename(source_path)}")
                    transformer = Transformer.from_crs(source_crs, target_crs, always_xy=True)
                    bounds = [reader.header.x_min, reader.header.y_min,
                              reader.header.x_max, reader.header.y_max]
                    left, bottom, right, top = transformer.transform_bounds(*bounds, densify_pts=21)
                    header = copy.deepcopy(reader.header)
                    header.scales = np.asarray([0.001, 0.001, max(float(reader.header.scales[2]), 0.001)])
                    header.offsets = np.asarray([np.floor(left), np.floor(bottom), float(reader.header.offsets[2])])
                    try: header.add_crs(target_crs, keep_compatibility=True)
                    except TypeError: header.add_crs(target_crs)
                    output_path = os.path.join(output_dir, f"{stem}_EPSG{target_epsg}.las")
                    point_total = max(1, int(reader.header.point_count)); processed = 0
                    with laspy.open(output_path, mode='w', header=header) as writer:
                        for chunk in reader.chunk_iterator(self.low_ram_chunk_size):
                            x, y, z = transformer.transform(chunk.x, chunk.y, chunk.z)
                            out_chunk = laspy.ScaleAwarePointRecord(chunk.array.copy(), header.point_format,
                                                                   header.scales, header.offsets)
                            out_chunk.x = x; out_chunk.y = y; out_chunk.z = z
                            writer.write_points(out_chunk); processed += len(chunk)
                            percent_file = processed*100.0/point_total
                            overall = ((file_number-1)+processed/point_total)*100.0/total_files
                            self.root.after(0, self.reproject_progress_var.set,
                                f"Esportazione {file_number}/{total_files}: {os.path.basename(source_path)} "
                                f"{percent_file:.0f}% (totale {overall:.0f}%)")
            self.root.after(0, self._finish_export_point_cloud, output_dir, total_files, target_crs)
        except Exception as exc:
            self.root.after(0, self._fail_reproject_point_cloud, str(exc))

    def _finish_export_point_cloud(self, output_dir, count, target_crs):
        suffix = (f" riproiettati in EPSG:{target_crs.to_epsg()}" if target_crs is not None
                  else " nel CRS originale")
        self.reproject_progress_var.set(f"Completato: {count} file esportati{suffix}")
        self._toggle_controls('normal')
        messagebox.showinfo("Esportazione completata", f"Esportati {count} file in:\n{output_dir}")

    def _fail_reproject_point_cloud(self, error):
        self.reproject_progress_var.set("Errore durante l'operazione")
        self._toggle_controls('normal')
        messagebox.showerror("Errore nuvola", error)

    def _thread_load_point_cloud(self, filepaths, use_low_ram, forced_target_crs=None, internal_reprojection=False):
        self.root.after(0, self.pc_path_var.set, f"{len(filepaths)} file selezionati")
        self.point_cloud, self.kdtree, self.las_files_indexed = None, None, []
        self.pc_overview_data = None
        self.loaded_low_ram = bool(use_low_ram)
        # Dati di anteprima calcolati sulla nuvola precedente non sono piu validi.
        for profile in self.profiles:
            profile.pop('profile_data_transformed', None)
            profile.pop('profile_data_original', None)

        try:
            self._prepare_las_crs(filepaths, forced_target_crs=forced_target_crs)
            if forced_target_crs is not None and self.trajectory_data is not None:
                # La traiettoria non dichiara CRS: il fuso scelto dall'utente e il suo CRS operativo.
                # Le coordinate della traiettoria restano invariate; viene trasformata solo la nuvola.
                self.trajectory_crs = forced_target_crs
            try:
                self._ensure_crs_compatibility()
            except ValueError as compatibility_error:
                self.crs_geometry_compatible = False
                if forced_target_crs is not None:
                    raise
                self._crs_log(
                    "Nuvola caricata, ma non compatibile con la traiettoria: " +
                    str(compatibility_error) +
                    " Selezionare il fuso corretto e usare 'Riproietta nuvola'.")
            if use_low_ram:
                self.root.after(0, self._log, "Modalità Basso Consumo RAM: Indicizzazione file LAS...")
                for fp in filepaths:
                    with laspy.open(fp) as f:
                        bbox = [f.header.x_min, f.header.y_min, f.header.x_max, f.header.y_max]
                        transformer = self._las_transformers.get(fp)
                        if transformer is not None:
                            left, bottom, right, top = transformer.transform_bounds(
                                bbox[0], bbox[1], bbox[2], bbox[3], densify_pts=21)
                            bbox = [left, bottom, right, top]
                        self.las_files_indexed.append({'path': fp, 'bbox': bbox})
                log_msg = f"Indicizzati {len(self.las_files_indexed)} file."
                self.root.after(0, self._log, log_msg)
            else:
                self.root.after(0, self._log, f"Modalità RAM: Caricamento di {len(filepaths)} file LAS/LAZ...")
                # Preallocazione + lettura a blocchi: evita la doppia copia di
                # np.concatenate e il caricamento dell'intero LasData (picco RAM ~ 1/2 di v20).
                counts = []
                for fp in filepaths:
                    with laspy.open(fp) as f:
                        counts.append(int(f.header.point_count))
                cloud = np.empty((sum(counts), 4), dtype=np.float64)
                offset = 0
                for i, fp in enumerate(filepaths):
                    log_msg = f"  ({i+1}/{len(filepaths)}) Leggendo {os.path.basename(fp)}..."
                    self.root.after(0, self._log, log_msg)
                    with laspy.open(fp) as f:
                        for chunk in f.chunk_iterator(self.low_ram_chunk_size):
                            n = len(chunk)
                            x, y, z = self._transform_las_arrays(fp, chunk.x, chunk.y, chunk.z)
                            block = cloud[offset:offset + n]
                            block[:, 0] = x; block[:, 1] = y; block[:, 2] = z
                            block[:, 3] = chunk.intensity
                            offset += n
                self.point_cloud = cloud[:offset]
                log_msg = f"Nuvola caricata: {len(self.point_cloud)} punti."
                self.root.after(0, self._log, log_msg)

                self.root.after(0, self._log, "Costruzione KD-Tree...")
                # balanced_tree=False: costruzione molto piu rapida su nuvole grandi.
                self.kdtree = cKDTree(np.ascontiguousarray(self.point_cloud[:, :2]),
                                      balanced_tree=False, compact_nodes=False)
                self.root.after(0, self._log, "KD-Tree costruito.")
            
            self.root.after(0, self._log, "Preparazione anteprima nuvola...")
            self.pc_overview_data = self._prepare_pc_overview_data()
            self.root.after(0, self._log, f"Anteprima pronta con {len(self.pc_overview_data)} punti.")
            if self.trajectory_data is None:
                self.root.after(0, self._log, "Point cloud pronta. Se necessario usare 'Calcola traiettoria dal LAS'.")
            if internal_reprojection:
                self._reset_profiles()
                epsg = forced_target_crs.to_epsg() if forced_target_crs is not None else None
                self.root.after(0, self.reproject_progress_var.set,
                                f"Nuvola di lavoro riproiettata in EPSG:{epsg}. Pronta per l'estrazione.")
                self.root.after(0, messagebox.showinfo, "Riproiezione interna completata",
                                f"La nuvola attiva e ora in EPSG:{epsg}.\n"
                                "La traiettoria non e stata trasformata ed e stata associata al fuso scelto.")

        except Exception as e:
            self.root.after(0, messagebox.showerror, "Errore Caricamento", f"Impossibile leggere i file LAS:\n{e}")
            self.root.after(0, self._log, f"Errore: {e}")
        finally:
            self.root.after(0, self._toggle_controls, 'normal')
            self.root.after(0, self._redraw_map)

    def _smooth_axis(self, axis, window=5):
        """Smussa l'asse conservando le estremita e senza dipendenze aggiuntive."""
        axis = np.asarray(axis, dtype=float)
        if len(axis) < 5:
            return axis
        window = max(3, int(window) | 1)
        half = window // 2
        padded = np.pad(axis, ((half, half), (0, 0)), mode='edge')
        kernel = np.ones(window, dtype=float) / window
        smoothed = np.column_stack([
            np.convolve(padded[:, i], kernel, mode='valid') for i in range(axis.shape[1])
        ])
        smoothed[0] = axis[0]
        smoothed[-1] = axis[-1]
        return smoothed

    def _resample_axis(self, axis, spacing):
        """Ricampiona una polilinea 3D a passo regolare."""
        axis = np.asarray(axis, dtype=float)
        lengths = np.linalg.norm(np.diff(axis[:, :2], axis=0), axis=1)
        cumulative = np.concatenate(([0.0], np.cumsum(lengths)))
        valid = np.concatenate(([True], np.diff(cumulative) > 1e-6))
        axis, cumulative = axis[valid], cumulative[valid]
        if len(axis) < 2 or cumulative[-1] <= 0:
            return axis
        distances = np.arange(0.0, cumulative[-1] + spacing * 0.5, spacing)
        distances[-1] = min(distances[-1], cumulative[-1])
        return np.column_stack([np.interp(distances, cumulative, axis[:, i]) for i in range(3)])

    def _start_generate_las_axis(self):
        """Avvia su richiesta il calcolo dell'asse LAS, mai automaticamente al caricamento."""
        if self.pc_overview_data is None or len(self.pc_overview_data) == 0:
            messagebox.showwarning("Dati Mancanti", "Carica prima uno o piu file LAS/LAZ.")
            return
        try:
            profile_interval = max(1.0, _parse_float(self.interval_var.get()))
        except ValueError:
            profile_interval = 10.0
        self._toggle_controls('disabled')
        self._log("Avvio manuale del calcolo della traiettoria dal LAS...")
        # Le variabili Tk si leggono nel thread principale e si passano al thread di lavoro.
        thread = threading.Thread(target=self._thread_generate_las_axis, args=(profile_interval,), daemon=True)
        thread.start()

    def _thread_generate_las_axis(self, profile_interval):
        try:
            self._generate_trajectory_from_point_cloud(profile_interval)
            self.root.after(0, self._redraw_map)
            self.root.after(0, self._log, "Calcolo traiettoria dal LAS completato.")
        except Exception as e:
            self.root.after(0, messagebox.showerror, "Errore Traiettoria LAS", str(e))
            self.root.after(0, self._log, f"Errore calcolo traiettoria LAS: {e}")
        finally:
            self.root.after(0, self._toggle_controls, 'normal')

    def _generate_trajectory_from_point_cloud(self, profile_interval=10.0):
        """Ricostruisce un asse curvilineo mediante skeleton a grafo sulla densita LAS."""
        if self.pc_overview_data is None or len(self.pc_overview_data) < 100:
            raise ValueError("Punti insufficienti per ricostruire automaticamente l'asse dal LAS.")

        sample = np.asarray(self.pc_overview_data, dtype=float)
        sample = sample[np.isfinite(sample).all(axis=1)]
        if len(sample) < 100:
            raise ValueError("Il campione LAS non contiene abbastanza coordinate valide.")
        if sample.shape[1] == 2:
            sample = np.column_stack((sample, np.zeros(len(sample))))

        profile_interval = max(1.0, float(profile_interval))

        xy = sample[:, :2]
        q_low = np.percentile(xy, 0.5, axis=0)
        q_high = np.percentile(xy, 99.5, axis=0)
        span = np.maximum(q_high - q_low, 1.0)
        cloud_diag = float(np.hypot(span[0], span[1]))

        # Cella adattiva: abbastanza piccola da seguire le curve, ma non sensibile al rumore puntuale.
        cell_size = float(np.clip(profile_interval * 0.5, 2.0, 8.0))
        cell_xy = np.floor((xy - q_low) / cell_size).astype(np.int64)
        valid_extent = np.all((xy >= q_low) & (xy <= q_high), axis=1)
        sample_work = sample[valid_extent]
        cell_xy = cell_xy[valid_extent]

        unique_cells, inverse, counts = np.unique(cell_xy, axis=0, return_inverse=True, return_counts=True)
        inverse = np.asarray(inverse).ravel()  # NumPy 2.0.0 restituiva forma (N,1)
        if len(unique_cells) < 8:
            raise ValueError("La point cloud non contiene una geometria sufficiente per definire un asse.")

        # Scarta celle isolate a bassissima densita, conservando almeno il 70% delle celle piu popolate.
        density_limit = max(2, int(np.percentile(counts, 15)))
        dense_ids = np.flatnonzero(counts >= density_limit)
        if len(dense_ids) < 8:
            dense_ids = np.arange(len(unique_cells))

        # Raggruppamento per ordinamento: O(N log N) invece di una maschera completa per cella.
        order = np.argsort(inverse, kind='stable')
        grouped = sample_work[order]
        starts = np.concatenate(([0], np.cumsum(counts)[:-1]))
        representatives = []
        representative_cells = []
        for cid in dense_ids:
            pts = grouped[starts[cid]:starts[cid] + counts[cid]]
            if len(pts) == 0:
                continue
            representatives.append([np.median(pts[:, 0]), np.median(pts[:, 1]),
                                    np.percentile(pts[:, 2], 10)])
            representative_cells.append(unique_cells[cid])
        nodes = np.asarray(representatives, dtype=float)
        grid_cells = np.asarray(representative_cells, dtype=np.int64)
        if len(nodes) < 8:
            raise ValueError("Dopo il filtraggio densita restano troppo pochi punti per l'asse LAS.")

        # Grafo locale 8-connesso tra celle. I pesi geometrici impediscono scorciatoie sulle curve.
        lookup = {tuple(c): i for i, c in enumerate(grid_cells)}
        rows, cols, weights = [], [], []
        for i, cell in enumerate(grid_cells):
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    if dx == 0 and dy == 0:
                        continue
                    j = lookup.get((int(cell[0] + dx), int(cell[1] + dy)))
                    if j is not None and j > i:
                        distance = float(np.linalg.norm(nodes[i, :2] - nodes[j, :2]))
                        if 0 < distance <= cell_size * 2.2:
                            rows.extend((i, j)); cols.extend((j, i)); weights.extend((distance, distance))
        if not rows:
            raise ValueError("Impossibile costruire una continuita geometrica nella point cloud.")
        graph = coo_matrix((weights, (rows, cols)), shape=(len(nodes), len(nodes))).tocsr()

        # Usa la maggiore componente connessa per ignorare oggetti e gruppi separati dalla carreggiata.
        component_count, labels = connected_components(graph, directed=False)
        sizes = np.bincount(labels)
        main_label = int(np.argmax(sizes))
        component_idx = np.flatnonzero(labels == main_label)
        if len(component_idx) < 8:
            raise ValueError("La componente principale del LAS e troppo frammentata per ricavare l'asse.")
        subgraph = graph[component_idx][:, component_idx]
        subnodes = nodes[component_idx]

        # Diametro geodetico approssimato con due Dijkstra: segue il corridoio anche in curva.
        center_local = int(np.argmin(np.linalg.norm(subnodes[:, :2] - np.median(subnodes[:, :2], axis=0), axis=1)))
        dist0 = dijkstra(subgraph, directed=False, indices=center_local)
        endpoint_a = int(np.nanargmax(np.where(np.isfinite(dist0), dist0, -1)))
        dist_a, predecessors = dijkstra(subgraph, directed=False, indices=endpoint_a, return_predecessors=True)
        endpoint_b = int(np.nanargmax(np.where(np.isfinite(dist_a), dist_a, -1)))

        path = [endpoint_b]
        current = endpoint_b
        while current != endpoint_a:
            current = int(predecessors[current])
            if current < 0:
                raise ValueError("Ricostruzione del percorso principale LAS non riuscita.")
            path.append(current)
            if len(path) > len(subnodes) + 1:
                raise ValueError("Percorso LAS non valido.")
        path.reverse()
        axis = subnodes[np.asarray(path, dtype=int)]

        # Rimuove piccoli zig-zag, ricampiona regolarmente e affina Z sul vicinato reale.
        axis = self._smooth_axis(axis, window=5)
        axis = self._resample_axis(axis, spacing=max(2.0, min(10.0, profile_interval * 0.5)))
        tree = cKDTree(xy)
        local_radius = max(cell_size * 1.5, profile_interval)
        refined = axis.copy()
        for i, node in enumerate(axis):
            idx = tree.query_ball_point(node[:2], r=local_radius)
            if len(idx) >= 10:
                local = sample[np.asarray(idx, dtype=int)]
                # Aggiorna soprattutto la quota. XY resta sullo skeleton per non deviare su bordi/oggetti.
                refined[i, 2] = np.percentile(local[:, 2], 10)
        axis = self._smooth_axis(refined, window=5)

        development = float(np.sum(np.linalg.norm(np.diff(axis[:, :2], axis=0), axis=1)))
        straight = float(np.linalg.norm(axis[-1, :2] - axis[0, :2]))
        if len(axis) < 5 or development < max(20.0, profile_interval * 2):
            raise ValueError("L'asse LAS ricostruito e troppo corto per generare profili affidabili.")
        if development > cloud_diag * 8:
            raise ValueError("L'asse LAS presenta un percorso anomalo; verificare rumore o ramificazioni nella nuvola.")

        self.trajectory_data = axis
        self.trajectory_source = 'LAS_ONLY'
        self.trajectory_crs = self.point_cloud_crs
        self.crs_geometry_compatible = True
        self._reset_profiles()
        sinuosity = development / straight if straight > 0 else 1.0
        self._crs_log(
            f"Modalita LAS-only: asse curvilineo creato con {len(axis)} nodi, "
            f"sviluppo {development:.1f} m, sinuosita {sinuosity:.2f}, "
            f"cella {cell_size:.1f} m, CRS {self._crs_label(self.point_cloud_crs)}."
        )
        self._crs_log("Controllare visivamente l'asse rosso sulla mappa prima dell'estrazione completa.")

    def _select_output_dir(self):
        dirpath = filedialog.askdirectory(title="Seleziona la cartella di destinazione")
        if dirpath:
            self.output_dir = dirpath
            self.out_dir_var.set(dirpath)
            self._log(f"Cartella di destinazione impostata: {dirpath}")

    def _reset_profiles(self):
        """Azzera sezioni e selezione (solo dati: sicuro anche dai thread di lavoro)."""
        self.profiles = []
        self.profile_collection = None
        self.selected_profile_index = None

    def _update_previews(self, event=None):
        self._redraw_map()
        if self.selected_profile_index is not None and self.selected_profile_index < len(self.profiles):
            self._extract_and_plot_single_profile(self.selected_profile_index)

    def _redraw_map(self):
        self.ax_map.clear()
        bg_color = self.preview_bg_color_var.get()
        self.fig_map.patch.set_facecolor(bg_color)
        self.ax_map.set_facecolor(bg_color)

        if self.show_pc_on_map.get() and self.pc_overview_data is not None and len(self.pc_overview_data) > 0:
            points = self.pc_overview_data
            self.ax_map.scatter(points[:, 0], points[:, 1], s=0.01, c='darkgray', zorder=1, rasterized=True)

        if self.trajectory_data is not None:
            x, y = self.trajectory_data[:, 0], self.trajectory_data[:, 1]
            self.ax_map.plot(x, y, 'r-', label=("Asse automatico LAS" if self.trajectory_source == 'LAS_ONLY'
                                                   else "Traiettoria"), zorder=3)
            self.ax_map.scatter(x[0], y[0], c='green', s=50, zorder=5, label="Inizio")
            self.ax_map.scatter(x[-1], y[-1], c='black', s=50, zorder=5, label="Fine")
            self.ax_map.legend()

        # Una sola LineCollection per tutte le sezioni: migliaia di Line2D separati
        # rendevano lenti ridisegno e selezione in v20.
        if self.profiles:
            segments = [(p['start_point_2d'], p['end_point_2d']) for p in self.profiles]
            self.profile_collection = LineCollection(segments, picker=5, zorder=4)
            self._style_profile_collection()
            self.ax_map.add_collection(self.profile_collection)
        else:
            self.profile_collection = None

        self.ax_map.set_aspect('equal', adjustable='box')
        self.ax_map.axis('off')
        self.canvas_map.draw_idle()

    def _style_profile_collection(self):
        if self.profile_collection is None:
            return
        n = len(self.profiles)
        colors = np.tile(np.array([[0.0, 0.0, 1.0, 0.7]]), (n, 1))
        widths = np.ones(n)
        sel = self.selected_profile_index
        if sel is not None and 0 <= sel < n:
            colors[sel] = (1.0, 0.65, 0.0, 1.0); widths[sel] = 2.0
        self.profile_collection.set_color(colors)
        self.profile_collection.set_linewidths(widths)

    def _preview_profiles(self):
        if self.trajectory_data is None:
            messagebox.showwarning("Dati Mancanti", "Carica una traiettoria oppure carica il LAS per generare automaticamente l'asse.")
            return
        try:
            interval, width = _parse_float(self.interval_var.get()), _parse_float(self.width_var.get())
            if interval <= 0 or width <= 0: raise ValueError
        except ValueError:
            messagebox.showerror("Errore Parametri", "Intervallo e Larghezza devono essere numeri positivi.")
            return

        self._log("Calcolo anteprima profili...")
        self._reset_profiles()
        self.save_single_button.config(state="disabled")
        self.profiles = self._calculate_profile_positions(interval, width)
        self._redraw_map()
        self._log(f"Visualizzati {len(self.profiles)} profili sulla mappa.")

    def _on_pick(self, event):
        if event.artist is not self.profile_collection or not len(getattr(event, 'ind', [])):
            return
        profile_index = int(event.ind[0])
        self.selected_profile_index = profile_index
        self._style_profile_collection()
        self.save_single_button.config(state="normal")
        self._log(f"Selezionato profilo #{profile_index + 1}. Estrazione punti...")
        self._extract_and_plot_single_profile(profile_index)
        self.canvas_map.draw_idle()

    def _plot_profile_data(self, profile_data, profile_index):
        self.ax_profile.clear()
        bg_color = self.preview_bg_color_var.get()
        self.fig_profile.patch.set_facecolor(bg_color)
        self.ax_profile.set_facecolor(bg_color)

        if profile_data.shape[0] > 0:
            try:
                point_size = float(self.preview_point_size_var.get())
            except ValueError:
                point_size = 0.1

            if self.color_by_intensity.get():
                intensities = np.clip(profile_data[:, 2], self.intensity_min, self.intensity_max)
                norm = plt.Normalize(vmin=self.intensity_min, vmax=self.intensity_max)
                cmap = plt.colormaps.get(self.colormap_var.get())
                colors = cmap(norm(intensities))
                self.ax_profile.scatter(profile_data[:, 0], profile_data[:, 1], s=point_size, c=colors, edgecolors='none')
            else:
                self.ax_profile.scatter(profile_data[:, 0], profile_data[:, 1], s=point_size, c=self.preview_point_color_var.get(), edgecolors='none')
        try:
            width = float(self.width_var.get())
            self.ax_profile.set_xlim(-width / 2.0, width / 2.0)
        except ValueError: pass
        self.ax_profile.set_aspect('equal', adjustable='box')
        self.ax_profile.axis('off')
        self.canvas_profile.draw()

    def _calculate_profile_positions(self, interval, width):
        """Sezioni a passo costante lungo la progressiva PLANIMETRICA.

        In v20 tangente e progressiva erano 3D: con traiettoria in pendenza la normale
        non era unitaria (sezioni piu corte, ascisse trasversali scalate di cos(pendenza)).
        Ora la tangente e orizzontale e unitaria; la quota dell'origine resta interpolata."""
        if self.trajectory_data is None or interval <= 0:
            return []
        points = np.asarray(self.trajectory_data, dtype=float)
        if len(points) < 2:
            return []
        lengths_all = np.linalg.norm(np.diff(points[:, :2], axis=0), axis=1)
        # Elimina vertici duplicati in planimetria (segmenti di lunghezza nulla).
        keep = np.concatenate(([True], lengths_all > 1e-9))
        points = points[keep]
        if len(points) < 2:
            return []
        vectors = np.diff(points, axis=0)
        lengths = np.linalg.norm(vectors[:, :2], axis=1)
        cumulative = np.concatenate(([0.0], np.cumsum(lengths)))
        distances = np.arange(interval, cumulative[-1] + 1e-12, interval)
        if distances.size == 0:
            return []
        indices = np.searchsorted(cumulative, distances, side='left') - 1
        indices = np.clip(indices, 0, len(lengths)-1)
        fractions = (distances-cumulative[indices]) / lengths[indices]
        origins = points[indices] + vectors[indices] * fractions[:, None]
        tangents_2d = vectors[indices, :2] / lengths[indices, None]
        # 'tangent' resta a 3 componenti (Z=0) per compatibilita con il resto del codice.
        tangents = np.column_stack((tangents_2d, np.zeros(len(tangents_2d))))
        normals = np.column_stack((-tangents_2d[:, 1], tangents_2d[:, 0]))
        starts = origins[:, :2] - normals * (width/2.0)
        ends = origins[:, :2] + normals * (width/2.0)
        return [{'origin': origins[i], 'tangent': tangents[i], 'normal_2d': normals[i],
                 'start_point_2d': starts[i], 'end_point_2d': ends[i], 'chainage': float(distances[i])}
                for i in range(len(origins))]

    def _prepare_pc_overview_data(self):
        """Sottocampiona la nuvola di punti per l'anteprima 2D."""
        MAX_PREVIEW_POINTS = 50000
        
        if self.point_cloud is not None: # Modalità RAM
            if len(self.point_cloud) > MAX_PREVIEW_POINTS:
                step = len(self.point_cloud) // MAX_PREVIEW_POINTS
                return self.point_cloud[::step, :3]
            else:
                return self.point_cloud[:, :3]
        
        elif self.las_files_indexed: # Modalità Low RAM
            points_to_plot = []
            if not self.las_files_indexed: return np.array([])
            
            total_points_estimate = 0
            for file_info in self.las_files_indexed:
                with laspy.open(file_info['path']) as f:
                    total_points_estimate += f.header.point_count

            if total_points_estimate == 0: return np.array([])
            
            sampling_ratio = MAX_PREVIEW_POINTS / total_points_estimate if total_points_estimate > 0 else 0
            
            for file_info in self.las_files_indexed:
                with laspy.open(file_info['path']) as f:
                    num_points_in_file = f.header.point_count
                    points_to_sample = int(num_points_in_file * sampling_ratio)
                    if points_to_sample == 0 and num_points_in_file > 0:
                        points_to_sample = 1
                    
                    step = max(1, num_points_in_file // points_to_sample if points_to_sample > 0 else num_points_in_file)
                    
                    sampled_parts = []
                    for chunk in f.chunk_iterator(self.low_ram_chunk_size):
                        sampled = chunk[::step]
                        if len(sampled) == 0:
                            continue
                        x, y, z = self._transform_las_arrays(file_info['path'], sampled.x,
                                                              sampled.y, sampled.z)
                        sampled_parts.append(np.column_stack((x, y, z)))
                    if sampled_parts:
                        points_to_plot.append(np.concatenate(sampled_parts, axis=0))
            
            if not points_to_plot: return np.array([])
            return np.concatenate(points_to_plot, axis=0)

        return None

    def _extract_profile_data(self, profile_index):
        """Estrae i dati per un singolo profilo senza plottare. Thread-safe."""
        if (self.point_cloud is None and not self.las_files_indexed):
            return np.array([]), np.array([])
        
        try:
            width, thickness = _parse_float(self.width_var.get()), _parse_float(self.thickness_var.get())
        except ValueError:
            return np.array([]), np.array([])

        profile_info = self.profiles[profile_index]

        # Si usa la modalita di CARICAMENTO, non lo stato attuale della casella:
        # in v20 cambiarla dopo il caricamento causava crash o sezioni vuote.
        if self.point_cloud is None:
            profile_points_4d = self._get_points_for_profile_indexed(profile_info, width, thickness)
        else:
            profile_points_4d = self._get_points_for_profile_ram(profile_info, width, thickness)
        
        if profile_points_4d.shape[0] > 0:
            transformed_data = self._transform_to_profile_cs(profile_points_4d, profile_info)
            return transformed_data, profile_points_4d
        else:
            return np.array([]), np.array([])

    def _extract_and_plot_single_profile(self, profile_index):
        """Funzione per l'interazione GUI: estrae, salva e plotta i dati."""
        profile_data_transformed, profile_data_original = self._extract_profile_data(profile_index)
        
        if profile_data_transformed.shape[0] > 0:
            self._log(f"Trovati {len(profile_data_transformed)} punti per il profilo #{profile_index + 1}.")
        else:
            self._log(f"Nessun punto trovato per il profilo #{profile_index + 1}.")

        profile = self.profiles[profile_index]
        # Solo i dati trasformati servono all'export: l'originale non viene piu trattenuto in RAM.
        profile['profile_data_transformed'] = profile_data_transformed
        profile['profile_data_params'] = (self.width_var.get(), self.thickness_var.get())
        self._plot_profile_data(profile_data_transformed, profile_index)

    def _strip_query_centers(self, profile_info, width, thickness):
        """Centri e raggio di piccoli cerchi che coprono esattamente la striscia della sezione.

        v20 interrogava un unico cerchio di raggio ~width/2: con 20 m x 0,5 m l'area
        letta era ~30 volte la striscia utile. Qui l'area interrogata e ~1,6 volte."""
        spacing = max(float(thickness), float(width) / 512.0)
        count = max(1, int(np.ceil(width / spacing)))
        offsets = -width / 2.0 + spacing / 2.0 + spacing * np.arange(count)
        centers = np.asarray(profile_info['origin'][:2], dtype=float) + \
            offsets[:, None] * np.asarray(profile_info['normal_2d'], dtype=float)[None, :]
        radius = float(np.hypot(spacing / 2.0, thickness / 2.0)) * (1.0 + 1e-9)
        return centers, radius

    def _ram_candidates(self, profile_info, width, thickness):
        centers, radius = self._strip_query_centers(profile_info, width, thickness)
        lists = self.kdtree.query_ball_point(centers, r=radius, workers=-1, return_sorted=False)
        sizes = [len(lst) for lst in lists]
        if not sum(sizes):
            return np.empty(0, dtype=np.intp)
        flat = np.fromiter((i for lst in lists for i in lst), dtype=np.intp, count=sum(sizes))
        return np.unique(flat)

    def _extract_profiles_ram_batch(self, profile_indices, width, thickness):
        """Estrae un gruppo di profili RAM: stessa selezione geometrica, memoria limitata
        (v20 conservava in cache gli indici di TUTTI i profili come liste Python)."""
        transformed = {}
        for idx in profile_indices:
            candidate_indices = self._ram_candidates(self.profiles[idx], width, thickness)
            if candidate_indices.size == 0:
                transformed[idx] = np.empty((0, 3), dtype=float)
                continue
            points = self.point_cloud[candidate_indices]
            filtered = self._filter_points_precisely(
                points, self.profiles[idx], width, thickness)
            transformed[idx] = (self._transform_to_profile_cs(filtered, self.profiles[idx])
                                if filtered.size else np.empty((0, 3), dtype=float))
        return transformed

    def _get_points_for_profile_ram(self, profile_info, width, thickness):
        candidate_indices = self._ram_candidates(profile_info, width, thickness)
        if candidate_indices.size == 0: return np.empty((0, 4), dtype=float)
        candidate_points = self.point_cloud[candidate_indices]
        return self._filter_points_precisely(candidate_points, profile_info, width, thickness)

    def _get_points_for_profile_indexed(self, profile_info, width, thickness):
        """Estrazione Low RAM a blocchi: non carica mai un LAS/LAZ intero in memoria."""
        origin = profile_info['origin']
        search_radius = np.hypot(width/2.0, thickness/2.0)
        profile_bbox = [origin[0]-search_radius, origin[1]-search_radius,
                        origin[0]+search_radius, origin[1]+search_radius]
        parts = []
        for file_info in self.las_files_indexed:
            if not self._bboxes_intersect(profile_bbox, file_info['bbox']):
                continue
            with laspy.open(file_info['path']) as reader:
                for chunk in reader.chunk_iterator(self.low_ram_chunk_size):
                    # Pre-filtro rettangolare economico prima di creare l'array Nx4.
                    x, y, z = self._transform_las_arrays(file_info['path'], chunk.x, chunk.y, chunk.z)
                    coarse = ((x >= profile_bbox[0]) & (x <= profile_bbox[2]) &
                              (y >= profile_bbox[1]) & (y <= profile_bbox[3]))
                    if not np.any(coarse):
                        continue
                    points = np.column_stack((x[coarse], y[coarse], z[coarse],
                                              np.asarray(chunk.intensity)[coarse]))
                    filtered = self._filter_points_precisely(points, profile_info, width, thickness)
                    if filtered.size:
                        parts.append(filtered)
        return np.concatenate(parts, axis=0) if parts else np.empty((0, 4), dtype=float)

    def _extract_profiles_low_ram_single_pass(self, profile_indices, width, thickness,
                                                   temp_dir, progress_callback=None):
        """Legge ciascun LAS/LAZ una sola volta e spoola i profili su file temporanei.

        Mantiene la stessa selezione geometrica della V12, ma elimina la rilettura
        dei LAS per ogni batch di profili. I dati trasformati sono scritti in
        binari temporanei float64 Nx3, così l'uso RAM resta limitato.
        """
        if not profile_indices:
            return {}, {}
        profile_indices = [int(i) for i in profile_indices]
        radius = float(np.hypot(width / 2.0, thickness / 2.0))
        origins = np.asarray([self.profiles[i]['origin'][:2] for i in profile_indices], dtype=float)
        boxes = np.column_stack((origins[:, 0] - radius, origins[:, 1] - radius,
                                 origins[:, 0] + radius, origins[:, 1] + radius))
        profile_tree = cKDTree(origins)
        paths = {idx: os.path.join(temp_dir, f"profile_{idx:08d}.bin")
                 for idx in profile_indices}
        counts = {idx: 0 for idx in profile_indices}

        # Preassociazione globale LAS -> profili: calcolata una sola volta.
        las_profiles = []
        total_points = 0
        for file_info in self.las_files_indexed:
            fb = file_info['bbox']
            mask = ~((boxes[:, 2] < fb[0]) | (boxes[:, 0] > fb[2]) |
                     (boxes[:, 3] < fb[1]) | (boxes[:, 1] > fb[3]))
            positions = np.flatnonzero(mask)
            if positions.size:
                las_profiles.append((file_info, positions))
                with laspy.open(file_info['path']) as reader:
                    total_points += int(reader.header.point_count)
        total_points = max(1, total_points)

        # LRU di handle: evita migliaia di file aperti e riduce open/close ripetuti.
        handles = OrderedDict()
        max_open_handles = 64
        processed_points = 0

        def get_handle(profile_idx):
            handle = handles.pop(profile_idx, None)
            if handle is None:
                if len(handles) >= max_open_handles:
                    _, old_handle = handles.popitem(last=False)
                    old_handle.close()
                handle = open(paths[profile_idx], 'ab', buffering=1024 * 1024)
            handles[profile_idx] = handle
            return handle

        try:
            for file_info, allowed_positions in las_profiles:
                allowed_mask = np.zeros(len(profile_indices), dtype=bool)
                allowed_mask[allowed_positions] = True
                with laspy.open(file_info['path']) as reader:
                    for chunk in reader.chunk_iterator(self.low_ram_chunk_size):
                        if self._stop_processing:
                            break
                        x, y, z = self._transform_las_arrays(
                            file_info['path'], chunk.x, chunk.y, chunk.z)
                        chunk_len = len(x)
                        processed_points += chunk_len
                        if chunk_len == 0:
                            continue
                        chunk_bbox = (float(np.min(x)), float(np.min(y)),
                                      float(np.max(x)), float(np.max(y)))
                        chunk_center = np.asarray(((chunk_bbox[0] + chunk_bbox[2]) * 0.5,
                                                   (chunk_bbox[1] + chunk_bbox[3]) * 0.5))
                        chunk_radius = (0.5 * np.hypot(chunk_bbox[2] - chunk_bbox[0],
                                                       chunk_bbox[3] - chunk_bbox[1]) + radius)
                        nearby = profile_tree.query_ball_point(chunk_center, r=chunk_radius)
                        if nearby:
                            nearby = np.asarray(nearby, dtype=np.intp)
                            nearby = nearby[allowed_mask[nearby]]
                            if nearby.size:
                                intersects = ~((boxes[nearby, 2] < chunk_bbox[0]) |
                                               (boxes[nearby, 0] > chunk_bbox[2]) |
                                               (boxes[nearby, 3] < chunk_bbox[1]) |
                                               (boxes[nearby, 1] > chunk_bbox[3]))
                                nearby = nearby[intersects]
                        if not len(nearby):
                            if progress_callback:
                                progress_callback(min(70.0, processed_points * 70.0 / total_points))
                            continue

                        union = (float(np.min(boxes[nearby, 0])),
                                 float(np.min(boxes[nearby, 1])),
                                 float(np.max(boxes[nearby, 2])),
                                 float(np.max(boxes[nearby, 3])))
                        union_mask = ((x >= union[0]) & (x <= union[2]) &
                                      (y >= union[1]) & (y <= union[3]))
                        if np.any(union_mask):
                            ux, uy, uz = x[union_mask], y[union_mask], z[union_mask]
                            ui = np.asarray(chunk.intensity)[union_mask]
                            for pos in nearby:
                                idx = profile_indices[int(pos)]
                                box = boxes[int(pos)]
                                local = ((ux >= box[0]) & (ux <= box[2]) &
                                         (uy >= box[1]) & (uy <= box[3]))
                                if not np.any(local):
                                    continue
                                candidates = np.column_stack((ux[local], uy[local],
                                                              uz[local], ui[local]))
                                filtered = self._filter_points_precisely(
                                    candidates, self.profiles[idx], width, thickness)
                                if not filtered.size:
                                    continue
                                transformed = self._transform_to_profile_cs(
                                    filtered, self.profiles[idx])
                                transformed.astype(np.float64, copy=False).tofile(get_handle(idx))
                                counts[idx] += len(transformed)
                                del candidates, filtered, transformed
                        if progress_callback:
                            progress_callback(min(70.0, processed_points * 70.0 / total_points))
                    if self._stop_processing:
                        break
        finally:
            for handle in handles.values():
                handle.close()
            handles.clear()
        return paths, counts

    def _filter_points_precisely(self, candidate_points, profile_info, width, thickness):
        origin, tangent = profile_info['origin'], profile_info['tangent']
        dx = candidate_points[:, 0] - origin[0]
        dy = candidate_points[:, 1] - origin[1]
        # Equivalente al prodotto vettoriale precedente, senza creare l'array Nx3 intermedio.
        dist_along_tangent = dx*tangent[0] + dy*tangent[1]
        dist_along_normal = -dx*tangent[1] + dy*tangent[0]
        mask = ((np.abs(dist_along_tangent) < thickness / 2.0) &
                (np.abs(dist_along_normal) < width / 2.0))
        return candidate_points[mask]

    def _bboxes_intersect(self, bbox1, bbox2):
        return not (bbox1[2] < bbox2[0] or bbox1[0] > bbox2[2] or bbox1[3] < bbox2[1] or bbox1[1] > bbox2[3])

    def _transform_to_profile_cs(self, points_4d, profile_info):
        origin, tangent = profile_info['origin'], profile_info['tangent']
        dist_transverse = (-(points_4d[:, 0] - origin[0]) * tangent[1] +
                           (points_4d[:, 1] - origin[1]) * tangent[0])
        return np.column_stack((dist_transverse, points_4d[:, 2], points_4d[:, 3]))

    def _save_single_profile(self):
        """Salva l'immagine del profilo attualmente visualizzato."""
        if self.selected_profile_index is None:
            messagebox.showwarning("Nessun Profilo Selezionato", "Per favore, clicca su un profilo nella mappa prima di salvarlo.")
            return

        if not self.output_dir:
            messagebox.showwarning("Destinazione Mancante", "Per favore, seleziona una cartella di destinazione prima di salvare.")
            return

        profile_index = self.selected_profile_index
        image_format = self.image_format_var.get()
        default_filename = f"profilo_{profile_index + 1:04d}{image_format}"

        filetypes = [
            ("JPEG Image", "*.jpg"),
            ("PNG Image", "*.png"),
            ("TIFF Image", "*.tif"),
            ("All Files", "*.*")
        ]

        filepath = filedialog.asksaveasfilename(
            initialdir=self.output_dir,
            initialfile=default_filename,
            defaultextension=image_format,
            filetypes=filetypes
        )

        if not filepath:
            return

        try:
            self.fig_profile.savefig(filepath, dpi=int(self.dpi_var.get()), bbox_inches='tight', pad_inches=0)
            self._log(f"Profilo #{profile_index + 1} salvato in: {os.path.basename(filepath)}")
        except Exception as e:
            messagebox.showerror("Errore Salvataggio", f"Impossibile salvare il file:\n{e}")
            self._log(f"Errore durante il salvataggio: {e}")


    def _start_extract_and_save_all(self):
        if not self.profiles:
            messagebox.showwarning("Azione Richiesta", "Prima visualizza l'anteprima dei profili.")
            return
        if not self.output_dir:
            messagebox.showwarning("Azione Richiesta", "Seleziona una cartella di destinazione.")
            return
        if (self.point_cloud is None and not self.las_files_indexed):
            messagebox.showwarning("Dati Mancanti", "Carica prima una nuvola di punti.")
            return

        # Tutte le variabili Tk vengono lette QUI, nel thread principale.
        try:
            options = {
                "export_type": self.export_type_var.get(),
                "use_color": self.color_by_intensity.get(),
                "colormap": self.colormap_var.get(),
                "image_format": self.image_format_var.get(),
                "generate_report": self.generate_report_var.get(),
                "report_format": self.report_format_var.get(),
                "report_delimiter": self.report_delimiter_var.get(),
                "point_size": _parse_float(self.output_point_size_var.get()),
                "dpi": int(self.dpi_var.get()),
                "bg_color": self.output_bg_color_var.get(),
                "point_color": self.output_point_color_var.get(),
                "route_fields": self._route_fields(),
                "route_reference": self._route_reference(),
            }
            width = _parse_float(self.width_var.get())
            thickness = _parse_float(self.thickness_var.get())
            if width <= 0 or thickness <= 0: raise ValueError
        except ValueError:
            messagebox.showerror("Errore Parametri", "Larghezza, Spessore, Dimensione Punti e DPI devono essere numeri validi.")
            return
        cache_params = (self.width_var.get(), self.thickness_var.get())

        # Validazione dell'intervallo
        start_str = self.profile_range_start.get().strip()
        end_str = self.profile_range_end.get().strip()

        start_index, end_index = 0, len(self.profiles) - 1

        if start_str and end_str:
            try:
                start_val = int(start_str)
                end_val = int(end_str)
                if not (1 <= start_val <= end_val <= len(self.profiles)):
                    raise ValueError
                start_index = start_val - 1
                end_index = end_val - 1
            except ValueError:
                messagebox.showerror("Intervallo non valido", f"Inserire un intervallo valido tra 1 e {len(self.profiles)}.")
                return
        elif start_str or end_str: # Solo uno dei due è compilato
            messagebox.showerror("Intervallo non valido", "Compilare entrambi i campi dell'intervallo o lasciarli vuoti per salvare tutto.")
            return

        profile_indices = list(range(start_index, end_index + 1))

        self._stop_processing = False
        self._toggle_controls('disabled')
        self.stop_button.config(state='normal')
        self.extract_progress.config(value=0)
        thread = threading.Thread(target=self._thread_extract_and_save_all,
                                  args=(options, profile_indices, width, thickness, cache_params))
        thread.daemon = True
        thread.start()

    def _thread_extract_and_save_all(self, options, profile_indices, width, thickness, cache_params):
        """Low RAM: singolo passaggio LAS/LAZ con spool su disco. RAM: query KD-tree a lotti."""
        total = len(profile_indices)
        self.root.after(0, self._log, f"Avvio elaborazione di {total} profili...")
        def set_progress(value):
            self.root.after(0, self.extract_progress.config, {'value': value})
        report_rows = []
        try:
            completed = 0
            update_step = max(1, total // 100)
            # Modalita effettiva di caricamento, non lo stato attuale della casella.
            if self.point_cloud is None:
                self.root.after(0, self._log,
                    "Low RAM: lettura unica di ogni LAS/LAZ e spool temporaneo dei profili.")
                with tempfile.TemporaryDirectory(prefix="profiles_v21_") as temp_dir:
                    paths, counts = self._extract_profiles_low_ram_single_pass(
                        profile_indices, width, thickness, temp_dir, set_progress)
                    if not self._stop_processing:
                        for order, idx in enumerate(profile_indices, start=1):
                            if self._stop_processing:
                                break
                            count = counts.get(idx, 0)
                            if count:
                                data = np.fromfile(paths[idx], dtype=np.float64)
                                if data.size % 3 != 0:
                                    raise ValueError(f"Spool temporaneo non valido per il profilo {idx+1}")
                                data = data.reshape((-1, 3))
                            else:
                                data = np.empty((0, 3), dtype=float)
                            self._save_one_profile(options, idx, data, width)
                            origin = self.profiles[idx]['origin']
                            report_rows.append({'profilo': idx+1, 'origine_x': origin[0],
                                                'origine_y': origin[1], 'origine_z': origin[2],
                                                'punti': int(len(data))})
                            del data
                            completed += 1
                            if completed == total or completed % update_step == 0:
                                set_progress(70.0 + order * 30.0 / total)
                                self.root.after(0, self._log,
                                                f"Salvataggio: {completed}/{total} profili")
            else:
                # RAM: lotti di profili -> memoria limitata e salvataggio progressivo.
                batch = max(1, int(self.ram_profile_batch_size))
                for first in range(0, total, batch):
                    if self._stop_processing:
                        break
                    chunk = profile_indices[first:first + batch]
                    data_by_idx, missing = {}, []
                    for idx in chunk:
                        profile = self.profiles[idx]
                        cached = profile.pop('profile_data_transformed', None)
                        params = profile.pop('profile_data_params', None)
                        # L'anteprima si riusa solo se calcolata con gli stessi parametri.
                        if cached is not None and params == cache_params:
                            data_by_idx[idx] = cached
                        else:
                            missing.append(idx)
                    if missing:
                        data_by_idx.update(self._extract_profiles_ram_batch(missing, width, thickness))
                    for idx in chunk:
                        if self._stop_processing:
                            break
                        data = data_by_idx.pop(idx, np.empty((0, 3), dtype=float))
                        self._save_one_profile(options, idx, data, width)
                        origin = self.profiles[idx]['origin']
                        report_rows.append({'profilo': idx+1, 'origine_x': origin[0],
                                            'origine_y': origin[1], 'origine_z': origin[2],
                                            'punti': int(len(data))})
                        del data
                        completed += 1
                        if completed == total or completed % update_step == 0:
                            set_progress(completed * 100.0 / total)
            if options['generate_report'] and report_rows:
                self._generate_coordinate_report_from_rows(options, report_rows)
            if self._stop_processing:
                self.root.after(0, self._log, f"Elaborazione interrotta: salvati {len(report_rows)} di {total} profili.")
            else:
                self.root.after(0, self._log, "Estrazione e salvataggio completati.")
                self.root.after(0, messagebox.showinfo, "Completato",
                                f"Salvati {len(report_rows)} profili in:\n{self.output_dir}")
        except Exception as exc:
            self.root.after(0, self._log, f"Errore durante l'elaborazione: {exc}")
            self.root.after(0, messagebox.showerror, "Errore estrazione", str(exc))
        finally:
            self.root.after(0, self.stop_button.config, {'state': 'disabled'})
            self.root.after(0, self._toggle_controls, 'normal')

    def _write_dxf_fast(self, filepath, data, block_size=20000):
        """Writer DXF ASCII R12 (AC1009) per POINT sul layer SEZIONE.

        v20 dichiarava AC1024 (AutoCAD 2010) senza handle, CLASSES e OBJECTS obbligatori:
        ezdxf lo tollera, AutoCAD/BricsCAD possono rifiutarlo. R12 ammette questa struttura minima."""
        header = (
            "0\nSECTION\n2\nHEADER\n9\n$ACADVER\n1\nAC1009\n0\nENDSEC\n"
            "0\nSECTION\n2\nTABLES\n0\nTABLE\n2\nLAYER\n70\n1\n"
            "0\nLAYER\n2\nSEZIONE\n70\n0\n62\n7\n6\nCONTINUOUS\n"
            "0\nENDTAB\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n"
        )
        footer = "0\nENDSEC\n0\nEOF\n"
        record = "0\nPOINT\n8\nSEZIONE\n10\n%.6f\n20\n%.6f\n30\n0.000000\n"
        xy = np.asarray(data, dtype=float)[:, :2]
        with open(filepath, 'w', encoding='ascii', newline='\n', buffering=1024*1024) as stream:
            stream.write(header)
            for start in range(0, len(xy), block_size):
                block = xy[start:start+block_size]
                # Formattazione '%' in un'unica operazione per blocco (~2-3x piu veloce).
                stream.write((record * len(block)) % tuple(block.ravel().tolist()))
            stream.write(footer)

    def _save_one_profile(self, options, idx, data, width):
        """Salva un singolo profilo senza conservarlo nella lista self.profiles."""
        if data is None or data.size == 0:
            return
        export_type = options['export_type']
        base = os.path.join(self.output_dir, f"profilo_{idx+1:04d}")
        if export_type == 'Dati Geometrici (DXF)':
            self._write_dxf_fast(base + '.dxf', data)
        elif export_type == 'Dati Geometrici (CSV)':
            pd.DataFrame(data, columns=['x_trasversale_m', 'quota_m', 'intensita']).to_csv(
                base + '.csv', index=False, sep=';', decimal=',')
        elif export_type == 'Dati Geometrici (LAS)':
            header = laspy.LasHeader(point_format=3, version='1.2')
            header.scales = np.array([0.001, 0.001, 0.001])  # mm invece dei cm di default
            header.offsets = np.array([0.0, float(np.floor(np.min(data[:, 1]))), 0.0])
            las = laspy.LasData(header)
            las.x = data[:, 0]; las.y = data[:, 1]; las.z = np.zeros(len(data))
            las.intensity = np.clip(data[:, 2], 0, 65535).astype(np.uint16)
            las.write(base + '.las')
            del las
        elif export_type == 'Immagine':
            # Figure senza pyplot: pyplot non e thread-safe e qui siamo in un thread di lavoro.
            fig, ax = _new_figure((12, 8))
            bg = options.get('bg_color', 'white')
            transparent = bg == 'transparent'
            if not transparent:
                fig.patch.set_facecolor(bg); ax.set_facecolor(bg)
            if options['use_color']:
                ax.scatter(data[:, 0], data[:, 1], s=options['point_size'],
                           c=data[:, 2], cmap=options['colormap'], edgecolors='none')
            else:
                ax.scatter(data[:, 0], data[:, 1], s=options['point_size'],
                           c=options['point_color'], edgecolors='none')
            ax.set_xlim(-width/2, width/2)
            ax.set_aspect('equal'); ax.axis('off')
            # Il JPEG non supporta la trasparenza: in quel caso si usa il bianco.
            if transparent and options['image_format'].lower() in ('.jpg', '.jpeg'):
                transparent = False; fig.patch.set_facecolor('white')
            fig.savefig(base + options['image_format'], dpi=options['dpi'],
                        bbox_inches='tight', transparent=transparent,
                        facecolor=fig.get_facecolor())

    def _generate_coordinate_report_from_rows(self, options, rows):
        delimiter = '\t' if options['report_delimiter'] == 'Tab' else options['report_delimiter']
        route = options['route_fields']
        enriched = [{**route, **row} for row in rows]
        prefix = (options['route_reference']+"_") if options['route_reference'] else ""
        pd.DataFrame(enriched).to_csv(
            os.path.join(self.output_dir, prefix + 'report_coordinate' + options['report_format']),
            index=False, sep=delimiter, decimal=',')

    def _on_export_type_change(self, event=None):
        """Abilita/disabilita i widget in base al tipo di esportazione."""
        export_type = self.export_type_var.get()
        is_image = export_type == 'Immagine'
        
        # Abilita/disabilita opzioni immagine
        for widget in [self.output_point_size_entry, self.output_bg_color_combo,
                       self.colormap_combo, self.dpi_combo, self.output_point_color_combo,
                       self.image_format_combo]:
            enabled = 'readonly' if isinstance(widget, ttk.Combobox) else 'normal'
            widget.config(state=enabled if is_image else 'disabled')

# --- ESECUZIONE DELL'APPLICAZIONE ---
if __name__ == "__main__":
    root = tk.Tk()
    app = ProfileExtractorApp(root)
    if ezdxf is None:
        # L'export DXF usa un writer interno: ezdxf serve solo per leggere DXF non generati
        # da questo programma nella scheda Altezze libere. Una sola istanza Tk (v20 ne creava due).
        root.after(200, lambda: messagebox.showwarning(
            "Libreria Mancante",
            "La libreria 'ezdxf' non è installata.\nL'export DXF funziona comunque; la scheda "
            "'Altezze libere' potra leggere solo i DXF generati da questo programma.\n\n"
            "Per installarla: pip install ezdxf"))
    root.mainloop()
