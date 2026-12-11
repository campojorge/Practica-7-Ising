import glob
import os
import re
from pathlib import Path

import pandas as pd


# ============================================================
# 1. CONFIGURACIÓN DE LAS CARPETAS
# ============================================================

BASE = Path(__file__).resolve().parent

carpeta_datos = BASE / "../data_results"
carpeta_salida = BASE / "../plot_results"

# Crear la carpeta de salida si no existe
carpeta_salida.mkdir(parents=True, exist_ok=True)

# Buscar todos los CSV sin duplicar archivos
archivos = glob.glob(str(carpeta_datos / "*.csv"))

if not archivos:
    raise FileNotFoundError(
        f"No se encontraron archivos CSV en {carpeta_datos.resolve()}"
    )

resultados = []


# ============================================================
# 2. PROCESAMIENTO DE LOS ARCHIVOS
# ============================================================

for ruta in archivos:

    nombre_archivo = os.path.basename(ruta)

    # Extraer la temperatura
    match_kbt = re.search(
        r"kBT=([-+]?\d*\.?\d+)",
        nombre_archivo
    )

    if not match_kbt:
        continue

    kBT = float(match_kbt.group(1))

    # Identificar el método
    metodo = (
        "n-fold way"
        if "N-FW" in nombre_archivo
        else "MonteCarlo Clásico"
    )

    # Leer el CSV ignorando las líneas de comentario
    df = pd.read_csv(
        ruta,
        sep=r"\s+",
        comment="#",
        names=["simulacion", "iteraciones", "t_CPU"],
        encoding="latin-1"
    )

    # Número de simulaciones
    n_sim = len(df)

    # Media y error estándar de las iteraciones
    ite_media = df["iteraciones"].mean()
    ite_err = df["iteraciones"].sem()

    # Media y error estándar del tiempo de CPU
    cpu_media = df["t_CPU"].mean()
    cpu_err = df["t_CPU"].sem()

    resultados.append({
        "Método": metodo,
        "kBT": kBT,
        "N_sim": n_sim,
        "Iteraciones (± err)": f"{ite_media:.2f} ± {ite_err:.2f}",
        "t_CPU (± err)": f"{cpu_media:.6f} ± {cpu_err:.6f}"
    })


# ============================================================
# 3. CREACIÓN Y ORDENACIÓN DE LA TABLA
# ============================================================

if not resultados:
    raise ValueError("No se encontraron archivos con temperaturas válidas.")

tabla = (
    pd.DataFrame(resultados)
    .sort_values(by=["Método", "kBT"])
    .reset_index(drop=True)
)

columnas_visibles = [
    "Método",
    "kBT",
    "N_sim",
    "Iteraciones (± err)",
    "t_CPU (± err)"
]


# ============================================================
# 4. MOSTRAR LA TABLA EN CONSOLA
# ============================================================

print(
    "\n=== RESUMEN DE ITERACIONES Y TIEMPO DE CPU "
    "POR TEMPERATURA ===\n"
)

print(tabla[columnas_visibles].to_string(index=False))


# ============================================================
# 5. GUARDAR LA TABLA EN PLOT_RESULTS
# ============================================================

ruta_salida = carpeta_salida / "resumen.csv"

tabla[columnas_visibles].to_csv(
    ruta_salida,
    index=False
)

print(f"\nTabla guardada correctamente en: {ruta_salida.resolve()}")