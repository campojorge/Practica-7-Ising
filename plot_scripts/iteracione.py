from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# 1. CONFIGURACIÓN DE LAS RUTAS
# ============================================================

BASE = Path(__file__).resolve().parent

carpeta_salida = BASE / "../plot_results"
carpeta_salida.mkdir(parents=True, exist_ok=True)

ruta_resumen = carpeta_salida / "resumen.csv"


# ============================================================
# 2. CARGAR Y FILTRAR LOS DATOS
# ============================================================

df = pd.read_csv(ruta_resumen)

# Seleccionar únicamente las simulaciones válidas
df_limpio = df[df["N_sim"] == 10000].copy()

# Columna que contiene los valores a representar
columna_a_graficar = "t_CPU (± err)"

# Separar la media y el error estándar
df_limpio[["valor_media", "valor_err"]] = (
    df_limpio[columna_a_graficar]
    .str.split("±", expand=True)
    .astype(float)
)


# ============================================================
# 3. SEPARAR LOS MÉTODOS
# ============================================================

df_mc_clasico = (
    df_limpio[df_limpio["Método"] == "MonteCarlo Clásico"]
    .sort_values(by="kBT")
)

df_nfold = (
    df_limpio[df_limpio["Método"] == "n-fold way"]
    .sort_values(by="kBT")
)


# ============================================================
# 4. REPRESENTACIÓN GRÁFICA
# ============================================================

fig, ax = plt.subplots(figsize=(8.5, 5.5), dpi=150)

# MonteCarlo Clásico
ax.errorbar(
    df_mc_clasico["kBT"],
    df_mc_clasico["valor_media"],
    yerr=df_mc_clasico["valor_err"],
    fmt="o",
    color="#1f77b4",
    ecolor="#1f77b4",
    elinewidth=1.5,
    capsize=4,
    capthick=1.5,
    markersize=6,
    label="MonteCarlo Clásico"
)

# n-fold way
ax.errorbar(
    df_nfold["kBT"],
    df_nfold["valor_media"],
    yerr=df_nfold["valor_err"],
    fmt="x",
    color="#ff7f0e",
    ecolor="#ff7f0e",
    elinewidth=1.5,
    capsize=4,
    capthick=1.5,
    markersize=7,
    label="n-fold way (BKL)"
)


# ============================================================
# 5. FORMATO DE LA GRÁFICA
# ============================================================

ax.set_yscale("log")

ax.set_xlabel(
    r"Temperatura ($k_B T$)",
    fontsize=12
)

ax.set_ylabel(
    r"Tiempo medio de escape hasta $M = 0$ [MCSS]",
    fontsize=12
)

ax.set_title(
    r"Tiempo medio hasta $M = 0$ frente a la temperatura"
    "\nMonteCarlo Clásico vs n-fold way",
    fontsize=12,
    fontweight="bold"
)

ax.grid(
    True,
    which="both",
    linestyle="--",
    alpha=0.5
)

ax.legend(fontsize=11)

plt.tight_layout()


# ============================================================
# 6. GUARDAR LA IMAGEN EN PLOT_RESULTS
# ============================================================

ruta_imagen = carpeta_salida / "comparacion_M0_limpia.png"

fig.savefig(
    ruta_imagen,
    dpi=300,
    bbox_inches="tight"
)

print(f"Imagen guardada en: {ruta_imagen.resolve()}")
