from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# CONFIGURACIÓN DE CARPETAS
# ============================================================

BASE = Path(__file__).resolve().parent

DATA_DIR = (BASE / "../data_results").resolve()
OUTPUT_DIR = (BASE / "../plot_results").resolve()

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# PARÁMETROS
# ============================================================

N_VALUE = 64
J_VALUE = 1.0
H_VALUE = -0.3

LOG_CPU = True


# ============================================================
# CONFIGURACIÓN GRÁFICA
# ============================================================

plt.rcParams.update({
    "font.size": 15,
    "axes.labelsize": 18,
    "axes.titlesize": 20,
    "xtick.labelsize": 15,
    "ytick.labelsize": 15,
    "legend.fontsize": 13,
    "figure.figsize": (10, 7),
    "lines.linewidth": 2,
    "lines.markersize": 8
})


# ============================================================
# BUSCAR ARCHIVOS
# ============================================================

results = []

number = r"[-+]?\d+(?:\.\d+)?"

pattern = re.compile(
    rf"^(N=|N-FW_?N=|N-FW=)"
    rf"({number})_J=({number})_H=({number})_kBT=({number})"
)

files = sorted(DATA_DIR.rglob("*.csv"))

print(f"\nCarpeta de datos: {DATA_DIR}")
print(f"Total de CSV encontrados: {len(files)}\n")


# ============================================================
# LECTURA DE DATOS
# ============================================================

for file in files:

    match = pattern.match(file.stem)

    if match is None:
        continue

    prefix = match.group(1)

    N = float(match.group(2))
    J = float(match.group(3))
    H = float(match.group(4))
    kBT = float(match.group(5))

    # Filtrar parámetros físicos
    if not np.isclose(N, N_VALUE):
        continue

    if not np.isclose(J, J_VALUE):
        continue

    if not np.isclose(H, H_VALUE):
        continue

    # Identificar el método
    if prefix.startswith("N-FW"):
        method = "n-fold Way"
    else:
        method = "MonteCarlo Clásico"

    print(f"Leyendo: {file.name}")

    try:

        df = pd.read_csv(
            file,
            sep=r"[,;\s]+",
            engine="python",
            comment="#",
            header=None
        )

        if df.shape[1] != 4:

            print(
                f"ERROR: Se encontraron "
                f"{df.shape[1]} columnas en lugar de 4"
            )

            continue

        df.columns = [
            "simulation",
            "iterations",
            "t_CPU",
            "MCSS"
        ]

        # Eliminar posibles cabeceras y datos no válidos
        df = df.apply(pd.to_numeric, errors="coerce")
        df = df.replace([np.inf, -np.inf], np.nan)
        df = df.dropna()

        if df.empty:
            print("ERROR: No contiene datos numéricos")
            continue

        df["kBT"] = kBT
        df["method"] = method

        results.append(
            df[["method", "kBT", "t_CPU"]]
        )

        print(
            f"  Método: {method} | "
            f"kBT = {kBT:.6f} | "
            f"Simulaciones = {len(df)}"
        )

    except Exception as error:

        print(f"ERROR: {error}")


# ============================================================
# COMPROBACIÓN DE LOS DATOS
# ============================================================

if not results:

    raise RuntimeError(
        "No se encontraron archivos de simulación compatibles."
    )


# ============================================================
# CÁLCULO DE LOS TIEMPOS MEDIOS DE CPU
# ============================================================

data = pd.concat(results, ignore_index=True)

summary = (
    data.groupby(["method", "kBT"])
    .agg(mean_CPU=("t_CPU", "mean"))
    .reset_index()
    .sort_values("kBT")
)


# ============================================================
# SEPARACIÓN DE LOS MÉTODOS
# ============================================================

mc_clasico = summary[
    summary["method"] == "MonteCarlo Clásico"
].sort_values("kBT")

nfold = summary[
    summary["method"] == "n-fold Way"
].sort_values("kBT")

if mc_clasico.empty:
    raise RuntimeError(
        "No se encontraron datos de MonteCarlo Clásico."
    )

if nfold.empty:
    raise RuntimeError(
        "No se encontraron datos de n-fold Way."
    )


# ============================================================
# EMPAREJAR TEMPERATURAS COMUNES
# ============================================================

comparison = pd.merge(
    mc_clasico,
    nfold,
    on="kBT",
    suffixes=("_MC", "_Nfold")
).sort_values("kBT")

if comparison.empty:

    raise RuntimeError(
        "No existen temperaturas comunes entre ambos métodos."
    )


# ============================================================
# CÁLCULO DEL FACTOR DE ACELERACIÓN COMPUTACIONAL
# ============================================================

comparison["speedup_CPU"] = (
    comparison["mean_CPU_MC"]
    / comparison["mean_CPU_Nfold"].replace(0, np.nan)
)

# Eliminar cocientes no válidos
comparison["speedup_CPU"] = (
    comparison["speedup_CPU"]
    .replace([np.inf, -np.inf], np.nan)
)

comparison = comparison[
    comparison["speedup_CPU"] > 0
].copy()

if comparison.empty:

    raise RuntimeError(
        "No existen cocientes de CPU válidos."
    )

print("\nFACTORES DE ACELERACIÓN COMPUTACIONAL:\n")

print(
    comparison[
        [
            "kBT",
            "mean_CPU_MC",
            "mean_CPU_Nfold",
            "speedup_CPU"
        ]
    ].to_string(index=False)
)


# ============================================================
# GRÁFICA: FACTOR DE ACELERACIÓN COMPUTACIONAL
# ============================================================

fig, ax = plt.subplots()

ax.scatter(
    comparison["kBT"],
    comparison["speedup_CPU"],
    color="tab:orange",
    marker="o",
    s=85,
    zorder=3,
    label="MonteCarlo Clásico / n-fold Way"
)

# Línea de igualdad entre métodos
ax.axhline(
    y=1,
    color="black",
    linestyle="--",
    linewidth=1.5,
    label="Igual rendimiento"
)

ax.set_xlabel(r"Temperatura ($k_BT$)")

ax.set_ylabel(
    r"$\frac{\langle t_{\mathrm{CPU}}^{MC}\rangle}"
    r"{\langle t_{\mathrm{CPU}}^{nFW}\rangle}$",
    fontsize=23
)

ax.set_title(
    "Factor de aceleración computacional\n"
    rf"$N={N_VALUE},\ J={J_VALUE},\ H={H_VALUE}$",
    pad=10
)

if LOG_CPU:
    ax.set_yscale("log")

ax.grid(
    True,
    which="both",
    alpha=0.25
)

ax.legend()

fig.tight_layout()


# ============================================================
# GUARDAR IMAGEN
# ============================================================

ruta_imagen = OUTPUT_DIR / "speedup_CPU.png"

fig.savefig(
    ruta_imagen,
    dpi=300,
    bbox_inches="tight"
)

print(f"\nImagen guardada en: {ruta_imagen}")

plt.close(fig)