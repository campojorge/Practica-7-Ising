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

OUTPUT_DIR = (
    BASE / "../plot_results/comparison_methods"
).resolve()

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# PARÁMETROS
# ============================================================

N_VALUE = 64
J_VALUE = 1.0
H_VALUE = -0.3

LOG_ITERATIONS = True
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

    # Filtrar parámetros
    if not np.isclose(N, N_VALUE):
        continue

    if not np.isclose(J, J_VALUE):
        continue

    if not np.isclose(H, H_VALUE):
        continue

    # Identificar método
    if prefix.startswith("N-FW"):
        method = "n-fold Way"
    else:
        method = "Glauber"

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

        # Eliminar posibles cabeceras
        df = df.apply(pd.to_numeric, errors="coerce")
        df = df.replace([np.inf, -np.inf], np.nan)
        df = df.dropna()

        if df.empty:
            print("ERROR: No contiene datos numéricos")
            continue

        df["kBT"] = kBT
        df["method"] = method

        results.append(df)

        print(
            f"  Método: {method} | "
            f"kBT = {kBT:.6f} | "
            f"Simulaciones = {len(df)}"
        )

    except Exception as error:

        print(f"ERROR: {error}")


# ============================================================
# COMPROBACIÓN
# ============================================================

if not results:

    print("\nArchivos CSV encontrados:\n")

    for file in files:
        print(file.relative_to(DATA_DIR))

    raise RuntimeError(
        "No se encontraron archivos de simulación compatibles."
    )


# ============================================================
# CÁLCULO DE LOS VALORES MEDIOS
# ============================================================

data = pd.concat(results, ignore_index=True)

summary = (
    data.groupby(["method", "kBT"])
    .agg(
        mean_iterations=("iterations", "mean"),
        mean_CPU=("t_CPU", "mean"),
        std_iterations=("iterations", "std"),
        std_CPU=("t_CPU", "std"),
        n_simulations=("simulation", "count")
    )
    .reset_index()
    .sort_values("kBT")
)

summary.to_csv(
    OUTPUT_DIR / "comparison_summary.csv",
    index=False
)

print("\nRESUMEN DE LOS RESULTADOS:\n")
print(summary.to_string(index=False))


# ============================================================
# SEPARACIÓN DE LOS MÉTODOS
# ============================================================

glauber = summary[
    summary["method"] == "Glauber"
].sort_values("kBT")

nfold = summary[
    summary["method"] == "n-fold Way"
].sort_values("kBT")

print("\nTemperaturas disponibles:")
print("Glauber:", glauber["kBT"].tolist())
print("n-fold Way:", nfold["kBT"].tolist())

if glauber.empty:
    raise RuntimeError("No se encontraron datos de Glauber.")

if nfold.empty:
    raise RuntimeError("No se encontraron datos de n-fold Way.")


# ============================================================
# UNIR LOS RESULTADOS PARA TEMPERATURAS COMUNES
# ============================================================

comparison = pd.merge(
    glauber,
    nfold,
    on="kBT",
    suffixes=("_Glauber", "_Nfold")
).sort_values("kBT")

if comparison.empty:

    raise RuntimeError(
        "No existen temperaturas comunes entre ambos métodos."
    )

print("\nTemperaturas comunes:")
print(comparison["kBT"].tolist())


# ============================================================
# CÁLCULO DE LOS FACTORES DE ACELERACIÓN
# ============================================================

comparison["speedup_CPU"] = (
    comparison["mean_CPU_Glauber"]
    / comparison["mean_CPU_Nfold"].replace(0, np.nan)
)

comparison["speedup_iterations"] = (
    comparison["mean_iterations_Glauber"]
    / comparison["mean_iterations_Nfold"].replace(0, np.nan)
)

# Eliminar cocientes no válidos
for column in ["speedup_CPU", "speedup_iterations"]:

    comparison[column] = comparison[column].replace(
        [np.inf, -np.inf], np.nan
    )

    comparison.loc[
        comparison[column] <= 0, column
    ] = np.nan


# ============================================================
# GUARDAR RESULTADOS
# ============================================================

comparison.to_csv(
    OUTPUT_DIR / "speedup_comparison.csv",
    index=False
)

print("\nFACTORES DE ACELERACIÓN:\n")

print(
    comparison[
        [
            "kBT",
            "mean_iterations_Glauber",
            "mean_iterations_Nfold",
            "speedup_iterations",
            "mean_CPU_Glauber",
            "mean_CPU_Nfold",
            "speedup_CPU"
        ]
    ].to_string(index=False)
)


# ============================================================
# GRÁFICA 1: FACTOR DE REDUCCIÓN DE ITERACIONES
# ============================================================

fig, ax = plt.subplots()

ax.scatter(
    comparison["kBT"],
    comparison["speedup_iterations"],
    color="tab:blue",
    marker="o",
    s=85,
    zorder=3,
    label="Glauber / n-fold Way"
)

# Línea de igualdad entre métodos
ax.axhline(
    y=1,
    color="black",
    linestyle="--",
    linewidth=1.5,
    label="Igual número de iteraciones"
)

ax.set_xlabel(r"$k_BT$")

ax.set_ylabel(
    r"$\frac{\langle N_{\mathrm{iter}}^{G}\rangle}"
    r"{\langle N_{\mathrm{iter}}^{nFW}\rangle}$",
    fontsize=23
)

ax.set_title(
    "Factor de reducción de iteraciones\n"
    rf"$N={N_VALUE},\ J={J_VALUE},\ H={H_VALUE}$",
    pad=10
)

if LOG_ITERATIONS:
    ax.set_yscale("log")

ax.grid(
    True,
    which="both",
    alpha=0.25
)

ax.legend()

fig.tight_layout()

fig.savefig(
    OUTPUT_DIR / "speedup_iterations.png",
    dpi=300,
    bbox_inches="tight"
)


# ============================================================
# GRÁFICA 2: FACTOR DE ACELERACIÓN COMPUTACIONAL
# ============================================================

fig, ax = plt.subplots()

ax.scatter(
    comparison["kBT"],
    comparison["speedup_CPU"],
    color="tab:orange",
    marker="o",
    s=85,
    zorder=3,
    label="Glauber / n-fold Way"
)

# Línea de igualdad entre métodos
ax.axhline(
    y=1,
    color="black",
    linestyle="--",
    linewidth=1.5,
    label="Igual rendimiento"
)

ax.set_xlabel(r"$k_BT$")

ax.set_ylabel(
    r"$\frac{\langle t_{\mathrm{CPU}}^{G}\rangle}"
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

fig.savefig(
    OUTPUT_DIR / "speedup_CPU.png",
    dpi=300,
    bbox_inches="tight"
)


# ============================================================
# MOSTRAR RESULTADOS
# ============================================================

print(f"\nGráficas guardadas en: {OUTPUT_DIR}")
