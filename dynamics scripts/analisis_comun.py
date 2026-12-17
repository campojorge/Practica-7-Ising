from pathlib import Path
import numpy as np
import re

# Estructura esperada:
# Practica-7-Ising/
#   data_results/
#   plot_scripts/  <- aquí se ejecutan estos scripts
#   plot_results/

BASE = Path(__file__).resolve().parent
DATA_DIR = (BASE / "../data_results").resolve()
OUTPUT_DIR = (BASE / "../plot_results").resolve()

N = 64
J = 1.0
H = -0.3

# Se incluyen exclusivamente temperaturas inferiores a Tc.
# Tc = 2.269185 (kBT), por lo que T/Tc = kBT/2.269185.
TEMPERATURES = np.array([
    1.361511,
    1.474970,
    1.588430,
    1.701889,
    1.815348,
    1.928808,
    2.042267,
    2.155726,
], dtype=float)

TC = 2.269185
REDUCED_T = TEMPERATURES / TC

# Los archivos deben contener cuatro columnas:
# simulacion, iteraciones, t_CPU, MCSS.
# Los comentarios/cabeceras que comienzan por # se ignoran.
EXPECTED_COLUMNS = 4

def file_stem(kbt):
    return f"N={N}_J={J:.6f}_H={H:.6f}_kBT={kbt:.6f}"

def load_method(kbt, method):
    stem = file_stem(kbt)
    if method == "Glauber":
        path = DATA_DIR / f"{stem}.csv"
    elif method == "N-Fold Way":
        path = DATA_DIR / f"N-FW_{stem}.csv"
    else:
        raise ValueError(f"Método desconocido: {method}")

    if not path.is_file():
        raise FileNotFoundError(f"No se encuentra el archivo:\n{path}")

    data = np.loadtxt(path, comments="#", delimiter=None, ndmin=2)

    if data.size == 0 or data.shape[1] != EXPECTED_COLUMNS:
        raise ValueError(
            f"{path.name}: se esperaban {EXPECTED_COLUMNS} columnas "
            "(simulacion, iteraciones, t_CPU, MCSS). "
            f"Se han encontrado {data.shape[1] if data.ndim == 2 else 'desconocidas'}."
        )

    if not np.all(np.isfinite(data)):
        raise ValueError(f"{path.name}: contiene valores NaN o infinitos.")

    # Columnas: 0 simulación, 1 iteraciones, 2 tiempo CPU, 3 MCSS.
    sim = data[:, 0]
    iterations = data[:, 1]
    cpu = data[:, 2]
    mcss = data[:, 3]

    if np.any(iterations <= 0):
        raise ValueError(f"{path.name}: hay iteraciones nulas o negativas.")
    if np.any(cpu < 0):
        raise ValueError(f"{path.name}: hay tiempos CPU negativos.")
    if np.any(mcss < 0):
        raise ValueError(f"{path.name}: hay valores MCSS negativos.")

    return {
        "path": path,
        "sim": sim,
        "iterations": iterations,
        "cpu": cpu,
        "mcss": mcss,
    }

def mean_sem(values):
    values = np.asarray(values, dtype=float)
    n = len(values)
    mean = float(np.mean(values))
    if n < 2:
        return mean, np.nan, np.nan
    std = float(np.std(values, ddof=1))
    sem = std / np.sqrt(n)
    return mean, std, sem

def ratio_mean_sem(numerator_mean, numerator_sem, denominator_mean, denominator_sem):
    """Cociente de medias y propagación aproximada suponiendo métodos independientes."""
    ratio = numerator_mean / denominator_mean
    if (not np.isfinite(numerator_sem) or not np.isfinite(denominator_sem)
            or numerator_mean == 0 or denominator_mean == 0):
        return ratio, np.nan
    sigma = abs(ratio) * np.sqrt(
        (numerator_sem / numerator_mean) ** 2
        + (denominator_sem / denominator_mean) ** 2
    )
    return ratio, sigma

def aggregate_cost_and_sem(cpu, iterations):
    """
    Coste agregado por iteración: media(t_CPU) / media(iteraciones).
    La incertidumbre se estima con propagación delta usando la covarianza
    entre t_CPU e iteraciones de las mismas simulaciones.
    """
    cpu = np.asarray(cpu, dtype=float)
    iterations = np.asarray(iterations, dtype=float)
    n = len(cpu)
    mean_cpu = np.mean(cpu)
    mean_it = np.mean(iterations)
    cost = mean_cpu / mean_it

    if n < 2 or mean_it == 0:
        return float(cost), np.nan

    var_cpu = np.var(cpu, ddof=1)
    var_it = np.var(iterations, ddof=1)
    cov = np.cov(cpu, iterations, ddof=1)[0, 1]

    variance = (
        var_cpu + cost**2 * var_it - 2.0 * cost * cov
    ) / (n * mean_it**2)

    return float(cost), float(np.sqrt(max(variance, 0.0)))

def collect_summary():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    records = []

    for kbt, reduced_t in zip(TEMPERATURES, REDUCED_T):
        g = load_method(kbt, "Glauber")
        nf = load_method(kbt, "N-Fold Way")

        if len(g["iterations"]) != len(nf["iterations"]):
            raise ValueError(
                f"kBT={kbt:.6f}: Glauber tiene {len(g['iterations'])} filas "
                f"y N-Fold Way tiene {len(nf['iterations'])}."
            )

        # Se asume que cada fila representa la misma simulación/índice en
        # ambos archivos solo para la estimación de la covarianza dentro
        # de cada método; no se emparejan filas entre métodos.
        ng, sg, seg = mean_sem(g["iterations"])
        nn, sn, sen = mean_sem(nf["iterations"])
        tg, stg, setg = mean_sem(g["cpu"])
        tn, stn, setn = mean_sem(nf["cpu"])

        cg, secg = aggregate_cost_and_sem(g["cpu"], g["iterations"])
        cn, secn = aggregate_cost_and_sem(nf["cpu"], nf["iterations"])

        cpu_ratio, cpu_ratio_sem = ratio_mean_sem(tg, setg, tn, setn)
        iter_ratio, iter_ratio_sem = ratio_mean_sem(ng, seg, nn, sen)

        records.append({
            "kBT": float(kbt),
            "T_Tc": float(reduced_t),
            "n_G": len(g["iterations"]),
            "n_NF": len(nf["iterations"]),
            "iter_G": ng, "iter_G_sem": seg, "iter_G_std": sg,
            "iter_NF": nn, "iter_NF_sem": sen, "iter_NF_std": sn,
            "cpu_G": tg, "cpu_G_sem": setg, "cpu_G_std": stg,
            "cpu_NF": tn, "cpu_NF_sem": setn, "cpu_NF_std": stn,
            "cost_G": cg, "cost_G_sem": secg,
            "cost_NF": cn, "cost_NF_sem": secn,
            "cpu_ratio": cpu_ratio, "cpu_ratio_sem": cpu_ratio_sem,
            "iter_ratio": iter_ratio, "iter_ratio_sem": iter_ratio_sem,
        })

    return records

def save_summary_csv(records, filename="resumen_comparacion.csv"):
    import csv
    path = OUTPUT_DIR / filename
    fields = list(records[0].keys())
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
    print(f"Resumen guardado en: {path}")

def finish_figure(fig, filename):
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    path = OUTPUT_DIR / filename
    fig.savefig(path, dpi=300, bbox_inches="tight")
    import matplotlib.pyplot as plt
    plt.close(fig)
    print(f"Gráfica guardada en: {path}")
