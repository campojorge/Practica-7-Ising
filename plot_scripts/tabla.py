from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# CONFIGURACIÓN
# ============================================================

BASE = Path(__file__).resolve().parent

CARPETA_DATOS = (BASE / "../data_results").resolve()
CARPETA_PLOTS = (BASE / "../plot_results").resolve()

N = 64
J = 1.0
H = -0.3

TEMPERATURAS = [
    1.361511,
    1.474970,
    1.588430,
    1.701889,
    1.815348,
]

TOLERANCIA_T = 5e-6

# None: espacios o tabuladores. Usa "," si separas con comas.
DELIMITADOR = None

# Pon 1 si hay una cabecera que no comienza por #.
SALTAR_FILAS = 0

NUM_PERMUTACIONES = 9999
SEMILLA = 123456

MOSTRAR_GRAFICA = False


# ============================================================
# LOCALIZACIÓN DE ARCHIVOS
# ============================================================

def obtener_temperatura(archivo):
    return float(archivo.stem.rsplit("_kBT=", 1)[1])


def buscar_archivo_glauber(temperatura):

    patron = f"N={N}_J={J:.6f}_H={H:.6f}_kBT=*.csv"

    coincidencias = []

    for archivo in CARPETA_DATOS.glob(patron):

        try:
            kBT = obtener_temperatura(archivo)
        except (ValueError, IndexError):
            continue

        if np.isclose(
            kBT,
            temperatura,
            rtol=0,
            atol=TOLERANCIA_T,
        ):
            coincidencias.append(archivo)

    if not coincidencias:
        raise FileNotFoundError(
            f"No se encontró Glauber para kBT={temperatura:.6f}."
        )

    if len(coincidencias) > 1:
        raise ValueError(
            f"Hay varios archivos para kBT={temperatura:.6f}."
        )

    return coincidencias[0]


# ============================================================
# LECTURA DE DATOS
# ============================================================

def leer_tiempos(archivo):

    datos = np.loadtxt(
        archivo,
        comments="#",
        delimiter=DELIMITADOR,
        skiprows=SALTAR_FILAS,
        ndmin=2,
    )

    if datos.size == 0 or datos.shape[1] != 4:
        raise ValueError(
            f"{archivo.name}: se esperan cuatro columnas."
        )

    if len(datos) < 2:
        raise ValueError(
            f"{archivo.name}: se necesitan al menos dos simulaciones."
        )

    identificadores = datos[:, 0]

    if not np.all(np.isfinite(identificadores)):
        raise ValueError(
            f"{archivo.name}: identificadores no válidos."
        )

    if len(np.unique(identificadores)) != len(datos):
        raise ValueError(
            f"{archivo.name}: hay simulaciones repetidas."
        )

    # Cuarta columna: tiempo de primera llegada a M=0.
    tiempos = datos[:, 3]

    if not np.all(np.isfinite(tiempos)) or np.any(tiempos < 0):
        raise ValueError(
            f"{archivo.name}: hay tiempos MCSS no válidos."
        )

    return tiempos


# ============================================================
# ESTADÍSTICO D Y VALOR p POR PERMUTACIONES
# ============================================================

def calcular_D_p(tiempos_g, tiempos_nf, rng):
    """
    Compara las distribuciones de Glauber y n-fold Way.

    Hipótesis nula: ambos métodos producen la misma distribución.
    Requiere realizaciones independientes.

    Los tiempos repetidos se tienen en cuenta correctamente.
    """

    n_g = len(tiempos_g)
    n_nf = len(tiempos_nf)
    n_total = n_g + n_nf

    tiempos = np.concatenate((tiempos_g, tiempos_nf))

    # Etiqueta 1: Glauber; etiqueta 0: n-fold.
    etiquetas = np.concatenate((
        np.ones(n_g, dtype=np.int64),
        np.zeros(n_nf, dtype=np.int64),
    ))

    orden = np.argsort(tiempos, kind="stable")

    tiempos_ordenados = tiempos[orden]
    etiquetas_ordenadas = etiquetas[orden]

    # Evaluamos las acumuladas después de todos los empates.
    finales = np.flatnonzero(
        np.r_[
            tiempos_ordenados[1:] != tiempos_ordenados[:-1],
            True,
        ]
    )

    total_acumulado = finales + 1

    def numerador_D(etiquetas_actuales):

        acumulado_g = np.cumsum(
            etiquetas_actuales,
            dtype=np.int64,
        )[finales]

        # F_G = acumulado_g / n_g
        # F_NF = (total_acumulado - acumulado_g) / n_nf
        #
        # Comparamos los numeradores enteros para evitar
        # errores de redondeo entre permutaciones.
        diferencia = (
            n_total * acumulado_g
            - n_g * total_acumulado
        )

        return int(np.max(np.abs(diferencia)))

    observado = numerador_D(etiquetas_ordenadas)

    D = observado / (n_g * n_nf)

    mayores_o_iguales = 0

    for _ in range(NUM_PERMUTACIONES):

        mezcladas = rng.permutation(etiquetas_ordenadas)

        if numerador_D(mezcladas) >= observado:
            mayores_o_iguales += 1

    p = (
        (mayores_o_iguales + 1)
        / (NUM_PERMUTACIONES + 1)
    )

    return D, p


# ============================================================
# TABLA EN LA TERMINAL Y EN PNG
# ============================================================

def mostrar_tabla(resultados):

    cabeceras = [
        "kBT",
        "Diferencia medias",
        "Diferencia varianzas",
        "D",
        "p",
    ]

    filas = []

    for r in resultados:
        filas.append([
            f"{r['kBT']:.6f}",
            f"{r['delta_media']:+.6g}",
            f"{r['delta_varianza']:+.6g}",
            f"{r['D']:.5f}",
            f"{r['p']:.4f}",
        ])

    # --------------------------------------------------------
    # TABLA EN LA TERMINAL
    # --------------------------------------------------------

    anchos = [
        max(len(cabeceras[j]), max(len(f[j]) for f in filas))
        for j in range(len(cabeceras))
    ]

    def formatear(fila):
        return " | ".join(
            valor.rjust(ancho)
            for valor, ancho in zip(fila, anchos)
        )

    print("\n" + formatear(cabeceras))
    print("-" * len(formatear(cabeceras)))

    for fila in filas:
        print(formatear(fila))

    print("\nDiferencias: n-fold Way − Glauber.")
    print("Medias en MCSS; varianzas muestrales en MCSS².")

    # --------------------------------------------------------
    # TABLA COMO IMAGEN
    # --------------------------------------------------------

    altura = 2.5 + 0.45 * len(filas)

    fig, ax = plt.subplots(figsize=(12, altura))
    ax.axis("off")

    tabla = ax.table(
        cellText=filas,
        colLabels=[
            r"$k_BT$",
            "Diferencia de medias\n(MCSS)",
            "Diferencia de varianzas\n(MCSS²)",
            "D",
            "p",
        ],
        colWidths=[0.15, 0.27, 0.28, 0.15, 0.15],
        cellLoc="center",
        loc="center",
    )

    tabla.auto_set_font_size(False)
    tabla.set_fontsize(11)
    tabla.scale(1, 2.1)

    for (fila, columna), celda in tabla.get_celld().items():

        celda.set_edgecolor("#dddddd")

        if fila == 0:
            celda.set_facecolor("#24476b")
            celda.set_text_props(color="white", weight="bold")
            celda.set_height(celda.get_height() * 1.35)

        else:
            celda.set_facecolor(
                "#edf3f8" if fila % 2 == 0 else "white"
            )

    ax.set_title(
        "Comparación de tiempos de primera llegada a M=0\n"
        f"N={N}, J={J:g}, H={H:g}",
        fontsize=15,
        pad=20,
    )

    fig.text(
        0.5,
        0.04,
        "Diferencias: n-fold Way − Glauber. "
        "Varianzas muestrales (ddof=1).\n"
        f"p por {NUM_PERMUTACIONES} permutaciones, "
        "sin corrección múltiple.",
        ha="center",
        fontsize=10,
    )

    fig.subplots_adjust(
        left=0.02,
        right=0.98,
        top=0.78,
        bottom=0.18,
    )

    salida = CARPETA_PLOTS / (
        f"tabla_estadisticos_N={N}_J={J:.6f}_H={H:.6f}.png"
    )

    fig.savefig(salida, dpi=300, bbox_inches="tight")

    if MOSTRAR_GRAFICA:
        plt.show()

    plt.close(fig)

    print(f"\nTabla guardada en: {salida}")


# ============================================================
# MAIN
# ============================================================

def main():

    if NUM_PERMUTACIONES < 1:
        raise ValueError("NUM_PERMUTACIONES debe ser positivo.")

    CARPETA_PLOTS.mkdir(parents=True, exist_ok=True)

    resultados = []

    # Una secuencia reproducible por temperatura.
    semillas = np.random.SeedSequence(SEMILLA).spawn(
        len(TEMPERATURAS)
    )

    for temperatura, semilla in zip(TEMPERATURAS, semillas):

        try:
            archivo_g = buscar_archivo_glauber(temperatura)

            archivo_nf = CARPETA_DATOS / (
                "N-FW_" + archivo_g.name
            )

            tiempos_g = leer_tiempos(archivo_g)
            tiempos_nf = leer_tiempos(archivo_nf)

        except (ValueError, OSError) as error:
            print(f"AVISO: {error}")
            continue

        kBT = obtener_temperatura(archivo_g)

        print(f"Procesando kBT={kBT:.6f}...", flush=True)

        rng = np.random.default_rng(semilla)

        D, p = calcular_D_p(tiempos_g, tiempos_nf, rng)

        resultados.append({
            "kBT": kBT,
            "delta_media": (
                np.mean(tiempos_nf) - np.mean(tiempos_g)
            ),
            "delta_varianza": (
                np.var(tiempos_nf, ddof=1)
                - np.var(tiempos_g, ddof=1)
            ),
            "D": D,
            "p": p,
        })

    if resultados:
        mostrar_tabla(resultados)
    else:
        print("No se pudo analizar ninguna pareja de archivos.")


if __name__ == "__main__":
    main()