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
    10,
    20,
    30,
    40,
    50,
]

TOLERANCIA_T = 5e-6

DELIMITADOR = None
SALTAR_FILAS = 0

NUM_PERMUTACIONES = 9999
SEMILLA = 123456

MOSTRAR_GRAFICA = False


# ============================================================
# LOCALIZACIÓN DE ARCHIVOS
# ============================================================

def obtener_temperatura(archivo):

    return float(archivo.stem.rsplit("_kBT=", 1)[1])


def buscar_archivo_mc(temperatura):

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
            "No se encontró Monte Carlo Convencional "
            f"para kBT={temperatura:.6f}."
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
# ESTADÍSTICO D Y P-VALOR POR PERMUTACIONES
# ============================================================

def calcular_D_p(tiempos_mc, tiempos_nf, rng):
    """
    Compara las distribuciones de Monte Carlo Convencional
    y n-fold Way.

    Hipótesis nula:
    ambos métodos producen la misma distribución.

    Requiere realizaciones independientes.
    """

    n_mc = len(tiempos_mc)
    n_nf = len(tiempos_nf)
    n_total = n_mc + n_nf

    tiempos = np.concatenate((
        tiempos_mc,
        tiempos_nf,
    ))

    # Etiqueta 1: Monte Carlo Convencional.
    # Etiqueta 0: n-fold Way.

    etiquetas = np.concatenate((
        np.ones(n_mc, dtype=np.int64),
        np.zeros(n_nf, dtype=np.int64),
    ))

    orden = np.argsort(
        tiempos,
        kind="stable",
    )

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

        acumulado_mc = np.cumsum(
            etiquetas_actuales,
            dtype=np.int64,
        )[finales]

        # Diferencia entre las funciones acumuladas,
        # utilizando numeradores enteros.

        diferencia = (
            n_total * acumulado_mc
            - n_mc * total_acumulado
        )

        return int(
            np.max(np.abs(diferencia))
        )

    # --------------------------------------------------------
    # ESTADÍSTICO OBSERVADO
    # --------------------------------------------------------

    observado = numerador_D(
        etiquetas_ordenadas
    )

    D = observado / (n_mc * n_nf)

    # --------------------------------------------------------
    # CONTRASTE POR PERMUTACIONES
    # --------------------------------------------------------

    mayores_o_iguales = 0

    for _ in range(NUM_PERMUTACIONES):

        mezcladas = rng.permutation(
            etiquetas_ordenadas
        )

        if numerador_D(mezcladas) >= observado:

            mayores_o_iguales += 1

    p = (
        (mayores_o_iguales + 1)
        / (NUM_PERMUTACIONES + 1)
    )

    return D, p


# ============================================================
# FORMATO DECIMAL
# ============================================================

def formato_decimal(valor, decimales):

    return f"{valor:.{decimales}f}".replace(".", ",")


# ============================================================
# TABLA EN LA TERMINAL Y PNG
# ============================================================

def mostrar_tabla(resultados):

    # ========================================================
    # FORMATEAR RESULTADOS
    # ========================================================

    filas = []

    for r in resultados:

        filas.append([
            f"{r['kBT']:g}".replace(".", ","),
            formato_decimal(r["delta_media"], 6),
            formato_decimal(r["delta_varianza"], 6),
            formato_decimal(r["D"], 5),
            formato_decimal(r["p"], 4),
        ])

    # ========================================================
    # TABLA EN LA TERMINAL
    # ========================================================

    cabeceras_terminal = [
        "kBT",
        "|Delta media|",
        "|Delta varianza|",
        "D_KS",
        "p",
    ]

    anchos = [
        max(
            len(cabeceras_terminal[j]),
            max(len(f[j]) for f in filas),
        )
        for j in range(len(cabeceras_terminal))
    ]

    def formatear(fila):

        return " | ".join(
            valor.rjust(ancho)
            for valor, ancho in zip(fila, anchos)
        )

    print("\n" + formatear(cabeceras_terminal))
    print("-" * len(formatear(cabeceras_terminal)))

    for fila in filas:
        print(formatear(fila))

    print("\nMonte Carlo Convencional vs. n-fold Way.")
    print("Diferencias en valor absoluto.")
    print("Medias en MCSS y varianzas en MCSS².")

    # ========================================================
    # ESTILO DE LA TABLA
    # ========================================================

    estilo = {
        "font.family": "serif",
        "font.serif": [
            "Times New Roman",
            "STIXGeneral",
            "DejaVu Serif",
        ],
        "mathtext.fontset": "stix",
        "font.size": 12,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "text.color": "black",
    }

    with plt.rc_context(estilo):

        n_filas = len(filas)

        fig, ax = plt.subplots(
            figsize=(8, 0.9 + 0.30 * n_filas)
        )

        fig.subplots_adjust(
            left=0.01,
            right=0.99,
            top=0.99,
            bottom=0.01,
        )

        ax.set_axis_off()
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)

        # ====================================================
        # GEOMETRÍA DE LAS COLUMNAS
        # ====================================================

        x0 = 0.015
        x1 = 0.985

        proporciones = np.array([
            0.15,
            0.26,
            0.26,
            0.17,
            0.16,
        ])

        proporciones /= proporciones.sum()

        bordes = np.concatenate((
            [x0],
            x0 + (x1 - x0) * np.cumsum(proporciones),
        ))

        centros = (
            bordes[:-1] + bordes[1:]
        ) / 2

        # ====================================================
        # GEOMETRÍA VERTICAL
        # ====================================================

        y_titulo = 0.94
        y_top = 0.85
        y_header = 0.75
        y_linea_header = 0.64
        y_bottom = 0.025

        espacio_datos = (
            y_linea_header - y_bottom
        ) / n_filas

        # ====================================================
        # TÍTULO
        # ====================================================

        ax.text(
            0.5,
            y_titulo,
            "Comparación estadística a altas temperaturas",
            ha="center",
            va="center",
            fontsize=16,
            fontstyle="italic",
        )

        # ====================================================
        # LÍNEAS HORIZONTALES
        # ====================================================

        ax.hlines(
            y_top,
            x0,
            x1,
            colors="black",
            linewidth=1.6,
        )

        ax.hlines(
            y_linea_header,
            x0,
            x1,
            colors="black",
            linewidth=0.9,
        )

        ax.hlines(
            y_bottom,
            x0,
            x1,
            colors="black",
            linewidth=1.6,
        )

        # ====================================================
        # CABECERAS
        # ====================================================

        cabeceras = [
            r"$k_BT$",
            r"$|\Delta\mu|$",
            r"$|\Delta\sigma^2|$",
            r"$D_{\mathrm{KS}}$",
            r"$p$",
        ]

        unidades = [
            "",
            "(MCSS)",
            "(MCSS²)",
            "",
            "",
        ]

        for i, (texto, unidad) in enumerate(
            zip(cabeceras, unidades)
        ):

            if unidad:

                ax.text(
                    centros[i],
                    y_header + 0.035,
                    texto,
                    ha="center",
                    va="center",
                    fontsize=15,
                )

                ax.text(
                    centros[i],
                    y_header - 0.045,
                    unidad,
                    ha="center",
                    va="center",
                    fontsize=11,
                )

            else:

                ax.text(
                    centros[i],
                    y_header,
                    texto,
                    ha="center",
                    va="center",
                    fontsize=15,
                )

        # ====================================================
        # FILAS DE DATOS
        # ====================================================

        for i, fila in enumerate(filas):

            y = (
                y_linea_header
                - (i + 0.5) * espacio_datos
            )

            for j, valor in enumerate(fila):

                ax.text(
                    centros[j],
                    y,
                    valor,
                    ha="center",
                    va="center",
                    fontsize=14,
                )

        # ====================================================
        # GUARDAR IMAGEN
        # ====================================================

        salida = CARPETA_PLOTS / (
            f"tabla_estadisticos_altas_temperaturas_"
            f"N={N}_J={J:.6f}_H={H:.6f}_Word.png"
        )

        fig.savefig(
            salida,
            dpi=600,
            bbox_inches="tight",
            pad_inches=0.025,
            facecolor="white",
        )

        if MOSTRAR_GRAFICA:
            plt.show()

        plt.close(fig)

    print(f"\nTabla guardada en: {salida}")


# ============================================================
# PROGRAMA PRINCIPAL
# ============================================================

def main():

    if NUM_PERMUTACIONES < 1:

        raise ValueError(
            "NUM_PERMUTACIONES debe ser positivo."
        )

    CARPETA_PLOTS.mkdir(
        parents=True,
        exist_ok=True,
    )

    resultados = []

    # Una secuencia reproducible por temperatura.
    semillas = np.random.SeedSequence(SEMILLA).spawn(
        len(TEMPERATURAS)
    )

    for temperatura, semilla in zip(
        TEMPERATURAS,
        semillas,
    ):

        try:

            archivo_mc = buscar_archivo_mc(
                temperatura
            )

            archivo_nf = CARPETA_DATOS / (
                "N-FW_" + archivo_mc.name
            )

            tiempos_mc = leer_tiempos(
                archivo_mc
            )

            tiempos_nf = leer_tiempos(
                archivo_nf
            )

        except (ValueError, OSError) as error:

            print(f"AVISO: {error}")
            continue

        kBT = obtener_temperatura(
            archivo_mc
        )

        print(
            f"\nProcesando kBT={kBT:g}...",
            flush=True,
        )

        rng = np.random.default_rng(
            semilla
        )

        # ----------------------------------------------------
        # ESTADÍSTICO KS Y P-VALOR
        # ----------------------------------------------------

        D, p = calcular_D_p(
            tiempos_mc,
            tiempos_nf,
            rng,
        )

        # ----------------------------------------------------
        # DIFERENCIA ABSOLUTA DE MEDIAS
        # ----------------------------------------------------

        delta_media = abs(
            np.mean(tiempos_nf)
            - np.mean(tiempos_mc)
        )

        # ----------------------------------------------------
        # DIFERENCIA ABSOLUTA DE VARIANZAS
        # ----------------------------------------------------

        delta_varianza = abs(
            np.var(tiempos_nf, ddof=1)
            - np.var(tiempos_mc, ddof=1)
        )

        resultados.append({
            "kBT": kBT,
            "delta_media": delta_media,
            "delta_varianza": delta_varianza,
            "D": D,
            "p": p,
        })

        print(
            f"  Diferencia de medias: "
            f"{delta_media:.6f} MCSS"
        )

        print(
            f"  Diferencia de varianzas: "
            f"{delta_varianza:.6f} MCSS²"
        )

        print(f"  D_KS = {D:.5f}")
        print(f"  p = {p:.4f}")

    # --------------------------------------------------------
    # GENERAR TABLA FINAL
    # --------------------------------------------------------

    if resultados:

        mostrar_tabla(resultados)

    else:

        print(
            "No se pudo analizar ninguna pareja de archivos."
        )


if __name__ == "__main__":

    main()