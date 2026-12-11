from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# CONFIGURACIÓN
# ============================================================

BASE = Path(__file__).resolve().parent

CARPETA_DATOS = BASE / "../data_results"
CARPETA_PLOTS = BASE / "../plot_results"

TEMPERATURA = 50.0
TOLERANCIA_T = 1e-6

# None para espacios/tabulaciones; "," para comas.
DELIMITADOR = None

SALTAR_FILAS = 0

MOSTRAR_GRAFICAS = False
MOSTRAR_TEORIA = True


# ============================================================
# EXTRAER PARÁMETROS DEL NOMBRE
# ============================================================

def parametros(nombre):

    numero = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"

    pares = re.findall(
        rf"(?:^|_)(N|J|H|kBT)=({numero})(?=_|$)",
        nombre
    )

    p = {
        clave: float(valor)
        for clave, valor in pares
    }

    if not all(clave in p for clave in ("N", "J", "H", "kBT")):
        raise ValueError(
            "El nombre debe incluir N, J, H y kBT"
        )

    if p["N"] < 2 or not p["N"].is_integer():
        raise ValueError("N debe ser entero >= 2")

    return p


# ============================================================
# LEER Y PROMEDIAR LAS SIMULACIONES
# ============================================================

def leer_correlacion(archivo):

    # Columnas: simulación, tiempo MCSS, correlación Q.

    datos = np.loadtxt(
        archivo,
        comments="#",
        delimiter=DELIMITADOR,
        skiprows=SALTAR_FILAS,
        ndmin=2
    )

    if datos.size == 0 or datos.shape[1] != 3:
        raise ValueError(
            "Se esperan 3 columnas: simulacion, t_MCSS, Q"
        )

    if not np.isfinite(datos).all():
        raise ValueError("Hay valores NaN o infinitos")

    if np.any(datos[:, 1] < 0):
        raise ValueError("Hay tiempos negativos")

    if np.any(np.abs(datos[:, 2]) > 1 + 1e-8):
        raise ValueError(
            "La correlación debe estar entre -1 y 1"
        )

    tiempos = None
    curvas = []

    for sim in np.unique(datos[:, 0]):

        filas = datos[datos[:, 0] == sim]

        # Ordenar las medidas por tiempo.
        filas = filas[np.argsort(filas[:, 1])]

        t = filas[:, 1]
        q = filas[:, 2]

        if np.any(np.diff(t) <= 0):
            raise ValueError(
                f"Tiempos repetidos en la simulación {sim:g}"
            )

        if tiempos is None:

            tiempos = t.copy()

        elif (
            len(t) != len(tiempos)
            or not np.allclose(
                t, tiempos, rtol=0, atol=1e-9
            )
        ):

            raise ValueError(
                f"La simulación {sim:g} tiene tiempos "
                "distintos a los de la primera"
            )

        curvas.append(q)

    # Filas: simulaciones.
    # Columnas: tiempos de medida.

    curvas = np.asarray(curvas)

    n = len(curvas)

    # Media entre simulaciones.
    media = curvas.mean(axis=0)

    # Error estándar de la media.
    if n > 1:
        error = curvas.std(axis=0, ddof=1) / np.sqrt(n)
    else:
        error = None

    print(
        f"  {archivo.name}: "
        f"{n} simulaciones, {len(tiempos)} tiempos; "
        f"desde {tiempos[0]:g} hasta {tiempos[-1]:g} MCSS"
    )

    return tiempos, media, error, n


# ============================================================
# DIBUJAR CADA MÉTODO
# ============================================================

def dibujar(ax, archivo, metodo, p):

    if not archivo.is_file():

        print(f"Falta: {archivo.name}")
        return False

    try:

        t, media, error, n = leer_correlacion(archivo)

    except (ValueError, OSError) as exc:

        print(f"ERROR en {archivo.name}: {exc}")
        return False

    # Configuración de cada método.

    if metodo == "MonteCarlo Clásico":

        color = "tab:blue"
        marcador = "o"

    else:

        color = "tab:orange"
        marcador = "s"

    # --------------------------------------------------------
    # CURVA DE SIMULACIÓN
    # --------------------------------------------------------

    ax.plot(
        t,
        media,
        linestyle="-",
        marker=marcador,
        markersize=4,
        linewidth=1.6,
        markerfacecolor="none"
        if metodo == "n-fold Way" else color,
        color=color,
        label=f"{metodo} ({n} Simulaciones)",
        zorder=3
    )

    # --------------------------------------------------------
    # ERROR ESTÁNDAR
    # --------------------------------------------------------

    if error is not None:

        ax.fill_between(
            t,
            media - error,
            media + error,
            color=color,
            alpha=0.15,
            zorder=1
        )

    # --------------------------------------------------------
    # CURVAS TEÓRICAS
    # --------------------------------------------------------

    if (
        MOSTRAR_TEORIA
        and p["J"] == 0
        and p["H"] == 0
        and p["kBT"] > 0
    ):

        if metodo == "n-fold Way":

            tt = np.linspace(0, t.max(), 600)

            ax.plot(
                tt,
                np.exp(-tt),
                linestyle="--",
                linewidth=2,
                color=color,
                label=r"Teórica n-fold Way: $e^{-t}$",
                zorder=4
            )

        else:

            # Número de intentos completados hasta t.
            pasos = p["N"] * t

            # Evitar errores numéricos cerca de enteros.
            pasos = np.where(
                np.isclose(
                    pasos,
                    np.rint(pasos),
                    rtol=0,
                    atol=1e-8
                ),
                np.rint(pasos),
                np.floor(pasos)
            )

            teorica = np.exp(
                pasos * np.log1p(-1 / p["N"])
            )

            ax.plot(
                t,
                teorica,
                linestyle="--",
                linewidth=2,
                color=color,
                label=(
                    r"Teórica MonteCarlo Clásico: "
                    r"$(1-1/N)^{\lfloor Nt\rfloor}$"
                ),
                zorder=4
            )

    return True


# ============================================================
# EMPAREJAR FICHEROS Y GUARDAR LAS FIGURAS
# ============================================================

def main():

    grupos = {}

    METODOS = (
        ("MonteCarlo Clásico", "correlacion_"),
        ("n-fold Way", "correlacion_N-FW_")
    )

    # --------------------------------------------------------
    # BUSCAR ÚNICAMENTE LOS ARCHIVOS CON kBT = 50
    # --------------------------------------------------------

    for metodo, prefijo in METODOS:

        archivos = sorted(
            CARPETA_DATOS.glob(prefijo + "N=*.csv")
        )

        for archivo in archivos:

            nombre = archivo.stem[len(prefijo):]

            try:

                p = parametros(nombre)

            except ValueError as exc:

                print(f"ERROR en {nombre}: {exc}")
                continue

            # Filtrar por temperatura.

            if not np.isclose(
                p["kBT"],
                TEMPERATURA,
                rtol=0,
                atol=TOLERANCIA_T
            ):
                continue

            grupos.setdefault(nombre, {})[metodo] = archivo

    if not grupos:

        raise FileNotFoundError(
            f"No hay ficheros de correlación para "
            f"kBT = {TEMPERATURA:g} en "
            f"{CARPETA_DATOS.resolve()}"
        )

    CARPETA_PLOTS.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------------
    # GENERAR LAS GRÁFICAS
    # --------------------------------------------------------

    for nombre, archivos in sorted(grupos.items()):

        p = parametros(nombre)

        # Una única gráfica para ambos métodos.

        fig, ax = plt.subplots(
            figsize=(10, 6),
            constrained_layout=True
        )

        validos = []

        for metodo, prefijo in METODOS:

            archivo = archivos.get(
                metodo,
                CARPETA_DATOS / f"{prefijo}{nombre}.csv"
            )

            validos.append(
                dibujar(ax, archivo, metodo, p)
            )

        # ----------------------------------------------------
        # FORMATO DE LA GRÁFICA
        # ----------------------------------------------------

        ax.set_xlabel(
            "Tiempo (MCSS)",
            fontsize=14
        )

        ax.set_ylabel(
            r"$C(t)=\left\langle\frac{1}{N}"
            r"\sum_i\sigma_i(0)\sigma_i(t)\right\rangle$",
            fontsize=14
        )

        ax.tick_params(
            axis="both",
            labelsize=12
        )

        ax.grid(
            True,
            linestyle="--",
            alpha=0.35
        )

        ax.set_xlim(left=0)

        ax.set_title(
            "Correlación temporal de espines\n"
            rf"$N={p['N']:g},\quad "
            rf"J={p['J']:g},\quad "
            rf"H={p['H']:g},\quad "
            rf"k_BT={p['kBT']:g}$",
            fontsize=16,
            pad=12
        )

        if any(validos):

            ax.legend(
                fontsize=11,
                loc="upper right",
                framealpha=0.95
            )

            salida = (
                CARPETA_PLOTS
                / f"comparacion_correlacion_{nombre}.png"
            )

            fig.savefig(
                salida,
                dpi=300,
                bbox_inches="tight"
            )

            print(f"Guardado: {salida}")

            if MOSTRAR_GRAFICAS:
                plt.show()

        plt.close(fig)


if __name__ == "__main__":
    main()