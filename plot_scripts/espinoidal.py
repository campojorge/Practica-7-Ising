"""Ising N-Fold Way. Ejecutar con Python 3.9 o posterior, instalar Pillow con python -m pip install numpy Pillow."""
import numpy as np
import csv
import math
import re
import statistics as st
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
from functools import lru_cache

S = 4

@lru_cache(None)
def fuente(tam):
    for nombre in ("times.ttf", "DejaVuSerif.ttf", "/System/Library/Fonts/Supplemental/Times New Roman.ttf"):
        try:
            return ImageFont.truetype(nombre, tam*S)
        except OSError:
            pass
    return ImageFont.load_default(size=tam*S)

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "data_results"
OUT = BASE / "plot_results"
LS = (8, 16, 32, 64, 128)  # main.c escribe N=L**2
B = 4000
SEMILLA = 72135
TC = 2.269185  # k_B T_c para J=1
UMBRAL = 0.5  # MCSS
COLORES = ("#151515", "#146499", "#ba4b0d", "#007354", "#7d4387")


def leer(path):
    tiempos, ids = [], set()
    with path.open(encoding="utf-8-sig") as f:
        for i, line in enumerate(f, 1):
            line = line.partition("#")[0].strip()
            if not line:
                continue
            campos = re.split(r"[,;\s]+", line)
            if campos[-1].upper() == "MCSS":
                continue
            if len(campos) != 4:
                raise ValueError(f"fila {i} con {len(campos)} columnas")
            k = int(campos[0])
            if k in ids:
                raise ValueError(f"simulación duplicada en {path}: {k}")
            ids.add(k)
            t = float(campos[3])
            if not math.isfinite(t) or t < 0:
                raise ValueError(f"MCSS inválido en fila {i}")
            tiempos.append(t)
    if len(tiempos) < 2 or not any(tiempos):
        raise ValueError("se necesitan dos tiempos como mínimo y media positiva")
    return np.array(tiempos, dtype=float)


def estadistica(t):
    n = len(t)
    mu = t.mean()
    v = t.var(ddof=1)
    if n < 3 or v <= 0 or np.count_nonzero(t)<2:
        raise ValueError("Muestra insuficiente para estimar la incertidumbre")
    medias = mu-(t-mu)/(n-1)
    jack = ((n-1)*v-(t-mu)*(t-medias))/(n-2)/medias
    return mu,v,v/mu,jack.std(ddof=1)*(n-1)/np.sqrt(n)


def remuestrear(t,rng):
    # Referencia bajo independencia entre ficheros. La semilla compartida
    # en main.c impide garantizar esta hipótesis con una sola campaña.
    r = np.empty(B)
    for i in range(0,B,64):
        z = rng.choice(t,size=(min(64,B-i),len(t)))
        r[i:i+len(z)] = z.var(axis=1,ddof=1)/z.mean(axis=1)
    return r


def raices(x,r,metodo):
    """Una raíz por fila. Se descartan réplicas sin cruce único, sin extrapolar."""
    y = r-UMBRAL if metodo=="lineal" else np.log(r/UMBRAL)
    ok = np.isfinite(y).all(axis=1)
    cambio = (y[:,:-1]>0)!=(y[:,1:]>0)
    ok &= (cambio.sum(axis=1)==1)
    ind = np.where(ok)[0]
    out = np.full(len(y),np.nan)
    if not len(ind):
        return out
    k = cambio[ind].argmax(axis=1)
    a,b = y[ind,k],y[ind,k+1]
    h = np.diff(x)
    f = a/(a-b)
    if metodo=="log_pchip" and len(x)>2:
        # Hermite cúbico monótono sobre log R, sin oscilaciones entre nodos.
        d = np.diff(y,axis=1)/h
        m = np.zeros_like(y)
        w1,w2 = 2*h[1:]+h[:-1],h[1:]+2*h[:-1]
        l,u = d[:,:-1],d[:,1:]
        np.divide((w1+w2)*l*u,w1*u+w2*l,out=m[:,1:-1],where=l*u>0)
        for j,q in ((0,1),(-1,-2)):
            z = ((2*h[j]+h[q])*d[:,j]-h[j]*d[:,q])/(h[j]+h[q])
            m[:,j] = np.where(z*d[:,j]<=0,0,np.sign(z)*np.minimum(abs(z),3*abs(d[:,j])))
        lo,hi = np.zeros_like(a),np.ones_like(a)
        for _ in range(48):
            f = (lo+hi)/2
            val = (1-f)**2*((1+2*f)*a+f*h[k]*m[ind,k])+f*f*((3-2*f)*b+(f-1)*h[k]*m[ind,k+1])
            mismo = (val>0)==(a>0)
            lo,hi = np.where(mismo,f,lo),np.where(mismo,hi,f)
    out[ind] = x[k]+h[k]*f
    return out


def tabla(nombre, cabecera, filas):
    with (OUT / nombre).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cabecera.split())
        w.writerows(filas)


class Grafica:
    """Lienzo para figuras de una columna. Las coordenadas internas son tipográficas."""
    def __init__(self, limites, xt, yt, xlabel, ylabel):
        self.x0,self.x1,self.y0,self.y1 = limites
        self.img = Image.new("RGB",(816*S,584*S),"white")
        self.d = ImageDraw.Draw(self.img)
        self.d.rectangle((115*S,24*S,790*S,494*S),outline="black",width=round(1.5*S))
        for x,t in xt:
            a = self.X(x)
            h = 10 if t else 5
            self.linea(a,24,a,24+h)
            self.linea(a,494,a,494-h)
            if t:
                self.texto(a,518,t)
        for y,t in yt:
            b = self.Y(y)
            h = 10 if t else 5
            self.linea(115,b,115+h,b)
            self.linea(790,b,790-h,b)
            if t:
                self.texto(103,b,t,22,"rm")
        def rotulo(d,x,y,txt):
            if txt.endswith("Tc"):
                txt = txt[:-1]
                x -= 5
                dx = d.textlength(txt,font=fuente(29))/2
                d.text(((x+2)*S+dx,(y+8)*S),"c",font=fuente(20),fill="black",anchor="lm")
            d.text((x*S,y*S),txt,font=fuente(29),fill="black",anchor="mm")
        rotulo(self.d,453,556,xlabel)
        lab = Image.new("RGB",(465*S,48*S),"white")
        rotulo(ImageDraw.Draw(lab),232,24,ylabel)
        self.img.paste(lab.transpose(Image.Transpose.ROTATE_90),(3*S,26*S))

    def X(self,x):
        return 115+675*(x-self.x0)/(self.x1-self.x0)

    def Y(self,y):
        return 494-470*(y-self.y0)/(self.y1-self.y0)

    def texto(self,x,y,t,tam=22,ancla="mm"):
        self.d.text((x*S,y*S),t,font=fuente(tam),fill="black",anchor=ancla)

    def linea(self,x,y,u,v,color="black",width=1.4):
        self.d.line((x*S,y*S,u*S,v*S),fill=color,width=round(width*S))

    def simbolo(self,x,y,j):
        a,b,r = x*S,y*S,7*S
        color = COLORES[j]
        if j==0:
            self.d.ellipse((a-r,b-r,a+r,b+r),fill=color)
        elif j==1:
            self.d.rectangle((a-r,b-r,a+r,b+r),outline=color,width=2*S)
        elif j==2:
            self.d.polygon([(a,b-r*1.25),(a-r*1.2,b+r),(a+r*1.2,b+r)],fill=color)
        elif j==3:
            h = 1.35*r
            self.d.polygon([(a,b-h),(a-h,b),(a,b+h),(a+h,b)],outline=color,width=2*S)
        else:
            for k in (-1,1):
                self.linea(x-6,y-6*k,x+6,y+6*k,color,2.7)

    def guardar(self,nombre):
        self.img.save(OUT/nombre,dpi=(600,600))


def marcas(a,b):
    paso = (b-a)/6
    base = 10**math.floor(math.log10(paso))
    paso = min((base*k for k in (1,2,2.5,5,10)),key=lambda k:abs(k-paso))
    dec = max(0,-math.floor(math.log10(paso)))
    if round(paso,dec)!=paso:
        dec += 1
    return [(i*paso,f"{i*paso:.{dec}f}") for i in range(math.ceil(a/paso),math.floor(b/paso)+1)]


def curvas(series):
    valores = [UMBRAL]+[r for serie in series.values() for _,r in serie if r is not None]
    # Mantener visibles las varianzas nulas si se analizan otras muestras.
    if min(valores)>0:
        coord = math.log10
        y0,y1 = coord(min(valores))-.25,coord(max(valores))+.25
        sup = str.maketrans("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
        yt = []
        for i in range(math.floor(y0),math.ceil(y1)+1):
            for k in range(1,10):
                u = i+math.log10(k)
                if y0<=u<=y1:
                    yt.append((u,"10"+str(i).translate(sup) if k==1 else ""))
    else:
        coord = float
        y0,y1 = -.03*max(valores),1.1*max(valores)
        yt = marcas(y0,y1)
    xt = [(i/20,f"{i/20:.2f}") for i in range(12,21)]
    g = Grafica((.585,1.015,y0,y1),xt,yt,"T / Tc","Var(τ) / media(τ)  (MCSS)")
    y = g.Y(coord(UMBRAL))
    for a in range(116,790,18):
        g.linea(a,y,min(a+11,790),y,"#555555",1.6)
    for j,L in enumerate(LS):
        g.simbolo(615,57+32*j,j)
        g.texto(638,57+32*j,f"L = {L}",22,"lm")
        for t,r in series[L]:
            if r is not None:
                g.simbolo(g.X(t),g.Y(coord(r)),j)
    g.linea(598,217,611,217,"#555555",1.6)
    g.linea(617,217,630,217,"#555555",1.6)
    g.texto(638,217,"R = 0.5",22,"lm")
    g.guardar("cociente.png")


def ajustar(datos,metodo,filas,residuos):
    x = 1/np.log([L for L,t,e in datos])
    y = np.array([t for L,t,e in datos])
    e = np.array([e for L,t,e in datos])
    for libre in (True,False):
        X = np.column_stack((x,np.ones_like(x))) if libre else x[:,None]
        D = X/e[:,None]
        beta = np.linalg.lstsq(D,y/e,rcond=None)[0]
        cov = np.linalg.inv(D.T@D)
        se = np.sqrt(np.diag(cov))
        z = (y-X@beta)/e
        chi = z@z
        gl = len(y)-len(beta)
        # Comprobación independiente de la suma de cuadrados para tres puntos.
        if libre and len(y)==3:
            c = np.array([x[1]-x[2],x[2]-x[0],x[0]-x[1]])
            np.testing.assert_allclose(chi,(c@y)**2/np.sum((c*e)**2),atol=1e-8)
        modelo = "libre" if libre else "origen"
        filas.append((metodo,modelo,beta[0],se[0],beta[1] if libre else 0,se[1] if libre else None,
                      cov[0,1] if libre else None,chi,gl))
        for (L,t,sigma),pred,zi in zip(datos,X@beta,z):
            residuos.append((metodo,modelo,L,t,sigma,pred,t-pred,zi))
        print(metodo,modelo,"m = %.6f ± %.6f"%(beta[0],se[0]),
              "b = %.6f ± %.6f"%(beta[1],se[1]) if libre else "b fijo = 0",
              "chi2 = %.3f, gl = %d"%(chi,gl))
        if libre:
            linea = beta
    return linea


def dibujar(datos,linea):
    n = len(datos)
    xs = [1/math.log(L) for L,t,e in datos]
    if n>=2:
        m,b = linea
    def limites(v, margen):
        a,b = min(v),max(v)
        h = (b-a)*margen if b>a else .01
        return a-h,b+h
    x0,x1 = limites(xs or [0,.25], .13)
    extremos = [t+k*(e or 0) for L,t,e in datos for k in (-1,1)]
    if n>=2:
        extremos.extend([m*min(xs)+b,m*max(xs)+b])
    y0,y1 = limites(extremos or [.6,1], .18)
    g = Grafica((x0,x1,y0,y1),marcas(x0,x1),marcas(y0,y1),"1 / ln L","T* / Tc")
    if n>=2:
        u,v = min(xs),max(xs)
        g.linea(g.X(u),g.Y(m*u+b),g.X(v),g.Y(m*v+b),"#175c87",2.3)
        g.linea(146,65,194,65,"#175c87",2.3)
        g.texto(208,65,"Ajuste lineal",22,"lm")
    else:
        print("Faltan cruces para ajustar")
    for (L,t,e),x in zip(datos,xs):
        a,bp = g.X(x),g.Y(t)
        if e:
            g.linea(a,g.Y(t-e),a,g.Y(t+e))
            for y in (t-e,t+e):
                g.linea(a-10,g.Y(y),a+10,g.Y(y))
        g.d.ellipse(((a-6)*S,(bp-6)*S,(a+6)*S,(bp+6)*S),outline="black",width=2*S)
        # Los tamaños se identifican directamente en la abscisa.
    g.guardar("espinoidal.png")


def main():
    if not DATA.is_dir():
        raise SystemExit(f"No se encuentra {DATA}")
    OUT.mkdir(exist_ok=True)
    series, resumen, resultados = {}, [], []
    metodos = ("lineal","log_lineal","log_pchip")
    datos = {m:[] for m in metodos}
    print("Errores estadísticos condicionales a independencia entre ficheros.")
    for L in LS:
        N = L*L
        archivos = sorted((float(p.stem.split("=")[-1])/TC,p)
                          for p in DATA.glob(f"N-FW_N={N}_J=1.000000_H=-0.300000_kBT=*.csv"))
        archivos = [(x,p) for x,p in archivos if .6-1e-5<=x<=1+1e-5]
        if not archivos:
            series[L] = []
            resultados.append((N,L,"sin datos"))
            continue
        x = np.array([v for v,p in archivos])
        if np.any(np.diff(x)<=0):
            raise ValueError(f"Temperatura duplicada, N={N}")
        muestras = [leer(p) for _,p in archivos]
        stats = np.array([estadistica(t) for t in muestras])
        r = stats[:,2]
        series[L] = list(zip(x,r))
        for v,t,s in zip(x,muestras,stats):
            resumen.append((N,L,v*TC,v,len(t),*s))
        cambios = np.flatnonzero((r[:-1]>UMBRAL)!=(r[1:]>UMBRAL))
        if len(cambios)!=1 or np.max(np.diff(x),initial=0)>.0501:
            print(f"L={L}: {len(cambios)} cruces, comprobar cobertura")
            resultados.append((N,L,"sin cruce único o malla incompleta"))
            continue
        k = cambios[0]
        rng = np.random.default_rng([SEMILLA,N])
        replicas = np.column_stack([remuestrear(t,rng) for t in muestras])
        # Se vuelve a buscar el intervalo en cada réplica.
        matriz = np.vstack((r,replicas))
        for metodo in metodos:
            roots = raices(x,matriz,metodo)
            t = roots[0]
            vals = roots[1:][np.isfinite(roots[1:])]
            if len(vals)<2:
                raise ValueError(f"Remuestreo insuficiente para L={L}")
            e = vals.std(ddof=1)
            f = (t-x[k])/(x[k+1]-x[k])
            delta = np.diff(x)[k]*np.hypot((1-f)*stats[k,3],f*stats[k+1,3])/abs(r[k]-r[k+1]) if metodo=="lineal" else None
            resultados.append((N,L,metodo,x[k],x[k+1],t,t*TC,e,*np.quantile(vals,[.025,.975]),len(vals),B,delta))
            print(f"L={L} {metodo}: {t:.7f} ± {e:.7f}, {len(vals)}/{B}")
            if len(vals)>=.95*B and e>0:
                datos[metodo].append((L,t,e))
    if not resumen:
        raise SystemExit("No se encontraron archivos válidos")
    tabla("estadisticas.csv","N L kBT T_Tc n media varianza R error_jackknife",resumen)
    tabla("cruces.csv","N L metodo_o_estado Tmin Tmax T_estrella_Tc kBT_estrella error_bootstrap p025 p975 validas B error_jackknife_lineal",resultados)
    filas,residuos = [],[]
    principal = "log_pchip"
    rectas = {m:ajustar(d,m,filas,residuos) for m,d in datos.items() if len(d)>=2}
    tabla("ajuste.csv","metodo modelo m error_m b error_b cov_mb chi2 gl",filas)
    tabla("residuos.csv","metodo modelo L observado error prediccion residuo residuo_sobre_error",residuos)
    curvas(series)
    dibujar(datos[principal],rectas.get(principal))
    print("Figura:",principal,". Resultados en",OUT)


if __name__=="__main__":
    main()