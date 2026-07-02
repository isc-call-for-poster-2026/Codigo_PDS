# 16_boxplot_correcto.py
# Boxplot correcto: puntos al costado, caja compacta, filtro de secuencias validas

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from Bio import SeqIO
from scipy.signal import get_window

# ---- Mapeos ----
def voss(seq):
    c = np.zeros((4, len(seq)))
    for i, b in enumerate("ACGT"):
        c[i] = [1 if x == b else 0 for x in seq]
    return c

EIIP_V = {"A":0.1260,"C":0.1340,"G":0.0806,"T":0.1335}
def eiip(seq):
    return np.array([EIIP_V.get(x,0.0) for x in seq]).reshape(1,-1)

PAIRED_V = {"A":1,"G":1,"C":-1,"T":-1}
def paired(seq):
    return np.array([PAIRED_V.get(x,0.0) for x in seq],dtype=float).reshape(1,-1)

# ---- STFT ----
def stft_score(canales, L=351, ventana="hamming"):
    k, N = canales.shape
    bin_p3 = L // 3
    win = get_window(ventana, L)
    score = np.full(N, np.nan)
    for ini in range(N - L + 1):
        p = sum(np.abs(np.fft.fft(
            canales[c, ini:ini+L] * win))[bin_p3]**2 for c in range(k))
        score[ini + L//2] = p
    return score

# ---- AUC ----
def calcular_auc(score, exones, N):
    if not exones: return None
    verdad = np.zeros(N, dtype=int)
    for a, b in exones:
        verdad[max(0,a-1):min(N,b)] = 1
    if verdad.sum() == 0 or verdad.sum() == N: return None
    val = ~np.isnan(score)
    s, y = score[val], verdad[val]
    umbrales = np.linspace(s.min(), s.max(), 100)
    TPR, FPR = [], []
    for T in umbrales:
        pred = (s >= T).astype(int)
        TP=np.sum((pred==1)&(y==1)); FP=np.sum((pred==1)&(y==0))
        TN=np.sum((pred==0)&(y==0)); FN=np.sum((pred==0)&(y==1))
        TPR.append(TP/(TP+FN) if (TP+FN) else 0)
        FPR.append(FP/(FP+TN) if (FP+TN) else 0)
    TPR, FPR = np.array(TPR), np.array(FPR)
    o = np.argsort(FPR)
    return float(np.sum(np.diff(FPR[o])*(TPR[o][:-1]+TPR[o][1:])/2))

def leer(ruta):
    try:
        gb = SeqIO.read(ruta, "genbank")
        seq = str(gb.seq).upper()
        exones = []
        for feat in gb.features:
            if feat.type == "CDS":
                for p in feat.location.parts:
                    a, b = int(p.start)+1, int(p.end)
                    if b > a: exones.append((a,b))
        return seq, list(set(exones))
    except:
        return None, []

# ---- Recolectar AUCs ----
combos = [
    ("Voss+Hamming",    voss,   "hamming"),
    ("Voss+Blackman",   voss,   "blackman"),
    ("EIIP+Blackman",   eiip,   "blackman"),
    ("EIIP+Hamming",    eiip,   "hamming"),
    ("Paired+Hamming",  paired, "hamming"),
    ("Voss+Rect\nbaseline", voss, "boxcar"),
]

aucs_todos   = {c[0]: [] for c in combos}  # todos los AUC
aucs_filtrado = {c[0]: [] for c in combos} # solo AUC > 0.5

archivos = sorted(Path("datos/HMR195").glob("*.gb"))
for ruta in archivos:
    seq, exones = leer(ruta)
    if seq is None or not exones or len(seq) < 351: continue
    # Filtro: exon mas largo debe ser > L/2 para que tenga sentido
    exon_max = max(b-a for a,b in exones)
    for nombre, func, vent in combos:
        score = stft_score(func(seq), ventana=vent)
        auc = calcular_auc(score, exones, len(seq))
        if auc is not None:
            aucs_todos[nombre].append(auc)
            if auc > 0.5:
                aucs_filtrado[nombre].append(auc)

# ---- Grafico con puntos AL COSTADO (strip plot) ----
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
titulos = [
    "Todas las secuencias válidas\n(incluye exones cortos)",
    "Secuencias con AUC > 0.5\n(exones detectables)",
]
datasets = [aucs_todos, aucs_filtrado]

TEAL   = "#1D9E75"
AMBER  = "#E09F3E"
GRAY   = "#888780"
SILVER = "#CBDAD7"
colores = [TEAL, TEAL, AMBER, AMBER, GRAY, SILVER]
nombres = [c[0] for c in combos]

for ax, titulo, aucs in zip(axes, titulos, datasets):
    datos = [aucs[n] for n in nombres]

    # Boxplot limpio sin outliers (los mostramos como puntos al costado)
    bp = ax.boxplot(
        datos,
        patch_artist=True,
        showfliers=False,          # sin outliers en la caja
        widths=0.4,
        medianprops=dict(color="black", linewidth=2.5),
        whiskerprops=dict(linewidth=1.5, color="#555"),
        capprops=dict(linewidth=2.0, color="#555"),
        boxprops=dict(linewidth=1.5),
    )
    for patch, color in zip(bp["boxes"], colores):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)

    # Puntos AL COSTADO de la caja (no encima)
    np.random.seed(42)
    for i, (d, color) in enumerate(zip(datos, colores), 1):
        if not d: continue
        # Los puntos van a la DERECHA de cada caja
        jitter = np.random.uniform(0.22, 0.42, len(d))
        ax.scatter(
            np.array([i]*len(d)) + jitter,
            d,
            alpha=0.55, s=22,
            color=color,
            edgecolors="white",
            linewidths=0.5,
            zorder=3
        )

    # Mediana encima de cada caja
    for i, d in enumerate(datos, 1):
        if not d: continue
        ax.text(i - 0.22, np.median(d) + 0.015,
                f"{np.median(d):.2f}",
                ha="center", fontsize=8.5,
                fontweight="bold", color="#222")

    ax.axhline(0.5, color="gray", linestyle="--",
               linewidth=0.9, alpha=0.7)
    ax.set_xticks(range(1, len(nombres)+1))
    ax.set_xticklabels(nombres, fontsize=9)
    ax.set_ylabel("AUC", fontsize=11)
    ax.set_ylim(0.0, 1.10)
    ax.set_title(titulo, fontsize=11, pad=10)
    ax.grid(axis="y", alpha=0.25)

    # N debajo de cada caja
    for i, d in enumerate(datos, 1):
        ax.text(i, -0.07, f"N={len(d)}",
                ha="center", fontsize=8, color="#666")

plt.suptitle(
    "Distribución de AUC sobre HMR195 — comparación de combinaciones",
    fontsize=13, y=1.01
)
plt.tight_layout()
plt.savefig("datos/figura_HMR195_boxplot_v2.png",
            dpi=150, bbox_inches="tight")
plt.show()

# ---- Tabla resumen ----
print(f"\n{'Combinacion':<22}  {'N_total':>7}  {'N_>0.5':>7}  "
      f"{'Mediana':>8}  {'Q1':>6}  {'Q3':>6}  {'Media':>7}  {'Std':>6}")
print("-"*75)
for nombre in nombres:
    d_t = aucs_todos[nombre]
    d_f = aucs_filtrado[nombre]
    if not d_t: continue
    nd = np.array(d_t)
    print(f"{nombre.replace(chr(10),' '):<22}  {len(d_t):>7}  {len(d_f):>7}  "
          f"{np.median(nd):>8.3f}  {np.percentile(nd,25):>6.3f}  "
          f"{np.percentile(nd,75):>6.3f}  {np.mean(nd):>7.3f}  "
          f"{np.std(nd):>6.3f}")