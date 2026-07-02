# 15_figura_HMR195.py
# Figura limpia del benchmark HMR195 — boxplot real con estadisticas

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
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

# ---- Metricas ----
def evaluar(score, exones, N):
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
    AUC = np.sum(np.diff(FPR[o])*(TPR[o][:-1]+TPR[o][1:])/2)
    return AUC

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
    ("Voss+Hamming",       voss,   "hamming"),
    ("Voss+Blackman",      voss,   "blackman"),
    ("EIIP+Blackman",      eiip,   "blackman"),
    ("EIIP+Hamming",       eiip,   "hamming"),
    ("Paired+Hamming",     paired, "hamming"),
    ("Voss+Rect\n(baseline)", voss, "boxcar"),
]

aucs = {c[0]: [] for c in combos}
archivos = sorted(Path("datos/HMR195").glob("*.gb"))

for ruta in archivos:
    seq, exones = leer(ruta)
    if seq is None or not exones or len(seq) < 351: continue
    for nombre, func, vent in combos:
        score = stft_score(func(seq), ventana=vent)
        auc = evaluar(score, exones, len(seq))
        if auc is not None:
            aucs[nombre].append(auc)

# ---- Figura ----
TEAL   = "#1D9E75"
AMBER  = "#E09F3E"
GRAY   = "#888780"
SILVER = "#CBDAD7"
colores = [TEAL, TEAL, AMBER, AMBER, GRAY, SILVER]

fig, ax = plt.subplots(figsize=(11, 6))

nombres = [c[0] for c in combos]
datos   = [aucs[n] for n in nombres]

bp = ax.boxplot(
    datos,
    patch_artist=True,
    notch=False,
    widths=0.55,
    medianprops=dict(color="white", linewidth=2.5),
    whiskerprops=dict(linewidth=1.5, linestyle="--", color="#333"),
    capprops=dict(linewidth=2, color="#333"),
    flierprops=dict(marker="o", markerfacecolor="#444",
                    markersize=5, linestyle="none", alpha=0.5),
    boxprops=dict(linewidth=1.5),
)

for patch, color in zip(bp["boxes"], colores):
    patch.set_facecolor(color)
    patch.set_alpha(0.82)

# Superponer puntos individuales (jitter)
np.random.seed(42)
for i, (d, color) in enumerate(zip(datos, colores), 1):
    jitter = np.random.uniform(-0.18, 0.18, len(d))
    ax.scatter(np.full(len(d), i) + jitter, d,
               alpha=0.45, s=18, color=color, zorder=3)

# Anotaciones de mediana y N
for i, (nombre, d) in enumerate(zip(nombres, datos), 1):
    med = np.median(d)
    ax.text(i, med + 0.03, f"Med={med:.2f}",
            ha="center", va="bottom", fontsize=8.5,
            fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.2",
                      facecolor=colores[i-1], alpha=0.85, edgecolor="none"))
    ax.text(i, -0.06, f"N={len(d)}", ha="center",
            va="top", fontsize=8, color="#555")

ax.axhline(0.5, color="gray", linestyle="--",
           linewidth=0.9, label="Azar (AUC=0.5)")
ax.set_xticks(range(1, len(nombres)+1))
ax.set_xticklabels(nombres, fontsize=10)
ax.set_ylabel("AUC", fontsize=12)
ax.set_ylim(-0.1, 1.12)
ax.set_title(
    f"Distribución de AUC sobre HMR195 subset (N=54 secuencias válidas)\n"
    f"Cada punto = una secuencia. Línea blanca = mediana.",
    fontsize=12, pad=12
)

# Leyenda de colores
leyenda = [
    mpatches.Patch(color=TEAL,   label="Voss"),
    mpatches.Patch(color=AMBER,  label="EIIP"),
    mpatches.Patch(color=GRAY,   label="Paired"),
    mpatches.Patch(color=SILVER, label="Baseline"),
]
ax.legend(handles=leyenda, loc="lower right", fontsize=9)
ax.grid(axis="y", alpha=0.3)
plt.tight_layout()
plt.savefig("datos/figura_HMR195_boxplot.png", dpi=150, bbox_inches="tight")
plt.show()
print("Figura guardada en datos/figura_HMR195_boxplot.png")

# ---- Tabla resumen con mediana ----
print(f"\n{'Combinacion':<22} {'N':>4}  {'Mediana AUC':>12}  {'Media AUC':>10}  {'Std':>6}")
print("-"*60)
for nombre, d in aucs.items():
    if d:
        print(f"{nombre.replace(chr(10),' '):<22} {len(d):>4}  "
              f"{np.median(d):>12.3f}  {np.mean(d):>10.3f}  {np.std(d):>6.3f}")