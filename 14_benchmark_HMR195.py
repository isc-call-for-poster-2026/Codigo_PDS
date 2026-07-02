# 14_benchmark_HMR195.py
# Fase 3: benchmark sobre HMR195 (subconjunto disponible en NCBI)
# Corre las mejores combinaciones sobre cada secuencia y reporta
# promedios y desviacion estandar — las metricas para el paper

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
    return np.array([EIIP_V.get(x, 0.0) for x in seq]).reshape(1,-1)

PAIRED_V = {"A":1,"G":1,"C":-1,"T":-1}
def paired(seq):
    return np.array([PAIRED_V.get(x, 0.0) for x in seq],dtype=float).reshape(1,-1)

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
    if not exones:
        return None
    verdad = np.zeros(N, dtype=int)
    for a, b in exones:
        verdad[max(0,a-1):min(N,b)] = 1
    # Necesitamos al menos 1 positivo y 1 negativo para ROC
    if verdad.sum() == 0 or verdad.sum() == N:
        return None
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
    o = np.argsort(FPR); fpr, tpr = FPR[o], TPR[o]
    AUC = np.sum(np.diff(fpr)*(tpr[:-1]+tpr[1:])/2)
    # Umbral Youden
    idx = np.argmax(TPR - FPR)
    T_opt = umbrales[idx]
    pred = (s >= T_opt).astype(int)
    TP=np.sum((pred==1)&(y==1)); FP=np.sum((pred==1)&(y==0))
    TN=np.sum((pred==0)&(y==0)); FN=np.sum((pred==0)&(y==1))
    Sn  = TP/(TP+FN)   if (TP+FN)  else 0
    Sp  = TN/(TN+FP)   if (TN+FP)  else 0
    Acc = (TP+TN)/(TP+TN+FP+FN)
    Pre = TP/(TP+FP)   if (TP+FP)  else 0
    F1  = 2*Pre*Sn/(Pre+Sn) if (Pre+Sn) else 0
    den = np.sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
    MCC = (TP*TN-FP*FN)/den if den else 0
    return {"AUC":AUC,"Sn":Sn,"Sp":Sp,"Acc":Acc,"F1":F1,"MCC":MCC}

# ---- Leer exones del GenBank ----
def leer_exones(ruta_gb):
    try:
        gb = SeqIO.read(ruta_gb, "genbank")
        seq = str(gb.seq).upper()
        exones = []
        for feat in gb.features:
            if feat.type == "CDS":
                for parte in feat.location.parts:
                    a = int(parte.start) + 1
                    b = int(parte.end)
                    if b > a:
                        exones.append((a, b))
        # Eliminar duplicados
        exones = list(set(exones))
        return seq, exones
    except Exception as e:
        return None, []

# ---- Combinaciones a evaluar ----
combos = [
    ("Voss",   voss,   "hamming",    "Voss+Hamming"),
    ("Voss",   voss,   "blackman",   "Voss+Blackman"),
    ("EIIP",   eiip,   "blackman",   "EIIP+Blackman"),
    ("EIIP",   eiip,   "hamming",    "EIIP+Hamming"),
    ("Paired", paired, "hamming",    "Paired+Hamming"),
    ("Voss",   voss,   "boxcar",     "Voss+Rect (baseline)"),
]

# ---- Correr benchmark ----
archivos = sorted(Path("datos/HMR195").glob("*.gb"))
print(f"Secuencias disponibles: {len(archivos)}\n")

# Acumular resultados por combinacion
resultados = {c[3]: [] for c in combos}
saltadas = 0

for i, ruta in enumerate(archivos, 1):
    seq, exones = leer_exones(ruta)
    if seq is None or not exones:
        saltadas += 1
        continue
    N = len(seq)
    if N < 351:       # secuencia mas corta que la ventana: saltar
        saltadas += 1
        continue

    for _, func, vent, nombre in combos:
        canales = func(seq)
        score   = stft_score(canales, ventana=vent)
        met     = evaluar(score, exones, N)
        if met:
            resultados[nombre].append(met)

    if i % 10 == 0:
        print(f"  Procesadas: {i}/{len(archivos)}")

print(f"\nSaltadas (sin exones o muy cortas): {saltadas}")
print(f"Secuencias validas procesadas: {len(archivos)-saltadas}\n")

# ---- Tabla de resultados ----
metricas = ["AUC","Sn","Sp","Acc","F1","MCC"]
print(f"{'Combinacion':<22} {'N':>4}  "
      + "  ".join(f"{m:>7}" for m in metricas))
print("-"*80)

stats = {}
for nombre, lista in resultados.items():
    if not lista:
        continue
    n = len(lista)
    fila = {}
    for m in metricas:
        vals = [r[m] for r in lista]
        fila[m] = {"mean": np.mean(vals), "std": np.std(vals)}
    stats[nombre] = fila
    print(f"{nombre:<22} {n:>4}  " +
          "  ".join(f"{fila[m]['mean']:>5.3f}±{fila[m]['std']:.3f}"
                    for m in metricas))

# ---- Figura: boxplot de AUC por combinacion ----
fig, ax = plt.subplots(figsize=(10, 5))
nombres = [c[3] for c in combos if c[3] in resultados and resultados[c[3]]]
datos   = [[r["AUC"] for r in resultados[n]] for n in nombres]
bp = ax.boxplot(datos, patch_artist=True, notch=False)
colors = ["#1D9E75","#1D9E75","#E09F3E","#E09F3E","#888780","#CBDAD7"]
for patch, color in zip(bp["boxes"], colors):
    patch.set_facecolor(color); patch.set_alpha(0.7)
ax.set_xticks(range(1, len(nombres)+1))
ax.set_xticklabels([n.replace(" ","\n") for n in nombres], fontsize=9)
ax.set_ylabel("AUC"); ax.set_ylim(0, 1.05)
ax.set_title(f"Distribucion de AUC sobre HMR195 (N={len(archivos)-saltadas} secuencias)")
ax.axhline(0.5, color="gray", linestyle="--", linewidth=0.8)
plt.tight_layout(); plt.show()