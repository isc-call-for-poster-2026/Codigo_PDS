# 07_comparar_mapeos.py
# Fase 2: comparar mapeos Voss / EIIP / Paired en igualdad de condiciones

import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
from pathlib import Path

# ---- MAPEOS: cada uno devuelve un arreglo (k canales, N) ----
def voss(seq):
    canales = np.zeros((4, len(seq)))
    for i, b in enumerate("ACGT"):
        canales[i] = [1 if x == b else 0 for x in seq]
    return canales

EIIP = {"A":0.1260, "C":0.1340, "G":0.0806, "T":0.1335}
def eiip(seq):
    return np.array([EIIP[x] for x in seq]).reshape(1, -1)      # 1 canal

PAIRED = {"A":1, "G":1, "C":-1, "T":-1}   # purinas +1, pirimidinas -1
def paired(seq):
    return np.array([PAIRED[x] for x in seq], dtype=float).reshape(1, -1)  # 1 canal

# ---- STFT: suma |FFT|^2 en el bin L/3 sobre TODOS los canales del mapeo ----
def stft_score(canales, L=351):
    k, N = canales.shape
    bin_p3 = L // 3
    score = np.full(N, np.nan)
    for ini in range(N - L + 1):
        p = 0.0
        for c in range(k):
            esp = np.abs(np.fft.fft(canales[c, ini:ini+L]))**2
            p += esp[bin_p3]
        score[ini + L//2] = p
    return score

# ---- Metricas: ROC + AUC ----
def evaluar(score, exones, N):
    verdad = np.zeros(N, dtype=int)
    for a, b in exones: verdad[a-1:b] = 1
    val = ~np.isnan(score)
    s, y = score[val], verdad[val]
    umbrales = np.linspace(s.min(), s.max(), 200)
    TPR, FPR = [], []
    for T in umbrales:
        pred = (s >= T).astype(int)
        TP=np.sum((pred==1)&(y==1)); FP=np.sum((pred==1)&(y==0))
        TN=np.sum((pred==0)&(y==0)); FN=np.sum((pred==0)&(y==1))
        TPR.append(TP/(TP+FN) if (TP+FN) else 0)
        FPR.append(FP/(FP+TN) if (FP+TN) else 0)
    TPR, FPR = np.array(TPR), np.array(FPR)
    o = np.argsort(FPR); fpr, tpr = FPR[o], TPR[o]
    AUC = np.sum(np.diff(fpr) * (tpr[:-1] + tpr[1:]) / 2)   # trapecio manual
    return fpr, tpr, AUC

# ---- Correr la comparacion ----
registro = SeqIO.read(Path("datos")/"F56F11_4.fasta", "fasta")
seq = str(registro.seq).upper()
N = len(seq)
exones = [(928,1039),(2528,2857),(4114,4377),(5465,5644),(7255,7605)]
mapeos = {"Voss": voss, "EIIP": eiip, "Paired": paired}

plt.figure(figsize=(6,6))
print(f"{'Mapeo':<10}{'AUC':>8}")
print("-"*18)
for nombre, func in mapeos.items():
    fpr, tpr, auc = evaluar(stft_score(func(seq)), exones, N)
    print(f"{nombre:<10}{auc:>8.3f}")
    plt.plot(fpr, tpr, label=f"{nombre} (AUC={auc:.3f})")

plt.plot([0,1],[0,1],"--",color="gray",linewidth=0.8)
plt.title("Comparación de mapeos — F56F11.4")
plt.xlabel("1 − Especificidad (FPR)"); plt.ylabel("Sensibilidad (TPR)")
plt.legend(); plt.tight_layout(); plt.show()