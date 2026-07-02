# 08_comparar_ventaneos.py
# Fase 2 Parte B: comparar ventaneos Rect/Hamming/Hann/Blackman/BH
# Mapeo fijo: Voss

import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
from pathlib import Path
from scipy.signal import get_window

# ---- Mapeo Voss (fijo) ----
def voss(seq):
    canales = np.zeros((4, len(seq)))
    for i, b in enumerate("ACGT"):
        canales[i] = [1 if x == b else 0 for x in seq]
    return canales

# ---- STFT con ventaneo intercambiable ----
def stft_score(canales, L=351, ventana="boxcar"):
    k, N = canales.shape
    bin_p3 = L // 3
    win = get_window(ventana, L)          # scipy genera la ventana
    score = np.full(N, np.nan)
    for ini in range(N - L + 1):
        p = 0.0
        for c in range(k):
            segmento = canales[c, ini:ini+L] * win    # aplica la ventana
            esp = np.abs(np.fft.fft(segmento))**2
            p += esp[bin_p3]
        score[ini + L//2] = p
    return score

# ---- Métricas ROC + AUC ----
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
    AUC = np.sum(np.diff(fpr) * (tpr[:-1]+tpr[1:])/2)
    return fpr, tpr, AUC

# ---- Correr comparación ----
registro = SeqIO.read(Path("datos")/"F56F11_4.fasta", "fasta")
seq = str(registro.seq).upper()
N = len(seq)
exones = [(928,1039),(2528,2857),(4114,4377),(5465,5644),(7255,7605)]
canales = voss(seq)

# Nombre legible -> nombre scipy
ventaneos = {
    "Rectangular":      "boxcar",
    "Hamming":          "hamming",
    "Hann":             "hann",
    "Blackman":         "blackman",
    "Blackman-Harris":  "blackmanharris",
}

# Figura 1: curvas ROC
fig_roc, ax_roc = plt.subplots(figsize=(6,6))
ax_roc.plot([0,1],[0,1],"--",color="gray",linewidth=0.8)

# Figura 2: curvas STFT de cada ventaneo superpuestas
fig_stft, ax_stft = plt.subplots(figsize=(12,4))
for a, b in exones:
    ax_stft.axvspan(a, b, color="orange", alpha=0.25,
                    label="Exones reales" if a==928 else None)

print(f"{'Ventaneo':<20}{'AUC':>8}")
print("-"*28)
for nombre, scipy_name in ventaneos.items():
    score = stft_score(canales, L=351, ventana=scipy_name)
    fpr, tpr, auc = evaluar(score, exones, N)
    print(f"{nombre:<20}{auc:>8.3f}")
    ax_roc.plot(fpr, tpr, label=f"{nombre} (AUC={auc:.3f})")
    ax_stft.plot(np.arange(N), score,
                 linewidth=0.8, alpha=0.85, label=f"{nombre} (AUC={auc:.3f})")

ax_roc.set_title("Comparación de ventaneos — F56F11.4 (Voss)")
ax_roc.set_xlabel("1 − Especificidad (FPR)")
ax_roc.set_ylabel("Sensibilidad (TPR)")
ax_roc.legend(fontsize=9); fig_roc.tight_layout()

ax_stft.set_title("Curvas STFT por ventaneo — F56F11.4 (Voss)")
ax_stft.set_xlabel("Posición en la secuencia (bp)")
ax_stft.set_ylabel("Potencia de período-3")
ax_stft.legend(fontsize=9); fig_stft.tight_layout()

plt.show()
print("\nCierra las dos ventanas para terminar.")