# 12_mejor_combinacion.py
# Parte D: figura y metricas de la mejor combinacion
# EIIP + Blackman sobre F56F11.4 y M13966.1

import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
from pathlib import Path
from scipy.signal import get_window

EIIP_V = {"A":0.1260,"C":0.1340,"G":0.0806,"T":0.1335}
def eiip(seq):
    return np.array([EIIP_V[x] for x in seq]).reshape(1,-1)

def stft_score(canales, L=351, ventana="blackman"):
    k, N = canales.shape
    bin_p3 = L // 3
    win = get_window(ventana, L)
    score = np.full(N, np.nan)
    for ini in range(N - L + 1):
        p = sum(np.abs(np.fft.fft(
            canales[c, ini:ini+L] * win))[bin_p3]**2 for c in range(k))
        score[ini + L//2] = p
    return score

def evaluar_umbral(score, exones, N):
    verdad = np.zeros(N, dtype=int)
    for a, b in exones: verdad[a-1:b] = 1
    val = ~np.isnan(score)
    s, y = score[val], verdad[val]
    umbrales = np.linspace(s.min(), s.max(), 300)
    mejor = max(umbrales, key=lambda T: (
        lambda pred: np.sum((pred==1)&(y==1))/(np.sum((pred==1)&(y==1))+np.sum((pred==0)&(y==1))+1e-9) +
                     np.sum((pred==0)&(y==0))/(np.sum((pred==0)&(y==0))+np.sum((pred==1)&(y==0))+1e-9) - 1
    )((s >= T).astype(int)))
    pred_full = np.where(~np.isnan(score), (score >= mejor).astype(float), np.nan)
    return mejor, pred_full

datasets = [
    ("F56F11.4", Path("datos")/"F56F11_4.fasta",
     [(928,1039),(2528,2857),(4114,4377),(5465,5644),(7255,7605)]),
    ("M13966.1", Path("datos")/"M13966_1.fasta",
     [(542,587),(848,974),(1644,2655)]),
]

fig, axes = plt.subplots(2, 1, figsize=(13, 8))
for ax, (nombre, ruta, exones) in zip(axes, datasets):
    seq = str(SeqIO.read(ruta,"fasta").seq).upper()
    N = len(seq)
    score = stft_score(eiip(seq))
    umbral, pred = evaluar_umbral(score, exones, N)

    ax.plot(score, color="steelblue", linewidth=0.8,
            label="Potencia período-3 (EIIP + Blackman)", alpha=0.9)
    ax.axhline(umbral, color="red", linewidth=1.0,
               linestyle="--", label=f"Umbral (Youden)")

    for j, (a, b) in enumerate(exones):
        ax.axvspan(a, b, color="orange", alpha=0.3,
                   label="Exones reales" if j==0 else None)

    ax.fill_between(np.arange(N),
                    np.where(pred==1, score, np.nan),
                    umbral, alpha=0.25, color="green",
                    label="Predicción positiva")
    ax.set_title(f"Mejor combinación: EIIP + Blackman — {nombre}")
    ax.set_xlabel("Posición en la secuencia (bp)")
    ax.set_ylabel("Potencia de período-3")
    ax.legend(fontsize=9)

plt.tight_layout()
plt.savefig("datos/figura_mejor_combinacion.png", dpi=150, bbox_inches="tight")
plt.show()
print("Figura guardada en datos/figura_mejor_combinacion.png")