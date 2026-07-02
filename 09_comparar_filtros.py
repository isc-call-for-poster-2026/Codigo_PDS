# 09_comparar_filtros.py
# Fase 2 Parte C: comparar filtros eliptico / anti-notch
# Mapeo fijo: Voss | Ventana fija: Hamming (ganadora Parte B)

import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
from pathlib import Path
from scipy.signal import get_window, ellip, sosfilt, iirnotch, sosfiltfilt

# ---- Mapeo Voss ----
def voss(seq):
    canales = np.zeros((4, len(seq)))
    for i, b in enumerate("ACGT"):
        canales[i] = [1 if x == b else 0 for x in seq]
    return canales

# ---- Filtros (aplicados canal por canal antes de la STFT) ----
def aplicar_elliptico(canales):
    # Parametros exactos de Benarjee & Kumar 2025 (Tabla 3)
    sos = ellip(N=3, rp=0.4, rs=20,
                Wn=[0.664, 0.672], btype='bandpass', output='sos')
    resultado = np.zeros_like(canales)
    for i in range(canales.shape[0]):
        resultado[i] = sosfiltfilt(sos, canales[i])
    return resultado

def aplicar_anti_notch(canales):
    # Filtro anti-notch (resonador) centrado en la frecuencia de periodo-3
    # w0 = 2/3 en frecuencia normalizada (periodo 3 = fs/3, normalizado = 2/3*pi -> 2/3)
    w0 = 2/3   # frecuencia normalizada 0..1 donde 1 = pi rad/muestra
    Q = 35     # factor de calidad: mas alto = mas estrecho (valor tipico en literatura GSP)
    b, a = iirnotch(w0, Q)
    # Anti-notch = señal original - notch (elimina todo EXCEPTO el periodo-3)
    sos_notch = np.array([[b[0], b[1], b[2], 1.0, a[1], a[2]]])
    resultado = np.zeros_like(canales)
    for i in range(canales.shape[0]):
        notch_out = sosfiltfilt(sos_notch, canales[i])
        resultado[i] = canales[i] - notch_out   # anti-notch = original - notch
    return resultado

def sin_filtro(canales):
    return canales   # linea base: sin filtro

# ---- STFT con ventana Hamming (ganadora Parte B) ----
def stft_score(canales, L=351, ventana="hamming"):
    k, N = canales.shape
    bin_p3 = L // 3
    win = get_window(ventana, L)
    score = np.full(N, np.nan)
    for ini in range(N - L + 1):
        p = 0.0
        for c in range(k):
            seg = canales[c, ini:ini+L] * win
            esp = np.abs(np.fft.fft(seg))**2
            p += esp[bin_p3]
        score[ini + L//2] = p
    return score

# ---- Metricas ROC + AUC ----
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
    AUC = np.sum(np.diff(fpr)*(tpr[:-1]+tpr[1:])/2)
    return fpr, tpr, AUC

# ---- Correr comparacion ----
registro = SeqIO.read(Path("datos")/"F56F11_4.fasta", "fasta")
seq = str(registro.seq).upper()
N = len(seq)
exones = [(928,1039),(2528,2857),(4114,4377),(5465,5644),(7255,7605)]
canales_base = voss(seq)

filtros = {
    "Sin filtro (linea base)": sin_filtro,
    "Eliptico (Cauer)":        aplicar_elliptico,
    "Anti-notch":              aplicar_anti_notch,
}

fig_roc, ax_roc = plt.subplots(figsize=(6,6))
ax_roc.plot([0,1],[0,1],"--",color="gray",linewidth=0.8)

fig_stft, ax_stft = plt.subplots(figsize=(12,4))
for a, b in exones:
    ax_stft.axvspan(a, b, color="orange", alpha=0.25,
                    label="Exones reales" if a==928 else None)

print(f"{'Filtro':<28}{'AUC':>8}")
print("-"*36)
for nombre, func in filtros.items():
    canales_f = func(canales_base)
    score = stft_score(canales_f)
    fpr, tpr, auc = evaluar(score, exones, N)
    print(f"{nombre:<28}{auc:>8.3f}")
    ax_roc.plot(fpr, tpr, label=f"{nombre} ({auc:.3f})")
    ax_stft.plot(np.arange(N), score, linewidth=0.8, alpha=0.85,
                 label=f"{nombre} ({auc:.3f})")

ax_roc.set_title("Comparación de filtros — F56F11.4 (Voss + Hamming)")
ax_roc.set_xlabel("1 − Especificidad (FPR)")
ax_roc.set_ylabel("Sensibilidad (TPR)")
ax_roc.legend(fontsize=9); fig_roc.tight_layout()

ax_stft.set_title("Curvas STFT por filtro — F56F11.4 (Voss + Hamming)")
ax_stft.set_xlabel("Posición en la secuencia (bp)")
ax_stft.set_ylabel("Potencia de período-3")
ax_stft.legend(fontsize=9); fig_stft.tight_layout()
plt.show()