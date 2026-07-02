# 11_benchmark_completo.py
# Parte D: tabla comparativa completa sobre F56F11.4 y M13966.1
# Todas las combinaciones: mapeo x ventaneo

import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
from pathlib import Path
from scipy.signal import get_window

# ---- Mapeos ----
def voss(seq):
    c = np.zeros((4, len(seq)))
    for i, b in enumerate("ACGT"):
        c[i] = [1 if x == b else 0 for x in seq]
    return c

EIIP_V = {"A":0.1260,"C":0.1340,"G":0.0806,"T":0.1335}
def eiip(seq):
    return np.array([EIIP_V[x] for x in seq]).reshape(1,-1)

PAIRED_V = {"A":1,"G":1,"C":-1,"T":-1}
def paired(seq):
    return np.array([PAIRED_V[x] for x in seq],dtype=float).reshape(1,-1)

# ---- STFT ----
def stft_score(canales, L=351, ventana="hamming"):
    k, N = canales.shape
    bin_p3 = L // 3
    win = get_window(ventana, L)
    score = np.full(N, np.nan)
    for ini in range(N - L + 1):
        p = sum(
            np.abs(np.fft.fft(canales[c, ini:ini+L] * win))[bin_p3]**2
            for c in range(k)
        )
        score[ini + L//2] = p
    return score

# ---- Métricas completas ----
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
    # Umbral Youden
    idx = np.argmax(TPR - FPR)
    T_opt = umbrales[idx]
    pred = (s >= T_opt).astype(int)
    TP=np.sum((pred==1)&(y==1)); FP=np.sum((pred==1)&(y==0))
    TN=np.sum((pred==0)&(y==0)); FN=np.sum((pred==0)&(y==1))
    Sn = TP/(TP+FN) if (TP+FN) else 0
    Sp = TN/(TN+FP) if (TN+FP) else 0
    Acc= (TP+TN)/(TP+TN+FP+FN)
    Prec= TP/(TP+FP) if (TP+FP) else 0
    F1 = 2*Prec*Sn/(Prec+Sn) if (Prec+Sn) else 0
    den = np.sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
    MCC= (TP*TN-FP*FN)/den if den else 0
    return {"AUC":AUC,"Sn":Sn,"Sp":Sp,"Acc":Acc,"F1":F1,"MCC":MCC,
            "fpr":fpr,"tpr":tpr}

# ---- Cargar secuencias ----
def cargar(ruta):
    r = SeqIO.read(ruta, "fasta")
    return str(r.seq).upper()

seq1 = cargar(Path("datos")/"F56F11_4.fasta")
seq2 = cargar(Path("datos")/"M13966_1.fasta")

datasets = {
    "F56F11.4": (seq1, [(928,1039),(2528,2857),(4114,4377),(5465,5644),(7255,7605)]),
    "M13966.1": (seq2, [(542,587),(848,974),(1644,2655)]),
}

mapeos = {"Voss":voss, "EIIP":eiip, "Paired":paired}
ventaneos = {
    "Rectangular":"boxcar",
    "Hamming":    "hamming",
    "Hann":       "hann",
    "Blackman":   "blackman",
    "BH":         "blackmanharris",
}

# ---- Tabla completa ----
print(f"\n{'Dataset':<12}{'Mapeo':<8}{'Ventaneo':<14}"
      f"{'AUC':>7}{'Sn':>7}{'Sp':>7}{'Acc':>7}{'F1':>7}{'MCC':>7}")
print("-"*62)

resultados = {}
for ds_name, (seq, exones) in datasets.items():
    N = len(seq)
    for m_name, m_func in mapeos.items():
        canales = m_func(seq)
        for v_name, v_scipy in ventaneos.items():
            score = stft_score(canales, ventana=v_scipy)
            met = evaluar(score, exones, N)
            key = (ds_name, m_name, v_name)
            resultados[key] = met
            print(f"{ds_name:<12}{m_name:<8}{v_name:<14}"
                  f"{met['AUC']:7.3f}{met['Sn']:7.3f}"
                  f"{met['Sp']:7.3f}{met['Acc']:7.3f}"
                  f"{met['F1']:7.3f}{met['MCC']:7.3f}")
    print()

# ---- ROC por dataset (mejor combinacion de cada mapeo con Hamming) ----
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
for ax, (ds_name, (seq, exones)) in zip(axes, datasets.items()):
    ax.plot([0,1],[0,1],"--",color="gray",linewidth=0.8)
    N = len(seq)
    for m_name, m_func in mapeos.items():
        met = resultados[(ds_name, m_name, "Hamming")]
        ax.plot(met["fpr"], met["tpr"],
                label=f"{m_name} (AUC={met['AUC']:.3f})")
    ax.set_title(f"ROC — {ds_name} (ventana Hamming)")
    ax.set_xlabel("1 − Especificidad (FPR)")
    ax.set_ylabel("Sensibilidad (TPR)")
    ax.legend(fontsize=9)
plt.tight_layout()
plt.show()