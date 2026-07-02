# 06_metricas.py
# Cierre Fase 1: umbral + metricas del detector STFT

import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
from pathlib import Path

def voss(secuencia):
    bases = "ACGT"
    canales = np.zeros((4, len(secuencia)))
    for i, base in enumerate(bases):
        canales[i] = [1 if l == base else 0 for l in secuencia]
    return canales

# Cargar y calcular la curva STFT (como en el paso 4)
registro = SeqIO.read(Path("datos") / "F56F11_4.fasta", "fasta")
secuencia = str(registro.seq).upper()
canales = voss(secuencia)
N = len(secuencia)

L = 351
bin_p3 = L // 3
score = np.full(N, np.nan)               # nan en los bordes (sin ventana completa)
for inicio in range(N - L + 1):
    p = 0.0
    for c in range(4):
        espectro = np.abs(np.fft.fft(canales[c, inicio:inicio + L]))**2
        p += espectro[bin_p3]
    score[inicio + L // 2] = p

# Verdad de terreno: 1 dentro de exon, 0 fuera
exones = [(928, 1039), (2528, 2857), (4114, 4377), (5465, 5644), (7255, 7605)]
verdad = np.zeros(N, dtype=int)
for (ini, fin) in exones:
    verdad[ini-1:fin] = 1

# Evaluar solo donde hay score
valido = ~np.isnan(score)
s, y = score[valido], verdad[valido]

# Barrido de umbrales -> ROC + AUC
umbrales = np.linspace(s.min(), s.max(), 200)
TPR, FPR = [], []
for T in umbrales:
    pred = (s >= T).astype(int)
    TP = np.sum((pred==1)&(y==1)); FP = np.sum((pred==1)&(y==0))
    TN = np.sum((pred==0)&(y==0)); FN = np.sum((pred==0)&(y==1))
    TPR.append(TP/(TP+FN) if (TP+FN) else 0)
    FPR.append(FP/(FP+TN) if (FP+TN) else 0)
TPR, FPR = np.array(TPR), np.array(FPR)
orden = np.argsort(FPR)
AUC = np.trapezoid(TPR[orden], FPR[orden])

# Umbral que maximiza Youden (Sn+Sp-1)
mejor = np.argmax(TPR - FPR)
T = umbrales[mejor]
pred = (s >= T).astype(int)
TP = np.sum((pred==1)&(y==1)); FP = np.sum((pred==1)&(y==0))
TN = np.sum((pred==0)&(y==0)); FN = np.sum((pred==0)&(y==1))

Sn = TP/(TP+FN); Sp = TN/(TN+FP); Acc = (TP+TN)/(TP+TN+FP+FN)
Prec = TP/(TP+FP) if (TP+FP) else 0
F1 = 2*Prec*Sn/(Prec+Sn) if (Prec+Sn) else 0
den = np.sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
MCC = (TP*TN - FP*FN)/den if den else 0

print(f"Umbral (Youden): {T:.1f}   TP={TP} FP={FP} TN={TN} FN={FN}\n")
print(f"Sensibilidad (Sn): {Sn:.3f}")
print(f"Especificidad (Sp): {Sp:.3f}")
print(f"Exactitud (Acc):   {Acc:.3f}")
print(f"Precision:         {Prec:.3f}")
print(f"F1:                {F1:.3f}")
print(f"MCC:               {MCC:.3f}")
print(f"AUC:               {AUC:.3f}")

plt.figure(figsize=(5,5))
plt.plot(FPR[orden], TPR[orden], color="steelblue", label=f"AUC = {AUC:.3f}")
plt.plot([0,1],[0,1],"--",color="gray",linewidth=0.8)
plt.scatter(FPR[mejor], TPR[mejor], color="red", zorder=5, label="Umbral elegido")
plt.title("Curva ROC — detector STFT F56F11.4")
plt.xlabel("1 − Especificidad (FPR)"); plt.ylabel("Sensibilidad (TPR)")
plt.legend(); plt.tight_layout(); plt.show()