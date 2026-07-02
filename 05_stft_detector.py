# 05_stft_detector.py
# Fase 4: detector por STFT - potencia de periodo-3 a lo largo de la secuencia

import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
from pathlib import Path

def voss(secuencia):
    bases = "ACGT"
    N = len(secuencia)
    canales = np.zeros((4, N))
    for i, base in enumerate(bases):
        canales[i] = [1 if letra == base else 0 for letra in secuencia]
    return canales

registro = SeqIO.read(Path("datos") / "F56F11_4.fasta", "fasta")
secuencia = str(registro.seq).upper()
canales = voss(secuencia)
N = len(secuencia)

L = 351                 # largo de ventana (multiplo de 3)
bin_p3 = L // 3         # el pico de periodo-3 cae en este bin DENTRO de la ventana

score = np.zeros(N)     # potencia de periodo-3 en cada posicion
for inicio in range(N - L + 1):
    p = 0.0
    for c in range(4):
        segmento = canales[c, inicio:inicio + L]
        espectro = np.abs(np.fft.fft(segmento))**2
        p += espectro[bin_p3]          # solo el bin L/3
    centro = inicio + L // 2           # asignar al centro de la ventana
    score[centro] = p

# Posiciones reales de los exones (verificadas desde GenBank)
exones = [(928, 1039), (2528, 2857), (4114, 4377), (5465, 5644), (7255, 7605)]

plt.figure(figsize=(12, 4))
plt.plot(score, color="steelblue", linewidth=0.8, label="Potencia período-3 (STFT)")
for j, (ini, fin) in enumerate(exones):
    plt.axvspan(ini, fin, color="orange", alpha=0.3,
                label="Exones reales" if j == 0 else None)
plt.title(f"Detector STFT (ventana L={L}) — F56F11.4")
plt.xlabel("Posición en la secuencia (bp)")
plt.ylabel("Potencia de período-3")
plt.legend()
plt.tight_layout()
plt.show()