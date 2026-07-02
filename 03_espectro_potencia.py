# 03_espectro_potencia.py
# Fase 1 - Paso 3: espectro de potencia global (Voss + FFT)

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

# Espectro de potencia: PS[k] = suma sobre los 4 canales de |FFT|^2
PS = np.zeros(N)
for i in range(4):
    PS += np.abs(np.fft.fft(canales[i]))**2

mitad = N // 2
bin_p3 = N // 3
print("N =", N, "| bin de periodo-3 (N/3) =", bin_p3)
print("Potencia en N/3:", round(PS[bin_p3], 1))
print("Potencia promedio (sin DC):", round(PS[1:mitad].mean(), 1))

# Graficar la primera mitad, saltando el bin 0 (DC, domina la escala)
plt.figure(figsize=(11, 4))
plt.plot(range(1, mitad), PS[1:mitad], linewidth=0.7)
plt.axvline(bin_p3, color="red", linestyle="--", label=f"N/3 = {bin_p3}")
plt.title("Espectro de potencia global — F56F11.4 (Voss)")
plt.xlabel("Bin de frecuencia")
plt.ylabel("Potencia  Σ|FFT|²")
plt.legend()
plt.tight_layout()
plt.show()