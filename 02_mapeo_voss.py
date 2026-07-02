# 02_mapeo_voss.py
# Fase 1 - Paso 2: mapeo de Voss (ADN -> 4 señales binarias)

import numpy as np
from Bio import SeqIO
from pathlib import Path

def voss(secuencia):
    """Convierte ADN en 4 señales binarias (Voss).
    Devuelve un arreglo (4, N): fila 0=A, 1=C, 2=G, 3=T."""
    bases = "ACGT"
    N = len(secuencia)
    canales = np.zeros((4, N))            # 4 filas de ceros, una por base
    for i, base in enumerate(bases):
        # en la fila i, pon 1 donde la secuencia tenga esa base
        canales[i] = [1 if letra == base else 0 for letra in secuencia]
    return canales

# --- Probar el mapeo con nuestra secuencia ---
registro = SeqIO.read(Path("datos") / "F56F11_4.fasta", "fasta")
secuencia = str(registro.seq).upper()

canales = voss(secuencia)

print("Forma del arreglo:", canales.shape)   # esperado: (4, 8000)

print("\nSecuencia (primeras 10):", secuencia[:10])
print("Canal A:", canales[0, :10].astype(int))
print("Canal C:", canales[1, :10].astype(int))
print("Canal G:", canales[2, :10].astype(int))
print("Canal T:", canales[3, :10].astype(int))

# CHEQUEO DE VOSS: en cada posición los 4 canales deben sumar 1
suma = canales.sum(axis=0)
print("\n¿Todas las posiciones suman 1?", np.all(suma == 1))