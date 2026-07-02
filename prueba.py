# Prueba de fuego del entorno
import numpy as np
import scipy
import matplotlib
import matplotlib.pyplot as plt
import Bio  # biopython se importa como "Bio"

# 1) Confirmar versiones (si alguna falla aquí, esa librería no está instalada)
print("numpy:", np.__version__)
print("scipy:", scipy.__version__)
print("matplotlib:", matplotlib.__version__)
print("biopython:", Bio.__version__)

# 2) Mini-demo del corazón de tu proyecto:
#    una señal con periodo 3 produce un pico en N/3 en su espectro
N = 90
senal = np.array([1, 0, 0] * (N // 3))   # se repite cada 3 muestras
espectro = np.abs(np.fft.fft(senal))     # transformada de Fourier

plt.figure()
plt.stem(espectro)
plt.title("Pico en N/3 = 30  (periodicidad de periodo 3)")
plt.xlabel("Bin de frecuencia")
plt.ylabel("Magnitud")
plt.show()

print("Entorno 100% operativo.")