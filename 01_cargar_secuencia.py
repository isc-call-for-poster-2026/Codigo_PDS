# 01_cargar_secuencia.py
# Fase 1 - Paso 1: descargar F56F11.4 (C. elegans) desde NCBI
# y guardarla localmente para trabajar siempre con el mismo archivo.

from Bio import Entrez, SeqIO
from pathlib import Path

# NCBI pide un correo para identificar quién consulta (buena práctica, no lo valida).
Entrez.email = "walvierasoto@gmail.com"   # <-- pon aquí tu correo real

# Datos exactos del benchmark (sacados de tus papers de referencia):
ACCESSION = "AF099922"
INICIO = 7021     # inicio del tramo de 8000 bp
FIN    = 15020    # fin (15020 - 7021 + 1 = 8000 bp exactos)

# Carpeta para los datos
Path("datos").mkdir(exist_ok=True)
ruta_fasta = Path("datos") / "F56F11_4.fasta"

# 1) Descargar solo si aún no lo tenemos (no molestar a NCBI cada vez)
if not ruta_fasta.exists():
    print("Descargando desde NCBI...")
    handle = Entrez.efetch(
        db="nucleotide", id=ACCESSION, rettype="fasta", retmode="text",
        seq_start=INICIO, seq_stop=FIN,
    )
    ruta_fasta.write_text(handle.read())
    handle.close()
    print(f"Guardado en: {ruta_fasta}")
else:
    print(f"Ya existe: {ruta_fasta} (no se vuelve a descargar)")

# 2) Leer el archivo y confirmar que es la secuencia correcta
registro = SeqIO.read(ruta_fasta, "fasta")
secuencia = str(registro.seq).upper()

print("ID:", registro.id)
print("Longitud:", len(secuencia), "bp")
print("Primeras 60 bases:", secuencia[:60])
print("Bases presentes:", sorted(set(secuencia)))