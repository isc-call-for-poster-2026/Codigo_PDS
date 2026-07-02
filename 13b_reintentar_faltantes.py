# 13b_reintentar_faltantes.py
# Reintento de los 5 accessions faltantes con mas paciencia

import time
from pathlib import Path
from Bio import Entrez, SeqIO

Entrez.email = "TU_CORREO@ejemplo.com"

FALTANTES = ["M19067", "X04899", "X15102", "X53069", "X65842"]
out = Path("datos/HMR195")

for acc in FALTANTES:
    ruta = out / f"{acc}.gb"
    if ruta.exists():
        print(f"Ya existe: {acc}")
        continue
    try:
        print(f"Intentando {acc}...")
        handle = Entrez.efetch(
            db="nucleotide", id=acc, rettype="gb", retmode="text"
        )
        contenido = handle.read()
        handle.close()

        # Verificar que es un registro valido (no un mensaje de error)
        if "LOCUS" in contenido and len(contenido) > 200:
            ruta.write_text(contenido)
            print(f"  OK — guardado ({len(contenido)} bytes)")
        else:
            print(f"  WARN — respuesta inesperada: {contenido[:100]}")
        time.sleep(1.0)   # mas pausa para evitar bloqueo
    except Exception as e:
        print(f"  ERR — {e}")

# Verificacion final
descargados = list(out.glob("*.gb"))
print(f"\nTotal en disco: {len(descargados)}/195")