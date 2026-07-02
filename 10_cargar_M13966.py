# 10_cargar_M13966.py
# Parte D: descargar M13966.1 (Mouse apolipoprotein A-IV) y verificar exones

from Bio import Entrez, SeqIO
from pathlib import Path

Entrez.email = "TU_CORREO@ejemplo.com"   # <-- tu correo

ACCESSION = "M13966"
ruta_fasta = Path("datos") / "M13966_1.fasta"
ruta_gb    = Path("datos") / "M13966_1.gb"

# Descargar FASTA
if not ruta_fasta.exists():
    print("Descargando FASTA...")
    handle = Entrez.efetch(db="nucleotide", id=ACCESSION,
                           rettype="fasta", retmode="text")
    ruta_fasta.write_text(handle.read())
    handle.close()

# Descargar GenBank (para leer la anotacion)
if not ruta_gb.exists():
    print("Descargando anotacion GenBank...")
    handle = Entrez.efetch(db="nucleotide", id=ACCESSION,
                           rettype="gb", retmode="text")
    ruta_gb.write_text(handle.read())
    handle.close()

# Leer y mostrar
registro = SeqIO.read(ruta_fasta, "fasta")
seq = str(registro.seq).upper()
print(f"ID: {registro.id}")
print(f"Longitud: {len(seq)} bp")
print(f"Bases presentes: {sorted(set(seq))}")

# Leer anotacion
gb = SeqIO.read(ruta_gb, "genbank")
print("\nAnotaciones CDS:")
for feat in gb.features:
    if feat.type == "CDS":
        print(f"\nTipo: {feat.type}  (hebra: {feat.location.strand})")
        for parte in feat.location.parts:
            print(f"   {int(parte.start)+1} - {int(parte.end)}")