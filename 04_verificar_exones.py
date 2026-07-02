# 04_verificar_exones.py
# Leer las posiciones de los exones desde la anotacion de GenBank (AF099922)

from Bio import Entrez, SeqIO
from pathlib import Path

Entrez.email = "TU_CORREO@ejemplo.com"   # <-- tu correo

ACCESSION, INICIO, FIN = "AF099922", 7021, 15020
ruta_gb = Path("datos") / "F56F11_4.gb"

# Bajar el registro EN FORMATO GENBANK (trae las anotaciones, no solo la secuencia)
if not ruta_gb.exists():
    print("Descargando anotacion GenBank...")
    handle = Entrez.efetch(db="nucleotide", id=ACCESSION, rettype="gb",
                           retmode="text", seq_start=INICIO, seq_stop=FIN)
    ruta_gb.write_text(handle.read())
    handle.close()

registro = SeqIO.read(ruta_gb, "genbank")
print("Registro:", registro.id, "| longitud:", len(registro.seq), "bp\n")

print("Anotaciones (gene / mRNA / CDS / exon):")
for feature in registro.features:
    if feature.type in ("gene", "mRNA", "CDS", "exon"):
        print(f"\nTipo: {feature.type}  (hebra: {feature.location.strand})")
        for parte in feature.location.parts:
            inicio = int(parte.start) + 1   # +1: biopython cuenta desde 0
            fin = int(parte.end)
            print(f"   {inicio} - {fin}")