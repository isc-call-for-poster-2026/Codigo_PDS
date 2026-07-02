# 17b_descargar_drosophila_extra.py
# Genes adicionales de D. melanogaster con estructura exon-intron confirmada

import time
from pathlib import Path
from Bio import Entrez, SeqIO

Entrez.email = "TU_CORREO@ejemplo.com"

EXTRA = {
    "M_ddc":    "M17188",  # Dopa decarboxylase — 3 exones
    "M_Sxl":    "M21062",  # Sex-lethal — splicing alternativo, 8 exones
    "M_pros":   "M76430",  # Prospero — factor de transcripcion, 4 exones
    "M_elav":   "X52382",  # ELAV — RNA binding, 5 exones
    "M_nos":    "M73879",  # Nanos — morfogen posterior, 3 exones
}

out = Path("datos/Drosophila")
out.mkdir(parents=True, exist_ok=True)

for nombre, acc in EXTRA.items():
    ruta = out / f"{nombre}_{acc}.gb"
    if ruta.exists():
        print(f"Ya existe: {nombre}"); continue
    try:
        print(f"Descargando {nombre} ({acc})...")
        handle = Entrez.efetch(db="nucleotide", id=acc,
                               rettype="gb", retmode="text")
        contenido = handle.read()
        handle.close()
        if "LOCUS" in contenido and len(contenido) > 200:
            ruta.write_text(contenido)
            gb = SeqIO.read(ruta, "genbank")
            cds = [f for f in gb.features if f.type == "CDS"]
            exones = sum(len(f.location.parts) for f in cds)
            print(f"  OK — {len(gb.seq)} bp, {len(cds)} CDS, {exones} exones")
        time.sleep(0.5)
    except Exception as e:
        print(f"  ERR — {e}")

print(f"\nTotal en disco: {len(list(out.glob('*.gb')))} genes")