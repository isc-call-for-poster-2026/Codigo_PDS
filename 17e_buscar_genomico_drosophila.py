# 17e_buscar_genomico_drosophila.py
# Descarga regiones GENOMICAS de D. melanogaster desde los cromosomas RefSeq
# Incluye intrones -> estructura exon-intron real para el benchmark

import time, json
from pathlib import Path
from Bio import Entrez, SeqIO

Entrez.email = "TU_CORREO@ejemplo.com"

out = Path("datos/Drosophila_Genomico")
out.mkdir(parents=True, exist_ok=True)

# Gene IDs verificados de D. melanogaster en NCBI Gene
GENES = {
    "per":   "31251",
    "Ubx":   "42034",
    "en":    "36240",
    "ftz":   "37697",
    "Adh":   "3771877",
    "arm":   "35549",
    "elav":  "40632",
    "sxl":   "34017",
    "bcd":   "40830",
    "Sgs4":  "38988",
    "rosy":  "41090",
    "ddc":   "35537",
    "eve":   "36039",
}

print("Obteniendo coordenadas genomicas de cada gen...\n")

def obtener_region_genomica(gene_id):
    """Obtiene el accession del cromosoma y las coordenadas del gen."""
    handle = Entrez.esummary(db="gene", id=gene_id)
    summary = Entrez.read(handle)
    handle.close()

    doc = summary["DocumentSummarySet"]["DocumentSummary"][0]

    # Extraer informacion genomica
    genomic_info = doc.get("GenomicInfo", [])
    if not genomic_info:
        return None, None, None, None

    info = genomic_info[0]
    chr_acc  = info.get("ChrAccVer", "")   # accession del cromosoma
    start    = int(info.get("ChrStart", 0))
    stop     = int(info.get("ChrStop", 0))
    strand   = int(info.get("ExonCount", 0))

    return chr_acc, start, stop

ok, err = 0, 0
for nombre, gene_id in GENES.items():
    ruta = out / f"{nombre}_{gene_id}.gb"
    if ruta.exists():
        print(f"Ya existe: {nombre}")
        ok += 1
        continue
    try:
        chr_acc, start, stop = obtener_region_genomica(gene_id)
        if not chr_acc:
            print(f"  {nombre}: sin info genomica")
            err += 1
            continue

        # Agregar flancos de 500 bp a cada lado para contexto
        flanco = 500
        seq_start = max(1, min(start, stop) - flanco)
        seq_stop  = max(start, stop) + flanco

        print(f"Descargando {nombre} ({chr_acc}: "
              f"{seq_start:,}–{seq_stop:,})...")

        handle = Entrez.efetch(
            db="nucleotide",
            id=chr_acc,
            rettype="gb",
            retmode="text",
            seq_start=seq_start,
            seq_stop=seq_stop,
        )
        contenido = handle.read()
        handle.close()

        if "LOCUS" in contenido and len(contenido) > 500:
            ruta.write_text(contenido)
            gb = SeqIO.read(ruta, "genbank")
            cds = [f for f in gb.features if f.type == "CDS"]
            exones = sum(len(f.location.parts) for f in cds)
            print(f"  OK — {len(gb.seq):,} bp | "
                  f"{len(cds)} CDS | {exones} exones")
            ok += 1
        else:
            print(f"  WARN — respuesta inesperada")
            err += 1
        time.sleep(0.6)
    except Exception as e:
        print(f"  ERR {nombre}: {e}")
        err += 1

print(f"\nDescargados: {ok} | Errores: {err}")
print(f"Total en disco: {len(list(out.glob('*.gb')))}")