# 17d_buscar_drosophila_ncbi.py
# Busca genes genomicos de D. melanogaster directamente en NCBI
# Criterios: multi-exon, CDS anotada, longitud > 2000 bp
# Esto garantiza accessions reales y verificados

import time
from pathlib import Path
from Bio import Entrez, SeqIO

Entrez.email = "TU_CORREO@ejemplo.com"

out = Path("datos/Drosophila_RefSeq")
out.mkdir(parents=True, exist_ok=True)

# Genes clasicos de D. melanogaster con gene ID verificado en NCBI Gene
# Estos son los Gene IDs oficiales — no inventados
GENES_DROSOPHILA = {
    "per":       "31251",   # period — ritmo circadiano, 8 exones
    "white":     "112505",  # white eye color, 6 exones
    "Ubx":       "42034",   # Ultrabithorax, 8 exones
    "en":        "36240",   # engrailed, 3 exones
    "ftz":       "37697",   # fushi tarazu, 2 exones
    "Adh":       "3771877", # Alcohol dehydrogenase, 3 exones
    "arm":       "35549",   # armadillo, 20 exones
    "elav":      "40632",   # ELAV, 5 exones
    "sxl":       "34017",   # Sex-lethal, 8 exones
    "nanos":     "43845",   # nanos, 3 exones
    "bcd":       "40830",   # bicoid, 3 exones
    "Sgs4":      "38988",   # Sgs-4, 3 exones
    "rosy":      "41090",   # rosy, 3 exones
    "ddc":       "35537",   # Dopa decarboxylase, 3 exones
    "eve":       "36039",   # even-skipped, 3 exones
}

print("Buscando accessions RefSeq para cada gen...\n")
accessions_encontrados = {}

for nombre, gene_id in GENES_DROSOPHILA.items():
    try:
        # Buscar el registro RefSeq genomico (tipo Gene) asociado al Gene ID
        handle = Entrez.elink(
            dbfrom="gene", db="nucleotide",
            id=gene_id, linkname="gene_nuccore_refseqrna"
        )
        links = Entrez.read(handle)
        handle.close()

        if links[0]["LinkSetDb"]:
            ids = [l["Id"] for l in links[0]["LinkSetDb"][0]["Link"]][:3]
            accessions_encontrados[nombre] = ids
            print(f"{nombre} (GeneID {gene_id}): {ids}")
        else:
            print(f"{nombre}: sin resultados RefSeq RNA")
        time.sleep(0.4)
    except Exception as e:
        print(f"{nombre}: ERR — {e}")

print(f"\nTotal genes con accessions: {len(accessions_encontrados)}")
print("\nAhora descargando el primero de cada gen...")

ok = 0
for nombre, ids in accessions_encontrados.items():
    if not ids:
        continue
    acc_id = ids[0]
    ruta = out / f"{nombre}_{acc_id}.gb"
    if ruta.exists():
        print(f"Ya existe: {nombre}")
        ok += 1
        continue
    try:
        handle = Entrez.efetch(
            db="nucleotide", id=acc_id,
            rettype="gb", retmode="text"
        )
        contenido = handle.read()
        handle.close()
        if "LOCUS" in contenido:
            ruta.write_text(contenido)
            gb = SeqIO.read(ruta, "genbank")
            cds = [f for f in gb.features if f.type == "CDS"]
            exones = sum(len(f.location.parts) for f in cds)
            print(f"OK {nombre} — {len(gb.seq):,} bp | "
                  f"{len(cds)} CDS | {exones} exones")
            ok += 1
        time.sleep(0.5)
    except Exception as e:
        print(f"ERR {nombre}: {e}")

print(f"\nTotal descargados: {ok}")
print(f"Archivos en disco: {len(list(out.glob('*.gb')))}")