# 17_descargar_drosophila.py
# Fase 4: descargar genes de Drosophila melanogaster con exones anotados
# Genes clasicos con CDS verificada en GenBank/RefSeq

import time
from pathlib import Path
from Bio import Entrez, SeqIO

Entrez.email = "TU_CORREO@ejemplo.com"   # <-- tu correo

# Genes clasicos de D. melanogaster con CDS anotada en GenBank
# Seleccionados por tener multiples exones largos y anotacion verificada
GENES_DROSOPHILA = {
    "M_actin":     "X03791",   # Actin 5C — gen housekeeping clasico
    "M_hsp70":     "X02894",   # Heat shock protein 70
    "M_Adh":       "J01609",   # Alcohol dehydrogenase — gen modelo historico
    "M_per":       "M30114",   # Period — gen del ritmo circadiano
    "M_sgs4":      "X04024",   # Sgs-4 — gen de glandula salival
    "M_rosy":      "M55654",   # Rosy (xanthine dehydrogenase)
    "M_white":     "M12700",   # White eye color gene
    "M_ftz":       "X00848",   # Fushi tarazu — gen de desarrollo
    "M_Ubx":       "X05723",   # Ultrabithorax — gen homeótico
    "M_eve":       "X13872",   # Even-skipped — gen de desarrollo
    "M_arm":       "M74521",   # Armadillo (beta-catenin homolog)
    "M_bcd":       "X14190",   # Bicoid — morfogen anterior
    "M_engrailed": "X14798",   # Engrailed — gen de patron
    "M_Antp":      "X06492",   # Antennapedia — gen homeótico
    "M_rp49":      "X04288",   # Ribosomal protein 49 — control
}

out = Path("datos/Drosophila")
out.mkdir(parents=True, exist_ok=True)

ok, skip, err = 0, 0, 0
for nombre, acc in GENES_DROSOPHILA.items():
    ruta = out / f"{nombre}_{acc}.gb"
    if ruta.exists():
        skip += 1
        continue
    try:
        print(f"Descargando {nombre} ({acc})...")
        handle = Entrez.efetch(
            db="nucleotide", id=acc, rettype="gb", retmode="text"
        )
        contenido = handle.read()
        handle.close()
        if "LOCUS" in contenido and len(contenido) > 200:
            ruta.write_text(contenido)
            # Verificar que tiene CDS
            gb = SeqIO.read(ruta, "genbank")
            cds = [f for f in gb.features if f.type == "CDS"]
            exones = sum(len(f.location.parts) for f in cds)
            print(f"  OK — {len(gb.seq)} bp, {len(cds)} CDS, {exones} exones")
            ok += 1
        else:
            print(f"  WARN — respuesta inesperada")
        time.sleep(0.5)
    except Exception as e:
        print(f"  ERR — {e}")
        err += 1

print(f"\nDescargados: {ok} | Ya existian: {skip} | Errores: {err}")
print(f"Total: {len(list(out.glob('*.gb')))} genes")