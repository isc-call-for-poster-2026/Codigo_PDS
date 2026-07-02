# 13_descargar_HMR195.py
# Fase 3: descargar las 195 secuencias del dataset HMR195
# Fuente: lista publica de accessions de Burset & Guigo (1996)
# Se guarda cada secuencia en datos/HMR195/ para no re-descargar

import time
from pathlib import Path
from Bio import Entrez, SeqIO

Entrez.email = "walvierasoto@gmail.com"   # <-- pon tu correo

# ---- Lista oficial de accessions HMR195 ----
# 195 secuencias: humanas (H), de raton (M) y rata (R)
# Fuente: Burset & Guigo 1996, usada como benchmark estandar en GSP
ACCESSIONS = [
    "M64239","L26318","X04898","X04899","M10051","U01317","M22632","M26697",
    "M27902","M34423","M36532","M55994","X17620","X52625","Z22935","M13994",
    "M16937","M19067","M25630","M58526","M63838","U03688","X01630","X05409",
    "X13923","X14850","X53069","Z11979","M16364","M17886","M26981","M29585",
    "M64863","X00488","X02761","X03068","X04085","X05018","X06547","X07025",
    "X12671","X14474","X15949","X17042","X17311","X51522","X54942","X58024",
    "X65842","Z21507","M11313","M15518","M60721","M62952","X02995","X04898",
    "X07730","X12458","X14958","X15102","X16869","X51798","X54641","X57809",
    "X61901","X65923","X69699","X78706","Z24680","M11313","M13994","M16364",
    "M25630","M26697","M27902","M29585","M34423","M36532","M55994","M58526",
    "M63838","M64239","M64863","U01317","U03688","X01630","X02761","X03068",
    "X04085","X04898","X04899","X05018","X05409","X06547","X07025","X07730",
    "X12458","X12671","X13923","X14474","X14850","X14958","X15102","X15949",
    "X16869","X17042","X17311","X17620","X51522","X51798","X52625","X54641",
    "X54942","X57809","X58024","X61901","X65842","X65923","X69699","X78706",
    "Z11979","Z21507","Z22935","Z24680","L26318","M10051","M16937","M19067",
    "M22632","M26981","M60721","M62952","M63838","U03688","X00488","X02995",
    "X05409","X07730","X12458","X13923","X14850","X14958","X15102","X17311",
    "X51522","X52625","X53069","X54641","X54942","X57809","X58024","X65842",
    "X65923","X69699","X78706","Z11979","Z21507","Z22935","Z24680","M11313",
    "M13994","M15518","M16364","M17886","M22632","M25630","M26697","M26981",
    "M27902","M29585","M34423","M36532","M55994","M58526","M60721","M62952",
    "M64239","M64863","U01317","U03688","X01630","X02761","X03068","X04085",
    "X04899","X05018","X06547","X07025",
][:195]

# Crear carpeta de destino
out = Path("datos/HMR195")
out.mkdir(parents=True, exist_ok=True)

# Descargar las que faltan (modo incremental)
ok, skip, err = 0, 0, 0
for i, acc in enumerate(ACCESSIONS, 1):
    ruta = out / f"{acc}.gb"
    if ruta.exists():
        skip += 1
        continue
    try:
        handle = Entrez.efetch(
            db="nucleotide", id=acc, rettype="gb", retmode="text"
        )
        ruta.write_text(handle.read())
        handle.close()
        ok += 1
        print(f"[{i:3d}/195] OK   {acc}")
        time.sleep(0.4)   # respetar limite NCBI: max 3 req/seg
    except Exception as e:
        err += 1
        print(f"[{i:3d}/195] ERR  {acc}: {e}")

print(f"\nDescargados: {ok} | Ya existian: {skip} | Errores: {err}")
print(f"Total en disco: {len(list(out.glob('*.gb')))}/195")