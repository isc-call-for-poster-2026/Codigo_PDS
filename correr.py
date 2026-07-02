# pega esto en la terminal directamente (o crea un archivo temporal)
from pathlib import Path
from Bio import Entrez, SeqIO
import time

Entrez.email = "walvierasoto@gmail.com"

out = Path("datos/HMR195")
# Los que están en la lista pero no en disco = los que fallaron
ACCESSIONS = [
    "M64239","L26318","X04898","X04899","M10051","U01317","M22632","M26697",
    "M27902","M34423","M36532","M55994","X17620","X52625","Z22935","M13994",
    "M16937","M19067","M25630","M58526","M63838","U03688","X01630","X05409",
    "X13923","X14850","X53069","Z11979","M16364","M17886","M26981","M29585",
    "M64863","X00488","X02761","X03068","X04085","X05018","X06547","X07025",
    "X12671","X14474","X15949","X17042","X17311","X51522","X54942","X58024",
    "X65842","Z21507","M11313","M15518","M60721","M62952","X02995","X04898",
    "X07730","X12458","X14958","X15102","X16869","X51798","X54641","X57809",
    "X61901","X65923","X69699","X78706","Z24680",
]
faltantes = [a for a in set(ACCESSIONS) if not (out/f"{a}.gb").exists()]
print(f"Faltantes: {len(faltantes)}")
for a in sorted(faltantes):
    print(f"  {a}")