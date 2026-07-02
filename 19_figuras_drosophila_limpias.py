# 19_figuras_drosophila_limpias.py
# Figuras limpias de Drosophila: una ventana por gen, sin superposicion de titulos

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from Bio import SeqIO
from scipy.signal import get_window

def voss(seq):
    c = np.zeros((4, len(seq)))
    for i, b in enumerate("ACGT"):
        c[i] = [1 if x == b else 0 for x in seq]
    return c

def stft_score(canales, L=351, ventana="hamming"):
    k, N = canales.shape
    bin_p3 = L // 3
    win = get_window(ventana, L)
    score = np.full(N, np.nan)
    for ini in range(N - L + 1):
        p = sum(np.abs(np.fft.fft(
            canales[c, ini:ini+L] * win))[bin_p3]**2 for c in range(k))
        score[ini + L//2] = p
    return score

def evaluar_auc(score, exones, N):
    verdad = np.zeros(N, dtype=int)
    for a, b in exones:
        verdad[max(0,a-1):min(N,b)] = 1
    if verdad.sum() == 0 or verdad.sum() == N: return None, None, None
    val = ~np.isnan(score)
    s, y = score[val], verdad[val]
    umbrales = np.linspace(s.min(), s.max(), 150)
    TPR, FPR = [], []
    for T in umbrales:
        pred = (s >= T).astype(int)
        TP=np.sum((pred==1)&(y==1)); FP=np.sum((pred==1)&(y==0))
        TN=np.sum((pred==0)&(y==0)); FN=np.sum((pred==0)&(y==1))
        TPR.append(TP/(TP+FN) if (TP+FN) else 0)
        FPR.append(FP/(FP+TN) if (FP+TN) else 0)
    TPR, FPR = np.array(TPR), np.array(FPR)
    o = np.argsort(FPR)
    AUC = float(np.sum(np.diff(FPR[o])*(TPR[o][:-1]+TPR[o][1:])/2))
    idx = np.argmax(TPR - FPR)
    T_opt = umbrales[idx]
    pred = (s >= T_opt).astype(int)
    TP=np.sum((pred==1)&(y==1)); FP=np.sum((pred==1)&(y==0))
    TN=np.sum((pred==0)&(y==0)); FN=np.sum((pred==0)&(y==1))
    Sn = TP/(TP+FN) if (TP+FN) else 0
    Sp = TN/(TN+FP) if (TN+FP) else 0
    return AUC, Sn, Sp

def leer(ruta):
    try:
        gb = SeqIO.read(ruta, "genbank")
        seq = str(gb.seq).upper()
        exones = []
        for feat in gb.features:
            if feat.type == "CDS":
                for p in feat.location.parts:
                    a, b = int(p.start)+1, int(p.end)
                    if b > a: exones.append((a,b))
        return seq, list(set(exones))
    except:
        return None, []

# ---- Cargar y calcular ----
archivos = sorted(Path("datos/Drosophila_Genomico").glob("*.gb"))
genes_datos = []

for ruta in archivos:
    seq, exones = leer(ruta)
    if not seq or not exones or len(seq) < 351: continue
    nombre = ruta.stem.split("_")[0]
    score = stft_score(voss(seq))
    auc, sn, sp = evaluar_auc(score, exones, len(seq))
    if auc is None: continue
    genes_datos.append({
        "nombre": nombre, "seq": seq, "exones": exones,
        "score": score, "AUC": auc, "Sn": sn, "Sp": sp
    })

# Ordenar por AUC descendente
genes_datos.sort(key=lambda x: x["AUC"], reverse=True)
print(f"Total genes: {len(genes_datos)}\n")

out = Path("datos/figuras_drosophila")
out.mkdir(exist_ok=True)

# ---- Una figura por gen (clara, sin superposicion) ----
for g in genes_datos:
    fig, ax = plt.subplots(figsize=(12, 3.5))

    ax.plot(g["score"], color="#1D9E75", linewidth=0.9, alpha=0.9,
            label="Voss+Hamming")

    for j, (a, b) in enumerate(sorted(g["exones"])):
        ax.axvspan(a, b, color="orange", alpha=0.3,
                   label="Exones reales" if j == 0 else None)

    ax.set_title(
        f"Gen: {g['nombre']}  |  {len(g['seq']):,} bp  |  "
        f"{len(g['exones'])} exones  |  "
        f"AUC={g['AUC']:.3f}   Sn={g['Sn']:.3f}   Sp={g['Sp']:.3f}",
        fontsize=11, pad=10
    )
    ax.set_xlabel("Posición en la secuencia (bp)", fontsize=10)
    ax.set_ylabel("Potencia período-3", fontsize=10)
    ax.legend(fontsize=9, loc="upper left")
    ax.grid(alpha=0.2)
    plt.tight_layout()

    # Guardar individualmente
    ruta_fig = out / f"{g['nombre']}_AUC{g['AUC']:.3f}.png"
    plt.savefig(ruta_fig, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Guardada: {ruta_fig.name}")

# ---- Figura resumen: panel 2x3 con los 6 mejores ----
top6 = genes_datos[:6]
fig, axes = plt.subplots(2, 3, figsize=(18, 8))
axes = axes.flatten()

for ax, g in zip(axes, top6):
    ax.plot(g["score"], color="#1D9E75", linewidth=0.8, alpha=0.9)
    for j, (a, b) in enumerate(sorted(g["exones"])):
        ax.axvspan(a, b, color="orange", alpha=0.3,
                   label="Exón real" if j == 0 else None)
    ax.set_title(
        f"{g['nombre']}  AUC={g['AUC']:.3f}  "
        f"Sn={g['Sn']:.3f}  Sp={g['Sp']:.3f}",
        fontsize=10, pad=8
    )
    ax.set_xlabel("Posición (bp)", fontsize=8)
    ax.set_ylabel("Potencia", fontsize=8)
    ax.tick_params(labelsize=8)
    ax.grid(alpha=0.2)

# Apagar los axes sobrantes si hay menos de 6
for ax in axes[len(top6):]:
    ax.axis("off")

plt.suptitle(
    "Top 6 genes — Detector STFT sobre D. melanogaster (Voss+Hamming, L=351)",
    fontsize=13, y=1.01
)
plt.tight_layout()
ruta_panel = out / "panel_top6_drosophila.png"
plt.savefig(ruta_panel, dpi=150, bbox_inches="tight")
plt.close()
print(f"\nPanel guardado: {ruta_panel}")
print(f"\nTodas las figuras en: {out}/")