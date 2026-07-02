# 18_benchmark_drosophila.py
# Fase 4: benchmark sobre D. melanogaster (secuencias genomicas RefSeq)
# Demuestra generalizacion del pipeline a un organismo no vertebrado

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from Bio import SeqIO
from scipy.signal import get_window

# ---- Mapeos ----
def voss(seq):
    c = np.zeros((4, len(seq)))
    for i, b in enumerate("ACGT"):
        c[i] = [1 if x == b else 0 for x in seq]
    return c

EIIP_V = {"A":0.1260,"C":0.1340,"G":0.0806,"T":0.1335}
def eiip(seq):
    return np.array([EIIP_V.get(x,0.0) for x in seq]).reshape(1,-1)

PAIRED_V = {"A":1,"G":1,"C":-1,"T":-1}
def paired(seq):
    return np.array([PAIRED_V.get(x,0.0) for x in seq],dtype=float).reshape(1,-1)

# ---- STFT ----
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

# ---- Metricas ----
def evaluar(score, exones, N):
    if not exones: return None
    verdad = np.zeros(N, dtype=int)
    for a, b in exones:
        verdad[max(0,a-1):min(N,b)] = 1
    if verdad.sum() == 0 or verdad.sum() == N: return None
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
    o = np.argsort(FPR); fpr, tpr = FPR[o], TPR[o]
    AUC = float(np.sum(np.diff(fpr)*(tpr[:-1]+tpr[1:])/2))
    idx = np.argmax(TPR - FPR)
    T_opt = umbrales[idx]
    pred = (s >= T_opt).astype(int)
    TP=np.sum((pred==1)&(y==1)); FP=np.sum((pred==1)&(y==0))
    TN=np.sum((pred==0)&(y==0)); FN=np.sum((pred==0)&(y==1))
    Sn = TP/(TP+FN) if (TP+FN) else 0
    Sp = TN/(TN+FP) if (TN+FP) else 0
    Acc= (TP+TN)/(TP+TN+FP+FN)
    Pre= TP/(TP+FP) if (TP+FP) else 0
    F1 = 2*Pre*Sn/(Pre+Sn) if (Pre+Sn) else 0
    den= np.sqrt((TP+FP)*(TP+FN)*(TN+FP)*(TN+FN))
    MCC= (TP*TN-FP*FN)/den if den else 0
    return {"AUC":AUC,"Sn":Sn,"Sp":Sp,"Acc":Acc,"F1":F1,"MCC":MCC,
            "fpr":fpr,"tpr":tpr}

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

# ---- Combinaciones ganadoras ----
combos = [
    ("Voss+Hamming",  voss,   "hamming"),
    ("Voss+Blackman", voss,   "blackman"),
    ("EIIP+Blackman", eiip,   "blackman"),
    ("Paired+Hamming",paired, "hamming"),
]

# ---- Correr benchmark ----
archivos = sorted(Path("datos/Drosophila_Genomico").glob("*.gb"))
print(f"Genes disponibles: {len(archivos)}\n")

resultados = []
saltadas = []

for ruta in archivos:
    seq, exones = leer(ruta)
    if not seq or not exones:
        saltadas.append(ruta.stem + " (sin CDS)")
        continue
    if len(seq) < 351:
        saltadas.append(ruta.stem + " (seq < L)")
        continue
    verdad_test = np.zeros(len(seq), dtype=int)
    for a,b in exones:
        verdad_test[max(0,a-1):min(len(seq),b)] = 1
    if verdad_test.sum() == 0 or verdad_test.sum() == len(seq):
        saltadas.append(ruta.stem + " (sin contraste)")
        continue

    fila = {"gen": ruta.stem.split("_")[0],
             "N": len(seq), "n_exones": len(exones)}
    for nombre, func, vent in combos:
        met = evaluar(stft_score(func(seq), ventana=vent), exones, len(seq))
        fila[nombre] = met
    resultados.append(fila)
    best = fila["Voss+Hamming"]
    print(f"OK {fila['gen']:<8} {len(seq):>7,} bp | "
          f"{len(exones):>3} exones | "
          f"AUC={best['AUC']:.3f} Sn={best['Sn']:.3f} Sp={best['Sp']:.3f}")

print(f"\nSaltadas: {saltadas if saltadas else 'ninguna'}")

# ---- Tabla comparativa ----
print(f"\n{'Gen':<10} {'bp':>7} {'Exones':>7}  " +
      "  ".join(f"{'AUC_'+c[0][:8]:>14}" for c in combos))
print("-"*80)
for f in resultados:
    aucs = [f"{f[c[0]]['AUC']:.3f}" if f[c[0]] else "  ---" for c in combos]
    print(f"{f['gen']:<10} {f['N']:>7,} {f['n_exones']:>7}  " +
          "  ".join(f"{a:>14}" for a in aucs))

# ---- Resumen estadistico ----
print(f"\n{'Combinacion':<20}  {'N':>4}  {'AUC med':>8}  "
      f"{'AUC mean':>9}  {'Sn mean':>8}  {'Sp mean':>8}  {'F1 mean':>8}")
print("-"*75)
for nombre, func, vent in combos:
    vals = [f[nombre] for f in resultados if f[nombre]]
    if not vals: continue
    aucs_list = [v["AUC"] for v in vals]
    print(f"{nombre:<20}  {len(vals):>4}  "
          f"{np.median(aucs_list):>8.3f}  "
          f"{np.mean(aucs_list):>9.3f}  "
          f"{np.mean([v['Sn'] for v in vals]):>8.3f}  "
          f"{np.mean([v['Sp'] for v in vals]):>8.3f}  "
          f"{np.mean([v['F1'] for v in vals]):>8.3f}")

# ---- Figura: STFT de los 4 mejores genes ----
buenos = sorted(
    [f for f in resultados if f["Voss+Hamming"]],
    key=lambda x: x["Voss+Hamming"]["AUC"], reverse=True
)[:4]

fig, axes = plt.subplots(len(buenos), 1,
                          figsize=(13, 3.5*len(buenos)))
if len(buenos) == 1: axes = [axes]

for ax, f in zip(axes, buenos):
    ruta = next(Path("datos/Drosophila_Genomico").glob(f"{f['gen']}_*.gb"))
    seq, exones = leer(ruta)
    score = stft_score(voss(seq), ventana="hamming")
    N = len(seq)
    ax.plot(score, color="#1D9E75", linewidth=0.9, alpha=0.9,
            label="Voss+Hamming")
    for j,(a,b) in enumerate(sorted(exones)):
        ax.axvspan(a, b, color="orange", alpha=0.3,
                   label="Exones reales" if j==0 else None)
    met = f["Voss+Hamming"]
    ax.set_title(
        f"{f['gen']} — {f['N']:,} bp, {f['n_exones']} exones | "
        f"AUC={met['AUC']:.3f}  Sn={met['Sn']:.3f}  Sp={met['Sp']:.3f}",
        fontsize=10)
    ax.set_xlabel("Posición (bp)")
    ax.set_ylabel("Potencia período-3")
    ax.legend(fontsize=8); ax.grid(alpha=0.2)

plt.suptitle(
    "Fase 4 — Detector STFT sobre D. melanogaster (secuencias genómicas RefSeq)",
    fontsize=12, y=1.01)
plt.tight_layout()
plt.savefig("datos/figura_drosophila_genomico.png",
            dpi=150, bbox_inches="tight")
plt.show()
print("\nFigura guardada en datos/figura_drosophila_genomico.png")