import sys
import os

if len(sys.argv) < 2:
    print("Uso: python graficar.py <nombre_receptor>")
    print("Ej:  python graficar.py humana")
    sys.exit(1)

nombre = sys.argv[1]
raw_file = f"scores_{nombre}_raw.txt"
csv_file = f"scores_{nombre}.csv"
out_hist = f"histograma_{nombre}.png"
out_top = f"top10_{nombre}.png"

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
except ImportError:
    print("matplotlib no está instalado. Instala con: pip install matplotlib")
    sys.exit(1)

if not os.path.exists(raw_file):
    print(f"No se encuentra {raw_file}")
    sys.exit(1)

scores = []
with open(raw_file) as f:
    for line in f:
        line = line.strip()
        if line:
            scores.append(float(line))

scores = np.array(scores)
n = len(scores)

# Filtrar outliers positivos (valores > 0 no son afinidades válidas)
scores_filt = scores[scores < 0]
n_filt = len(scores_filt)
n_out = n - n_filt

print(f"Total scores: {n}")
print(f"Outliers (>0): {n_out}")
print(f"Válidos: {n_filt}")
print(f"Mejor: {scores_filt.min():.3f} kcal/mol")
print(f"Peor:  {scores_filt.max():.3f} kcal/mol")
print(f"Media: {scores_filt.mean():.3f} kcal/mol")
print(f"Mediana: {np.median(scores_filt):.3f} kcal/mol")
print(f"Std:   {scores_filt.std():.3f} kcal/mol")

fig, ax = plt.subplots(figsize=(10, 6))
ax.hist(scores_filt, bins=50, color='mediumseagreen', edgecolor='white', alpha=0.8)
ax.axvline(scores_filt.mean(), color='red', linestyle='--', linewidth=2, label=f'Media: {scores_filt.mean():.2f}')
ax.axvline(np.median(scores_filt), color='purple', linestyle='--', linewidth=2, label=f'Mediana: {np.median(scores_filt):.2f}')

mejores = sorted(scores_filt)[:10]
for s in mejores:
    ax.axvline(s, color='orange', linestyle=':', linewidth=0.8, alpha=0.5)

ax.set_xlabel('Affinity (kcal/mol)', fontsize=12)
ax.set_ylabel('Frecuencia', fontsize=12)
ax.set_title(f'Distribución de Scores — {nombre.upper()}\n{n_filt} ligandos (excluyendo {n_out} outliers)', fontsize=14, fontweight='bold')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(out_hist, dpi=150)
print(f"Histograma guardado: {out_hist}")

fig2, ax2 = plt.subplots(figsize=(10, 6))
tops = sorted(zip(scores_filt, range(n_filt)))[:10]
top_vals = [t[0] for t in tops]
top_labels = [f'#{t[1]+1}' for t in tops]

bars = ax2.barh(range(len(top_vals)), top_vals, color='lightcoral', edgecolor='white')
ax2.set_yticks(range(len(top_vals)))
ax2.set_yticklabels(top_labels)
ax2.set_xlabel('Affinity (kcal/mol)', fontsize=12)
ax2.set_title(f'Top 10 Mejores Scores — {nombre.upper()}', fontsize=14, fontweight='bold')
ax2.invert_yaxis()
for i, (bar, val) in enumerate(zip(bars, top_vals)):
    ax2.text(val, bar.get_y() + bar.get_height()/2, f' {val:.3f}', va='center')
plt.tight_layout()
plt.savefig(out_top, dpi=150)
print(f"Top 10 guardado: {out_top}")

print("\nGráficos generados correctamente.")
print(f"  {out_hist}")
print(f"  {out_top}")
