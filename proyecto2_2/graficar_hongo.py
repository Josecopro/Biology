import sys
import os

if len(sys.argv) < 2:
    print("Uso: python graficar.py <nombre_receptor>")
    print("Ej:  python graficar.py hongo")
    sys.exit(1)

nombre = sys.argv[1]
raw_file = f"scores_{nombre}_raw.txt"
stats_file = f"estadisticas_{nombre}.txt"
csv_file = f"scores_{nombre}.csv"
out_hist = f"histograma_{nombre}.png"
out_box = f"boxplot_{nombre}.png"

# Intentar importar matplotlib
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
except ImportError:
    print("matplotlib no está instalado. Instala con: pip install matplotlib")
    sys.exit(1)

# Cargar scores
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

if n == 0:
    print("No hay scores válidos")
    sys.exit(1)

print(f"Total scores: {n}")
print(f"Mejor: {scores.min():.3f} kcal/mol")
print(f"Peor:  {scores.max():.3f} kcal/mol")
print(f"Media: {scores.mean():.3f} kcal/mol")
print(f"Mediana: {np.median(scores):.3f} kcal/mol")
print(f"Std:   {scores.std():.3f} kcal/mol")

# --- Histograma ---
fig, ax = plt.subplots(figsize=(10, 6))
ax.hist(scores, bins=50, color='steelblue', edgecolor='white', alpha=0.8)
ax.axvline(scores.mean(), color='red', linestyle='--', linewidth=2, label=f'Media: {scores.mean():.2f}')
ax.axvline(np.median(scores), color='green', linestyle='--', linewidth=2, label=f'Mediana: {np.median(scores):.2f}')

# Mejores scores
mejores = sorted(scores)[:10]
for s in mejores:
    ax.axvline(s, color='orange', linestyle=':', linewidth=0.8, alpha=0.5)

ax.set_xlabel('Affinity (kcal/mol)', fontsize=12)
ax.set_ylabel('Frecuencia', fontsize=12)
ax.set_title(f'Distribución de Scores — {nombre.upper()}\n{n} ligandos', fontsize=14, fontweight='bold')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(out_hist, dpi=150)
print(f"Histograma guardado: {out_hist}")

# --- Top 10 mejores ---
fig2, ax2 = plt.subplots(figsize=(10, 6))
tops = sorted(zip(scores, range(n)))[:10]
top_vals = [t[0] for t in tops]
top_labels = [f'#{t[1]+1}"' for t in tops]

bars = ax2.barh(range(len(top_vals)), top_vals, color='coral', edgecolor='white')
ax2.set_yticks(range(len(top_vals)))
ax2.set_yticklabels(top_labels)
ax2.set_xlabel('Affinity (kcal/mol)', fontsize=12)
ax2.set_title(f'Top 10 Mejores Scores — {nombre.upper()}', fontsize=14, fontweight='bold')
ax2.invert_yaxis()
for i, (bar, val) in enumerate(zip(bars, top_vals)):
    ax2.text(val, bar.get_y() + bar.get_height()/2, f' {val:.3f}', va='center')
plt.tight_layout()
plt.savefig(out_box, dpi=150)
print(f"Top 10 guardado: {out_box}")

print("\nGráficos generados correctamente.")
print(f"  {out_hist}")
print(f"  {out_box}")
