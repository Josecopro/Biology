import sys
import os

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import pandas as pd
    import numpy as np
except ImportError:
    print("matplotlib no está instalado. Instala con: pip install matplotlib pandas")
    sys.exit(1)

hongo = pd.read_csv('scores_hongo.csv')
humana = pd.read_csv('scores_humana.csv')

humana_filt = humana[humana['score_kcal_mol'] < 0]

fig, ax = plt.subplots(figsize=(12, 6))

x_hongo = range(len(hongo))
x_humana = range(len(humana_filt))

ax.scatter(x_hongo, hongo['score_kcal_mol'],
           color='steelblue', alpha=0.6, s=30, label='Hongo', edgecolors='white', linewidth=0.3)
ax.scatter(x_humana, humana_filt['score_kcal_mol'],
           color='mediumseagreen', alpha=0.6, s=30, label='Humana', edgecolors='white', linewidth=0.3)

ax.axhline(hongo['score_kcal_mol'].mean(), color='steelblue', linestyle='--', linewidth=1.5,
           label=f'Media Hongo: {hongo["score_kcal_mol"].mean():.2f}')
ax.axhline(humana_filt['score_kcal_mol'].mean(), color='mediumseagreen', linestyle='--', linewidth=1.5,
           label=f'Media Humana: {humana_filt["score_kcal_mol"].mean():.2f}')

ax.set_xlabel('Ligando (índice)', fontsize=12)
ax.set_ylabel('Affinity (kcal/mol)', fontsize=12)
ax.set_title('Comparación de Scores de Docking: Hongo vs Humana', fontsize=14, fontweight='bold')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('scatter_comparativo.png', dpi=150)
print("Scatter guardado: scatter_comparativo.png")
