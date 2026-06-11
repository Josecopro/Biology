import sys

try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import pandas as pd
    import numpy as np
except ImportError:
    print("matplotlib/pandas no instalados. pip install matplotlib pandas")
    sys.exit(1)

hongo = pd.read_csv('scores_hongo.csv')
humana = pd.read_csv('scores_humana.csv')

merged = pd.merge(hongo, humana, on='ligando', suffixes=('_hongo', '_humana'))

hum_filt = merged[merged['score_kcal_mol_humana'] < 0].copy()
print(f"Ligandos en común: {len(merged)}")
print(f"Válidos (humana < 0): {len(hum_filt)}")

hum_filt['selectividad'] = hum_filt['score_kcal_mol_humana'] - hum_filt['score_kcal_mol_hongo']
hum_filt['clasificacion'] = 'Intermedio'
hum_filt.loc[(hum_filt['score_kcal_mol_hongo'] <= -7.0) & (hum_filt['score_kcal_mol_humana'] >= -6.0), 'clasificacion'] = 'SELECTIVO'
hum_filt.loc[(hum_filt['score_kcal_mol_hongo'] <= -7.0) & (hum_filt['score_kcal_mol_humana'] < -6.0), 'clasificacion'] = 'Fuerte en ambos'
hum_filt.loc[(hum_filt['score_kcal_mol_hongo'] > -7.0) & (hum_filt['score_kcal_mol_humana'] >= -6.0), 'clasificacion'] = 'Débil en ambos'

colores = {'SELECTIVO': '#e74c3c', 'Fuerte en ambos': '#3498db', 'Débil en ambos': '#95a5a6', 'Intermedio': '#f39c12'}

# ---- FIG 1: Scatter hongo vs humana con cuadrantes ----
fig1, ax1 = plt.subplots(figsize=(9, 8))

for cat in ['SELECTIVO', 'Fuerte en ambos', 'Débil en ambos', 'Intermedio']:
    subset = hum_filt[hum_filt['clasificacion'] == cat]
    ax1.scatter(subset['score_kcal_mol_hongo'], subset['score_kcal_mol_humana'],
                c=colores[cat], label=cat, alpha=0.7, s=40, edgecolors='white', linewidth=0.4)

ax1.axhline(-6.0, color='gray', linestyle='--', linewidth=1, alpha=0.6)
ax1.axvline(-7.0, color='gray', linestyle='--', linewidth=1, alpha=0.6)

ax1.text(-11, -5.0, 'SELECTIVO\n(bueno en hongo,\nmalo en humana)', fontsize=9, fontstyle='italic', color='#e74c3c', ha='left')
ax1.text(-11, -11, 'Fuerte en ambos', fontsize=9, fontstyle='italic', color='#3498db', ha='left')
ax1.text(-3, -5.0, 'Débil en ambos', fontsize=9, fontstyle='italic', color='#95a5a6', ha='left')
ax1.text(-3, -11, 'Malos candidatos\n(fuerte en humana,\ndébil en hongo)', fontsize=9, fontstyle='italic', color='gray', ha='left')

ax1.set_xlabel('Affinity — Hongo (kcal/mol)', fontsize=12)
ax1.set_ylabel('Affinity — Humana (kcal/mol)', fontsize=12)
ax1.set_title('Selectividad: Hongo vs Humana\n(cuadrante rojo = ideal)', fontsize=14, fontweight='bold')
ax1.legend(loc='upper left')
ax1.grid(True, alpha=0.25)
ax1.invert_xaxis()
ax1.invert_yaxis()
plt.tight_layout()
plt.savefig('selectividad_scatter.png', dpi=150)
print("Guardado: selectividad_scatter.png")

# ---- FIG 2: Top selectivos ----
top_selectivos = hum_filt.sort_values('selectividad', ascending=False).head(15)

fig2, ax2 = plt.subplots(figsize=(10, 6))
x = np.arange(len(top_selectivos))
w = 0.35
ax2.bar(x - w/2, top_selectivos['score_kcal_mol_hongo'].values, w, label='Hongo', color='steelblue', edgecolor='white')
ax2.bar(x + w/2, top_selectivos['score_kcal_mol_humana'].values, w, label='Humana', color='mediumseagreen', edgecolor='white')

ax2.set_xticks(x)
ax2.set_xticklabels(top_selectivos['ligando'].values, rotation=45, ha='right', fontsize=8)
ax2.set_ylabel('Affinity (kcal/mol)', fontsize=12)
ax2.set_title('Top 15 Ligandos Más Selectivos\n(buena afinidad hongo, baja afinidad humana)', fontsize=13, fontweight='bold')
ax2.legend()
ax2.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('top_selectivos.png', dpi=150)
print("Guardado: top_selectivos.png")

# ---- FIG 3: Selectividad score ----
fig3, ax3 = plt.subplots(figsize=(10, 5))
top_sel_sorted = top_selectivos.sort_values('selectividad')
bars = ax3.barh(range(len(top_sel_sorted)), top_sel_sorted['selectividad'].values,
                color='coral', edgecolor='white')
ax3.set_yticks(range(len(top_sel_sorted)))
ax3.set_yticklabels(top_sel_sorted['ligando'].values, fontsize=8)
ax3.set_xlabel('Selectividad (humana - hongo) kcal/mol\n(más positivo = más selectivo a hongo)', fontsize=11)
ax3.set_title('Score de Selectividad', fontsize=13, fontweight='bold')
ax3.axvline(0, color='gray', linestyle='-', linewidth=0.5)
ax3.grid(True, alpha=0.3)
for bar, val in zip(bars, top_sel_sorted['selectividad'].values):
    ax3.text(val + 0.1, bar.get_y() + bar.get_height()/2, f'{val:.2f}', va='center', fontsize=8)
plt.tight_layout()
plt.savefig('selectividad_score.png', dpi=150)
print("Guardado: selectividad_score.png")

# ---- FIG 4: Distribución comparativa lado a lado ----
fig4, ax4 = plt.subplots(figsize=(8, 6))
hongo_vals = hum_filt['score_kcal_mol_hongo']
humana_vals = hum_filt['score_kcal_mol_humana']
ax4.hist(hongo_vals, bins=40, alpha=0.6, color='steelblue', label=f'Hongo (media={hongo_vals.mean():.2f})', edgecolor='white')
ax4.hist(humana_vals, bins=40, alpha=0.6, color='mediumseagreen', label=f'Humana (media={humana_vals.mean():.2f})', edgecolor='white')
ax4.set_xlabel('Affinity (kcal/mol)', fontsize=12)
ax4.set_ylabel('Frecuencia', fontsize=12)
ax4.set_title('Distribución Comparativa de Afinidades\n(mismos ligandos)', fontsize=13, fontweight='bold')
ax4.legend()
ax4.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('distribucion_comparativa.png', dpi=150)
print("Guardado: distribucion_comparativa.png")

# ---- Reporte ----
n_selectivos = len(hum_filt[hum_filt['clasificacion'] == 'SELECTIVO'])
print(f"\n=== RESUMEN ===")
print(f"Ligandos evaluados: {len(hum_filt)}")
print(f"Selectivos (hongo<=-7.0 y humana>=-6.0): {n_selectivos}")
print(f"Media hongo: {hongo_vals.mean():.2f} kcal/mol")
print(f"Media humana: {humana_vals.mean():.2f} kcal/mol")

top10 = hum_filt.sort_values('selectividad', ascending=False).head(10)
print(f"\nTop 10 ligandos más selectivos:")
for _, row in top10.iterrows():
    print(f"  {row['ligando']:>10} | hongo: {row['score_kcal_mol_hongo']:>7.3f} | humana: {row['score_kcal_mol_humana']:>7.3f} | Δ: {row['selectividad']:>6.2f}")
