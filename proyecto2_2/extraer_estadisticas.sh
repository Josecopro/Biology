#!/usr/bin/env bash
#$ -S /bin/bash
# Extrae estadísticas completas de los resultados de docking
# Uso: bash extraer_estadisticas.sh <directorio_resultados> <nombre_receptor>
# Ej:  bash extraer_estadisticas.sh resultados_hongo hongo

set -o pipefail

DIR="${1:-resultados_hongo}"
NOMBRE="${2:-hongo}"
CSV="${DIR}/scores_${NOMBRE}.csv"
STATS="${DIR}/estadisticas_${NOMBRE}.txt"
PYTHON_SCRIPT="${DIR}/graficar_${NOMBRE}.py"

echo "============================================"
echo "  EXTRACCIÓN DE ESTADÍSTICAS: ${NOMBRE^^}"
echo "============================================"

# --- 1. Generar CSV de scores si no existe ---
if [[ ! -f "${CSV}" ]]; then
    echo "[1/4] Generando CSV de scores..."
    echo "ligando,score_kcal_mol" > "${CSV}"

    for f in "${DIR}"/*_out.pdbqt; do
        [[ -f "${f}" ]] || continue
        nombre=$(basename "${f}" _out.pdbqt)
        score=$(grep -m 1 "^REMARK VINA RESULT:" "${f}" 2>/dev/null | awk '{print $4}')
        if [[ -n "${score}" ]]; then
            echo "${nombre},${score}" >> "${CSV}"
        else
            log="${DIR}/${nombre}.log"
            if [[ -f "${log}" ]]; then
                score=$(grep -m 1 "^   1 " "${log}" 2>/dev/null | awk '{print $2}')
                if [[ -n "${score}" ]]; then
                    echo "${nombre},${score}" >> "${CSV}"
                else
                    echo "${nombre},NA" >> "${CSV}"
                fi
            else
                echo "${nombre},NA" >> "${CSV}"
            fi
        fi
    done
else
    echo "[1/4] CSV ya existe: ${CSV}"
fi

# --- 2. Estadísticas descriptivas ---
echo "[2/4] Calculando estadísticas..."

TOTAL=$(grep -c . "${CSV}" 2>/dev/null)
CON_SCORE=$(awk -F, 'NR>1 && $2 != "NA" {print $2}' "${CSV}" 2>/dev/null | wc -l)
SIN_SCORE=$(awk -F, 'NR>1 && $2 == "NA" {print}' "${CSV}" 2>/dev/null | wc -l)
MEJOR=$(awk -F, 'NR>1 && $2 != "NA" {print $2}' "${CSV}" 2>/dev/null | sort -n | head -1)
PEOR=$(awk -F, 'NR>1 && $2 != "NA" {print $2}' "${CSV}" 2>/dev/null | sort -rn | head -1)

# Media y mediana con awk
STATS_AWK=$(awk -F, 'NR>1 && $2 != "NA" {sum+=$2; vals[++i]=$2} END {
    n=i
    mean=sum/n
    # Ordenar
    asort(vals)
    median=(n%2==0) ? (vals[n/2]+vals[n/2+1])/2 : vals[(n+1)/2]
    p25=vals[int(n*0.25)+1]
    p75=vals[int(n*0.75)+1]
    # Varianza
    for(j=1;j<=n;j++) var+=((vals[j]-mean)^2)
    std=sqrt(var/n)
    printf "%.3f|%.3f|%.3f|%.3f|%.3f|%.3f", mean, std, median, p25, p75, n
}' "${CSV}" 2>/dev/null)

IFS='|' read -r MEDIA STD MEDIANA P25 P75 N_CON_SCORE <<< "${STATS_AWK}"

# Top 10 mejores
TOP10=$(awk -F, 'NR>1 && $2 != "NA" {print $2, $1}' "${CSV}" 2>/dev/null | sort -n | head -10)

# --- 3. Guardar estadísticas ---
echo "[3/4] Guardando estadísticas en ${STATS}..."

cat > "${STATS}" << EOF
============================================
  ESTADÍSTICAS DE DOCKING: ${NOMBRE^^}
============================================

Total ligandos en CSV        : ${TOTAL}
Con score                    : ${CON_SCORE} (de ${N_CON_SCORE} numéricos)
Sin score (NA)               : ${SIN_SCORE}

--- Scores (kcal/mol) ---
Mejor (más negativo)         : ${MEJOR}
Peor  (menos negativo)       : ${PEOR}
Media                        : ${MEDIA}
Desviación estándar          : ${STD}
Mediana                      : ${MEDIANA}
Percentil 25                 : ${P25}
Percentil 75                 : ${P75}

--- TOP 10 MEJORES SCORES ---
$(echo "${TOP10}" | awk '{printf "  %s -> %s kcal/mol\n", $2, $1}')

============================================
EOF

echo "  Guardado: ${STATS}"
cat "${STATS}"

# --- 4. Generar script de Python para matplotlib ---
echo "[4/4] Generando script Python para gráficos..."
# Primero extraer lista limpia de scores
awk -F, 'NR>1 && $2 != "NA" {print $2}' "${CSV}" > "${DIR}/scores_${NOMBRE}_raw.txt"

cat > "${PYTHON_SCRIPT}" << 'PYEOF'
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
PYEOF

echo "  Script Python: ${PYTHON_SCRIPT}"
echo ""
echo "============================================"
echo "  PARA GRAFICAR (necesitas matplotlib):"
echo "============================================"
echo "  1. Lleva estos archivos a tu máquina local:"
echo "     - ${CSV}"
echo "     - ${DIR}/scores_${NOMBRE}_raw.txt"
echo "     - ${PYTHON_SCRIPT}"
echo ""
echo "  2. Ejecuta:"
echo "     python ${PYTHON_SCRIPT} ${NOMBRE}"
echo ""
echo "  3. O desde Python directamente:"
echo "     import pandas as pd"
echo "     import matplotlib.pyplot as plt"
echo '     df = pd.read_csv("scores_'${NOMBRE}'.csv")'
echo "     df.boxplot('score_kcal_mol')"
echo "     plt.show()"
echo "============================================"
