from pathlib import Path

from Bio import AlignIO

# === INPUTS ===
BASE_DIR = Path(__file__).resolve().parent
alignment_file = BASE_DIR / "clustalo-I20260326-135933-0297-48341288-p1m.aln-clustal_num"
active_site_file = BASE_DIR / "SitioActivo.txt"
human_id = "4ph4"


# Offset: el alineamiento empieza en 568
offset = 567


def load_active_site_positions(file_path: Path) -> list[int]:
    """Carga posiciones RESID desde SitioActivo.txt."""
    positions = []
    with file_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.upper().startswith("RESNAME"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                positions.append(int(parts[1]))
            except ValueError:
                continue
    if not positions:
        raise ValueError(f"No se pudieron leer posiciones desde {file_path}")
    return positions


active_site_positions = load_active_site_positions(active_site_file)

# === STEP 1: cargar alineamiento ===
alignment = AlignIO.read(alignment_file, "clustal")

# === STEP 2: obtener secuencia humana ===
human_seq = None
for record in alignment:
    if record.id.startswith(human_id):
        print("Secuencia humana encontrada:", record.id)
        human_seq = record
        break

if human_seq is None:
    raise ValueError("No se encontró la secuencia 4ph4")

# === STEP 3: mapear posiciones reales → alineamiento ===
real_pos_to_align = {}
real_pos = offset

for i, aa in enumerate(str(human_seq.seq)):
    if aa != "-":
        real_pos += 1
    if real_pos in active_site_positions:
        real_pos_to_align[real_pos] = i

#Mostrar el diccionario ordenado por clave
print(sorted(real_pos_to_align.items() ) ) 

# === STEP 4: comparar con cada secuencia ===
results = {}

for record in alignment:
    if record.id.startswith(human_id):
        continue

    matches = 0
    total = 0

    for pos in active_site_positions:
        if pos not in real_pos_to_align:
            continue

        idx = real_pos_to_align[pos]

        human_aa = human_seq.seq[idx]
        other_aa = record.seq[idx]

        # ignorar gaps
        if human_aa != "-" and other_aa != "-":
            total += 1
            if human_aa == other_aa:
                matches += 1

    percent = (matches / total) * 100 if total > 0 else 0
    results[record.id] = percent

# === STEP 5: resultados ===
print("\nPorcentaje de conservación del sitio activo:")
for seq_id, pct in results.items():
    print(f"{seq_id}: {pct:.2f}%")