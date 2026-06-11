#!/usr/bin/env python3
"""
Screening de estructuras PDB de MEK1 (Q02750)
Lee todos los .pdb en la carpeta pdb_mek1/, extrae metadatos y genera
una tabla CSV ordenada por resolución con clasificación del tipo de ligando.

Uso: python screening_pdb_mek1.py
Salida: pdb_mek1/screening_resultados.csv  +  resumen en pantalla
"""

import os
import csv
import glob

# ── Diccionario de ligandos conocidos de MEK1 ───────────────────────────────
# (código HET de 3 letras → nombre del compuesto + tipo de unión)
LIGANDOS_CONOCIDOS = {
    # === Inhibidores alostéricos clínicamente aprobados ===
    "1S8": ("Trametinib (GSK1120212)",              "alostérico"),
    "QOM": ("Trametinib (GSK1120212)",              "alostérico"),
    "EUI": ("Cobimetinib (GDC-0973, XL518)",        "alostérico"),
    "VKD": ("Cobimetinib (GDC-0973)",               "alostérico"),
    "GW5": ("Cobimetinib (GDC-0973)",               "alostérico"),
    "ANW": ("Cobimetinib (variante cristal)",       "alostérico"),
    "LMH": ("PD-0325901",                           "alostérico"),
    "4BM": ("PD-0325901",                           "alostérico"),
    "LO6": ("PD-318088",                            "alostérico"),
    "3BM": ("PD-318088",                            "alostérico"),
    "B96": ("Selumetinib (AZD6244)",                "alostérico"),
    "3EW": ("Selumetinib (AZD6244)",                "alostérico"),
    "LIT": ("Binimetinib (MEK162)",                 "alostérico"),
    "PD3": ("PD-334581",                            "alostérico"),
    "TAK": ("TAK-733",                              "alostérico"),
    "GI3": ("GDC-0623",                             "alostérico"),
    "573": ("G-573",                                "alostérico"),
    "RBF": ("Refametinib (RDEA119)",                "alostérico"),
    # === Inhibidores alostéricos experimentales ===
    "3OR": ("CH4987655 (RO4987655)",                "alostérico"),
    "5Y0": ("Inhibidor alostérico PD-like",         "alostérico"),
    "2P7": ("Inhibidor alostérico (azetidinona)",   "alostérico"),
    "YQY": ("Cobimetinib precursor (XL518)",        "alostérico"),
    "3EX": ("Inhibidor alostérico (furo[3,2-c]piridina)", "alostérico"),
    "3EY": ("Inhibidor alostérico (imidazo[1,5-a]piridina)","alostérico"),
    "CHU": ("Inhibidor alostérico (cromenona)",     "alostérico"),
    "77D": ("Inhibidor alostérico (tienoazepina)",  "alostérico"),
    "1CX": ("Inhibidor alostérico (ciclohexadieno)","alostérico"),
    "LUG": ("Inhibidor alostérico (oxadiazol)",     "alostérico"),
    "5BM": ("Inhibidor alostérico (butanodinitrilo)","alostérico"),
    "VKG": ("PD-0325901 análogo (pirido-pirimidina)","alostérico"),
    # === Fragmentos alostéricos (chemotyping) ===
    "T1K": ("Fragmento alostérico (imidazopirimidina)", "alostérico"),
    "T4N": ("Fragmento alostérico (tiomorfolina)",      "alostérico"),
    "SU5": ("Fragmento alostérico (indol-piridina)",    "alostérico"),
    "T3W": ("Fragmento alostérico (imidazo-pirimidona)","alostérico"),
    "0TK": ("Inhibidor alostérico (experimental)",      "alostérico"),
    "58N": ("Inhibidor alostérico (experimental)",      "alostérico"),
    "FMB": ("Inhibidor alostérico",                     "alostérico"),
    # === Nucleótidos y análogos ATP (sitio ATP) ===
    "ATP": ("ATP",                                  "ATP-competitivo"),
    "ADP": ("ADP",                                  "ATP-competitivo"),
    "ANP": ("AMP-PNP (análogo no hidrolizable)",    "ATP-competitivo"),
    "ACP": ("ADP + AlF3",                           "ATP-competitivo"),
    "AGS": ("ATP-γS",                               "ATP-competitivo"),
    # === Inhibidores ATP-competitivos ===
    "KSA": ("K-252a (estaurosporina análogo)",      "ATP-competitivo"),
    # === Iones y cofactores comunes ===
    "MG":  ("Mg2+",   "ion"),
    "MN":  ("Mn2+",   "ion"),
    "ZN":  ("Zn2+",   "ion"),
    "SO4": ("Sulfato", "cristalización"),
    "GOL": ("Glicerol", "crioprotector"),
    "PEG": ("PEG",     "crioprotector"),
    "EDO": ("Etilenglicol", "crioprotector"),
    "PO4": ("Fosfato", "cristalización"),
    "PGE": ("Trietilenglicol", "crioprotector"),
    "PG4": ("Tetraetilenglicol", "crioprotector"),
    "PE4": ("PEG 400", "crioprotector"),
}

IRRELEVANTES = {"HOH", "WAT", "H2O", "GOL", "EDO", "PEG", "PGE", "PG4", "PE4", "1PE",
                "SO4", "PO4", "ACT", "TRS", "BME", "DTT", "MPD", "FMT",
                "MG",  "MN",  "ZN",  "CA",  "NA",  "CL",  "IOD", "BR",
                "FLC", "ACE", "NH2", "EOH", "IMD"}

# ────────────────────────────────────────────────────────────────────────────

def parse_pdb(ruta: str) -> dict:
    """Extrae metadatos clave de un archivo PDB."""
    info = {
        "pdb_id":       os.path.splitext(os.path.basename(ruta))[0].upper(),
        "metodo":       "N/D",
        "resolucion":   None,
        "cadenas":      set(),
        "residuos_min": None,
        "residuos_max": None,
        "ligandos":     [],
        "ligandos_raw": set(),
        "tipo_ligando": "apo",
        "notas":        "",
    }

    het_vistos = set()
    residuos_numericos = []

    try:
        with open(ruta, "r", errors="ignore") as f:
            for linea in f:
                rec = linea[:6].strip()

                # Método experimental
                if rec == "EXPDTA":
                    texto = linea[10:].strip().upper()
                    if "X-RAY" in texto or "DIFFRACTION" in texto:
                        info["metodo"] = "X-ray"
                    elif "ELECTRON MICROSCOPY" in texto or "EM" in texto:
                        info["metodo"] = "Cryo-EM"
                    elif "NMR" in texto:
                        info["metodo"] = "NMR"

                # Resolución
                elif rec == "REMARK" and "RESOLUTION." in linea and "ANGSTROMS" in linea.upper():
                    try:
                        partes = linea.split()
                        for i, p in enumerate(partes):
                            if p == "RESOLUTION." and i + 1 < len(partes):
                                info["resolucion"] = float(partes[i + 1])
                                break
                    except ValueError:
                        pass

                # Cadenas de aminoácidos (ATOM records)
                elif rec == "ATOM":
                    cadena = linea[21:22].strip()
                    if cadena:
                        info["cadenas"].add(cadena)
                    try:
                        num_res = int(linea[22:26].strip())
                        residuos_numericos.append(num_res)
                    except ValueError:
                        pass

                # Heteroátomos (ligandos)
                elif rec in ("HET   ", "HET"):
                    het_id = linea[7:10].strip().upper()
                    if het_id and het_id not in IRRELEVANTES and het_id not in het_vistos:
                        het_vistos.add(het_id)
                        nombre, tipo = LIGANDOS_CONOCIDOS.get(
                            het_id, (f"Compuesto {het_id}", "desconocido")
                        )
                        info["ligandos"].append(f"{het_id}:{nombre}")
                        info["ligandos_raw"].add(het_id)
                        # Clasificar tipo de ligando (prioridad: alostérico > ATP > desconocido)
                        if tipo == "alostérico":
                            info["tipo_ligando"] = "alostérico"
                        elif tipo == "ATP-competitivo" and info["tipo_ligando"] not in ("alostérico",):
                            info["tipo_ligando"] = "ATP-competitivo"
                        elif tipo == "desconocido" and info["tipo_ligando"] == "apo":
                            info["tipo_ligando"] = "ligando_desconocido"

    except Exception as e:
        info["notas"] = f"Error al leer: {e}"

    if residuos_numericos:
        info["residuos_min"] = min(residuos_numericos)
        info["residuos_max"] = max(residuos_numericos)

    info["cadenas"] = ",".join(sorted(info["cadenas"]))
    info["ligandos_raw"] = ",".join(sorted(info["ligandos_raw"]))
    info["ligandos"] = " | ".join(info["ligandos"]) if info["ligandos"] else "ninguno"

    return info


def clasificacion_emoji(tipo):
    mapa = {
        "alostérico":        "★ ALOSTÉRICO",
        "ATP-competitivo":   "○ ATP",
        "apo":               "· apo",
        "ligando_desconocido": "? desconocido",
    }
    return mapa.get(tipo, tipo)


def main():
    carpeta = "pdb_mek1"
    archivos = sorted(glob.glob(os.path.join(carpeta, "*.pdb")) +
                      glob.glob(os.path.join(carpeta, "*.cif")))

    if not archivos:
        print(f"No se encontraron archivos PDB/CIF en la carpeta '{carpeta}/'")
        print("Asegúrate de haber ejecutado primero descargar_pdb_mek1.py")
        return

    print(f"\nAnalizando {len(archivos)} estructuras en '{carpeta}/'...\n")

    resultados = []
    for ruta in archivos:
        info = parse_pdb(ruta)
        resultados.append(info)

    # Ordenar: alostéricos primero, luego por resolución
    orden_tipo = {"alostérico": 0, "ATP-competitivo": 1,
                  "ligando_desconocido": 2, "apo": 3}
    resultados.sort(key=lambda x: (
        orden_tipo.get(x["tipo_ligando"], 9),
        x["resolucion"] if x["resolucion"] else 99
    ))

    # ── Guardar CSV ──────────────────────────────────────────────────────────
    csv_salida = os.path.join(carpeta, "screening_resultados.csv")
    campos = ["pdb_id", "tipo_ligando", "resolucion", "metodo",
              "cadenas", "residuos_min", "residuos_max",
              "ligandos_raw", "ligandos", "notas"]

    with open(csv_salida, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=campos, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(resultados)

    # ── Imprimir resumen en pantalla ─────────────────────────────────────────
    print("─" * 80)
    print(f"{'PDB ID':<8} {'Tipo':<18} {'Res(Å)':<8} {'Método':<10} {'Cobertura':<14} {'Ligandos (cód)'}")
    print("─" * 80)

    conteos = {"alostérico": 0, "ATP-competitivo": 0, "apo": 0, "ligando_desconocido": 0}

    for r in resultados:
        tipo_display = clasificacion_emoji(r["tipo_ligando"])
        res = f"{r['resolucion']:.2f}" if r["resolucion"] else "N/D "
        cobertura = (f"{r['residuos_min']}-{r['residuos_max']}"
                     if r["residuos_min"] else "N/D")
        ligandos_cortos = r["ligandos_raw"] if r["ligandos_raw"] else "—"
        print(f"{r['pdb_id']:<8} {tipo_display:<18} {res:<8} {r['metodo']:<10} "
              f"{cobertura:<14} {ligandos_cortos}")
        conteos[r["tipo_ligando"]] = conteos.get(r["tipo_ligando"], 0) + 1

    print("─" * 80)
    print(f"\nResumen por categoría:")
    print(f"  ★ Inhibidores alostéricos : {conteos['alostérico']}  ← LOS MÁS RELEVANTES para tu proyecto")
    print(f"  ○ ATP-competitivos        : {conteos['ATP-competitivo']}")
    print(f"  · Apo (sin ligando)       : {conteos['apo']}")
    print(f"  ? Ligando no identificado : {conteos.get('ligando_desconocido', 0)}")
    print(f"\nArchivo CSV guardado en: {os.path.abspath(csv_salida)}")

    # ── Recomendaciones automáticas ──────────────────────────────────────────
    print("\n" + "=" * 80)
    print("ESTRUCTURAS RECOMENDADAS PARA TU ANÁLISIS:")
    print("=" * 80)

    alostericos = [r for r in resultados
                   if r["tipo_ligando"] == "alostérico" and r["resolucion"]]
    atp_comp    = [r for r in resultados
                   if r["tipo_ligando"] == "ATP-competitivo" and r["resolucion"]]
    apos        = [r for r in resultados
                   if r["tipo_ligando"] == "apo" and r["resolucion"]]

    if alostericos:
        top3 = alostericos[:3]
        print(f"\n  Mejores estructuras ALOSTÉRICAS (mejor resolución):")
        for r in top3:
            print(f"    → {r['pdb_id']}  {r['resolucion']:.2f} Å  [{r['ligandos_raw']}]")

    inhibidores_clave = {"QOM":"Trametinib", "EUI":"Cobimetinib",
                         "VKD":"Cobimetinib", "3EW":"Selumetinib",
                         "4BM":"PD-0325901"}
    for het, nombre in inhibidores_clave.items():
        for r in alostericos:
            codes = [c.strip() for c in r["ligandos_raw"].split(",")]
            if het in codes:
                print(f"\n  ★ {nombre}: {r['pdb_id']}  {r['resolucion']:.2f} Å  [{r['ligandos_raw']}]")
                break

    if atp_comp:
        mejor_atp = atp_comp[0]
        print(f"\n  Mejor estructura con sitio ATP:")
        print(f"    → {mejor_atp['pdb_id']}  {mejor_atp['resolucion']:.2f} Å  [{mejor_atp['ligandos_raw']}]")

    if apos:
        mejor_apo = apos[0]
        print(f"\n  Mejor estructura apo (sin ligando, para comparar conformación basal):")
        print(f"    → {mejor_apo['pdb_id']}  {mejor_apo['resolucion']:.2f} Å")

    print("\n  Con estas 3-5 estructuras ya puedes hacer toda la comparación con P. falciparum.")
    print("=" * 80 + "\n")


if __name__ == "__main__":
    main()
