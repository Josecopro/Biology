#!/usr/bin/env bash
#$ -N cribado_hongo
#$ -pe smp 22
#$ -l h=compute-0-2
#$ -cwd
#$ -S /bin/bash
source /home/cjimenez/miniconda3/bin/activate
conda activate vina_env
# -----------------------------------------------------------------------------
# SECCIÓN 1: CONFIGURACIÓN GLOBAL DE RUTAS Y PARÁMETROS
# -----------------------------------------------------------------------------

if [[ -n "${SGE_O_WORKDIR}" ]]; then
    PROYECTO_DIR="${SGE_O_WORKDIR}"
else
    PROYECTO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi

RECEPTOR="${PROYECTO_DIR}/swissmodel04_h.pdbqt"
CONFIG="${PROYECTO_DIR}/vina_config_honguito.txt"

DB_LIGANDOS="../DB_1000m"

RESULTADOS="${PROYECTO_DIR}/resultados_hongo"

LOG_ERRORES="${PROYECTO_DIR}/errores.log"
MAIN_LOG="${PROYECTO_DIR}/runmari.log"

MAX_JOBS=22
CPU_CORES=1
NUM_MODES=1
EXHAUSTIVENESS=8
TIMEOUT=300
VINA_BIN="vina"

# =============================================================================
# SECCIÓN 2: FUNCIONES AUXILIARES
# =============================================================================

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
CYAN='\033[0;36m'
BOLD='\033[1m'
NC='\033[0m'

log_info()   { echo -e "${CYAN}[INFO]${NC}  $(date '+%H:%M:%S') $*" >&2; echo "[INFO]  $(date '+%H:%M:%S') $*" >> "${MAIN_LOG}"; }
log_ok()     { echo -e "${GREEN}[OK]${NC}    $(date '+%H:%M:%S') $*" >&2; echo "[OK]    $(date '+%H:%M:%S') $*" >> "${MAIN_LOG}"; }
log_warn()   { echo -e "${YELLOW}[WARN]${NC}  $(date '+%H:%M:%S') $*" >&2; echo "[WARN]  $(date '+%H:%M:%S') $*" >> "${MAIN_LOG}"; }
log_error()  { echo -e "${RED}[ERROR]${NC} $(date '+%H:%M:%S') $*" >&2; echo "[ERROR] $(date '+%H:%M:%S') $*" >> "${MAIN_LOG}"; }
log_header() { echo -e "\n${BOLD}${CYAN}========== $* ==========${NC}\n" >&2; echo "========== $* ==========" >> "${MAIN_LOG}"; }

registrar_error() {
    local receptor="$1"
    local ligando="$2"
    local mensaje="$3"
    local timestamp
    timestamp=$(date '+%Y-%m-%d %H:%M:%S')
    echo "[${timestamp}] RECEPTOR=${receptor} | LIGANDO=$(basename "${ligando}") | ERROR: ${mensaje}" >> "${LOG_ERRORES}"
    log_error "Ligando fallido: $(basename "${ligando}") → ${mensaje}"
}

verificar_archivo() {
    local archivo="$1"
    local descripcion="$2"
    if [[ ! -f "${archivo}" ]]; then
        log_error "No se encuentra ${descripcion}: ${archivo}"
        exit 1
    fi
    if [[ ! -s "${archivo}" ]]; then
        log_error "${descripcion} está vacío: ${archivo}"
        exit 1
    fi
    log_ok "${descripcion} verificado: ${archivo}"
}

contar_ligandos() {
    find "${DB_LIGANDOS}" -maxdepth 1 -name "*.pdbqt" | wc -l
}

extraer_parametros_caja() {
    local config="$1"
    local key value args=()
    while IFS='=' read -r key value; do
        key="${key//[[:space:]]/}"
        value="${value//[[:space:]]/}"
        [[ -n "${value}" ]] && args+=( "--${key}" "${value}" )
    done < <(grep -E "^\s*(center_x|center_y|center_z|size_x|size_y|size_z)\s*=" "${config}" 2>/dev/null)
    echo "${args[@]}"
}

# =============================================================================
# SECCIÓN 3: VERIFICACIONES PREVIAS AL CRIBADO
# =============================================================================

verificar_dependencias() {
    log_header "VERIFICANDO DEPENDENCIAS"

    if ! command -v "${VINA_BIN}" &>/dev/null; then
        log_error "AutoDock Vina no encontrado. Instálalo o ajusta VINA_BIN en el script."
        exit 1
    fi
    log_ok "Vina encontrado: $(command -v ${VINA_BIN})"

    if ! command -v python3 &>/dev/null; then
        log_warn "Python3 no encontrado. Los histogramas no podrán generarse automáticamente."
    else
        log_ok "Python3 disponible: $(python3 --version)"
    fi

    if [[ ! -d "${DB_LIGANDOS}" ]]; then
        log_error "Directorio de ligandos no encontrado: ${DB_LIGANDOS}"
        exit 1
    fi

    local n_ligandos
    n_ligandos=$(contar_ligandos)
    if [[ "${n_ligandos}" -eq 0 ]]; then
        log_error "No se encontraron archivos .pdbqt en: ${DB_LIGANDOS}"
        exit 1
    fi
    log_ok "Base de datos de ligandos: ${n_ligandos} archivos .pdbqt encontrados"

    verificar_archivo "${RECEPTOR}"  "Receptor Hongo"
    verificar_archivo "${CONFIG}"    "Config Hongo"
}

# =============================================================================
# SECCIÓN 4: PREPARACIÓN DE CARPETAS DE SALIDA
# =============================================================================

crear_estructura_directorios() {
    log_header "CREANDO ESTRUCTURA DE DIRECTORIOS"

    mkdir -p "${RESULTADOS}"

    log_ok "Carpeta creada/verificada: ${RESULTADOS}"

    : > "${LOG_ERRORES}"
    : > "${MAIN_LOG}"
    log_ok "Archivo de errores inicializado: ${LOG_ERRORES}"
    log_ok "Log general inicializado: ${MAIN_LOG}"
}

# =============================================================================
# SECCIÓN 5: FUNCIÓN PRINCIPAL DE DOCKING
# =============================================================================

run_docking_single() {
    local ligando_path="$1"
    local receptor_nombre="$2"
    local config_file="$3"
    local output_dir="$4"
    local receptor_pdbqt="$5"

    local ligando_basename
    ligando_basename=$(basename "${ligando_path}" .pdbqt)

    local out_pdbqt="${output_dir}/${ligando_basename}_out.pdbqt"
    local out_log="${output_dir}/${ligando_basename}.log"

    if [[ -f "${out_pdbqt}" ]] && [[ -s "${out_pdbqt}" ]]; then
        return 0
    fi

    if [[ ! -f "${ligando_path}" ]]; then
        registrar_error "${receptor_nombre}" "${ligando_path}" "Archivo no encontrado"
        return 1
    fi

    if [[ ! -s "${ligando_path}" ]]; then
        registrar_error "${receptor_nombre}" "${ligando_path}" "Archivo vacío (0 bytes)"
        return 1
    fi

    if ! grep -qE "^(ROOT|ATOM|HETATM)" "${ligando_path}" 2>/dev/null; then
        registrar_error "${receptor_nombre}" "${ligando_path}" "Archivo PDBQT sin átomos válidos (posiblemente corrupto)"
        return 1
    fi

    local box_params
    box_params=( $(extraer_parametros_caja "${config_file}") )

    local cmd=(
        "${VINA_BIN}"
        --receptor      "${receptor_pdbqt}"
        --ligand        "${ligando_path}"
        --out           "${out_pdbqt}"
        --cpu           "${CPU_CORES}"
        --num_modes     "${NUM_MODES}"
        --exhaustiveness "${EXHAUSTIVENESS}"
        "${box_params[@]}"
    )

    if timeout "${TIMEOUT}" "${cmd[@]}" >> "${out_log}" 2>&1; then
        if [[ -s "${out_pdbqt}" ]]; then
            return 0
        else
            registrar_error "${receptor_nombre}" "${ligando_path}" "Vina finalizó pero el archivo de salida está vacío"
            return 1
        fi
    else
        local exit_code=$?
        if [[ ${exit_code} -eq 124 ]]; then
            registrar_error "${receptor_nombre}" "${ligando_path}" "Timeout excedido (>300s)"
        else
            local err_msg="Código de salida ${exit_code}"

            if [[ -f "${out_log}" ]]; then
                local last_line
                last_line=$(tail -n 1 "${out_log}" 2>/dev/null || echo "sin detalles")
                err_msg="${err_msg} | ${last_line}"
            fi
            registrar_error "${receptor_nombre}" "${ligando_path}" "${err_msg}"
        fi
        return 1
    fi
}

# =============================================================================
# SECCIÓN 6: LOOP PRINCIPAL DE CRIBADO
# =============================================================================

ejecutar_cribado() {
    local receptor_nombre="$1"
    local config_file="$2"
    local output_dir="$3"
    local receptor_pdbqt="$4"

    log_header "CRIBADO: ${receptor_nombre^^}"

    mkdir -p "${output_dir}"

    local total
    total=$(contar_ligandos)
    local tiempo_inicio
    tiempo_inicio=$(date +%s)

    log_info "Receptor : ${receptor_pdbqt}"
    log_info "Ligandos : ${total}"
    log_info "Salida   : ${output_dir}"
    log_info "Máximo paralelismo: ${MAX_JOBS} jobs"
    echo "" >&2

    local resultados
    resultados=$(mktemp)

    local monitor_pid=""

    monitor_progreso() {
        local dir="$1" total="$2" nombre="$3"
        while true; do
            local hechos
            hechos=$(find "${dir}" -maxdepth 1 -name "*_out.pdbqt" 2>/dev/null | wc -l)
            printf "\r${CYAN}[%s]${NC} %d/%d ligandos completados" "${nombre}" "${hechos}" "${total}" >&2
            sleep 5
        done
    }

    local lista_ligandos
    lista_ligandos=$(mktemp)
    find "${DB_LIGANDOS}" -maxdepth 1 -name "*.pdbqt" -print0 | sort -z > "${lista_ligandos}"

    monitor_progreso "${output_dir}" "${total}" "${receptor_nombre}" &
    monitor_pid=$!

    local contador=0
    while IFS= read -r -d '' ligando_path; do
        ((contador++)) || true

        while (( $(jobs -rp | wc -l) >= MAX_JOBS + 1 )); do
            sleep 1
        done

        local ligando_nombre
        ligando_nombre=$(basename "${ligando_path}" .pdbqt)
        log_info "[${receptor_nombre}] Lanzando (${contador}/${total}): ${ligando_nombre}"

        (
            if run_docking_single \
                    "${ligando_path}" \
                    "${receptor_nombre}" \
                    "${config_file}" \
                    "${output_dir}" \
                    "${receptor_pdbqt}"; then
                echo "OK:${ligando_path}" >> "${resultados}"
            else
                echo "FAIL:${ligando_path}" >> "${resultados}"
            fi
        ) &
    done < "${lista_ligandos}"
    rm -f "${lista_ligandos}"

    wait
    kill "${monitor_pid}" 2>/dev/null
    printf "\r${CYAN}[%s]${NC} %d/%d ligandos completados\n" "${receptor_nombre}" "${total}" "${total}" >&2

    echo "" >&2

    local exitosos fallidos
    exitosos=$(grep -c "^OK:" "${resultados}" 2>/dev/null || echo 0)
    fallidos=$(grep -c "^FAIL:" "${resultados}" 2>/dev/null || echo 0)
    rm -f "${resultados}"

    local tiempo_fin
    tiempo_fin=$(date +%s)
    local duracion=$(( tiempo_fin - tiempo_inicio ))
    local horas=$(( duracion / 3600 ))
    local minutos=$(( (duracion % 3600) / 60 ))
    local segundos=$(( duracion % 60 ))

    log_header "RESUMEN ${receptor_nombre^^}"
    log_ok  "  Procesados : ${total}"
    log_ok  "  OK         : ${exitosos}"
    log_warn "  Fallidos   : ${fallidos}"
    log_info "  Tiempo     : ${horas}h ${minutos}m ${segundos}s"
    [[ ${fallidos} -gt 0 ]] && log_warn "  Log errores: ${LOG_ERRORES}"
}

# =============================================================================
# SECCIÓN 7: EXTRACCIÓN DE SCORES DESDE ARCHIVOS .PDBQT
# =============================================================================

extraer_scores() {
    local output_dir="$1"
    local receptor_nombre="$2"
    local scores_csv="${output_dir}/scores_${receptor_nombre}.csv"

    log_header "EXTRAYENDO SCORES: ${receptor_nombre^^}"

    echo "ligando,score_kcal_mol" > "${scores_csv}"

    local n_extraidos=0
    local n_sin_score=0

    local lista_pdbqt
    lista_pdbqt=$(mktemp)
    find "${output_dir}" -maxdepth 1 -name "*_out.pdbqt" -print0 | sort -z > "${lista_pdbqt}"

    while IFS= read -r -d '' pdbqt_out; do
        local nombre_ligando
        nombre_ligando=$(basename "${pdbqt_out}" _out.pdbqt)

        local score
        score=$(grep -m 1 "^REMARK VINA RESULT:" "${pdbqt_out}" 2>/dev/null | \
                awk '{print $4}')

        if [[ -n "${score}" ]]; then
            echo "${nombre_ligando},${score}" >> "${scores_csv}"
            ((n_extraidos++)) || true
        else
            local log_file="${output_dir}/${nombre_ligando}.log"
            if [[ -f "${log_file}" ]]; then
                score=$(grep -m 1 "^   1 " "${log_file}" 2>/dev/null | \
                        awk '{print $2}')
                if [[ -n "${score}" ]]; then
                    echo "${nombre_ligando},${score}" >> "${scores_csv}"
                    ((n_extraidos++)) || true
                else
                    echo "${nombre_ligando},NA" >> "${scores_csv}"
                    ((n_sin_score++)) || true
                fi
            else
                echo "${nombre_ligando},NA" >> "${scores_csv}"
                ((n_sin_score++)) || true
            fi
        fi
    done < "${lista_pdbqt}"
    rm -f "${lista_pdbqt}"

    log_ok  "  Scores extraídos  : ${n_extraidos}" 
    [[ ${n_sin_score} -gt 0 ]] && log_warn "  Sin score (NA)    : ${n_sin_score}"
    log_ok  "  CSV generado      : ${scores_csv}"

    echo "${scores_csv}"
}

# =============================================================================
# SECCIÓN 9: PUNTO DE ENTRADA PRINCIPAL
# =============================================================================

main() {
    echo -e "${BOLD}${CYAN}"
    echo "╔════════════════════════════════════════════════════════════╗"
    echo "║         CRIBADO VIRTUAL MASIVO — AUTODOCK VINA             ║"
    echo "║                   Receptor Hongo                          ║"
    echo "╚════════════════════════════════════════════════════════════╝"
    echo -e "${NC}"

    log_info "Proyecto en: ${PROYECTO_DIR}"
    log_info "Jobs       : ${MAX_JOBS} en paralelo (${CPU_CORES} CPU c/u)"
    log_info "Num modes  : ${NUM_MODES}"
    log_info "Exhaustiveness: ${EXHAUSTIVENESS}"
    echo "" >&2

    verificar_dependencias
    crear_estructura_directorios

    ejecutar_cribado "hongo" "${CONFIG}" "${RESULTADOS}" "${RECEPTOR}"

    local CSV
    CSV=$(extraer_scores "${RESULTADOS}" "hongo")

    echo "" >&2
    log_header "CRIBADO COMPLETADO"
    log_ok "Resultados   → ${RESULTADOS}/"
    log_ok "Scores       → ${CSV}"
    log_ok "Errores      → ${LOG_ERRORES}"
    echo "" >&2
}

main "$@"
