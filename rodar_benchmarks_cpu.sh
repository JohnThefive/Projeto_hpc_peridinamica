#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# =============================================================================
# Script automatizado de benchmarks CPU (Sequencial + OpenMP)
# Escalas padrao: 2x e 4x | 6 rodadas por configuracao (descarta a 1a)
# Ordem: Sequencial (2x, 4x) -> OpenMP 2t, 4t, 8t, 16t, 32t (2x, 4x cada)
#
# Execucao dos arquivos temporarios (snapshots 750/1000/1250 e familia) ocorre
# no SSD local (/tmp por padrao, configuravel via WORK_DIR) e e apagada ao fim
# de cada rodada e ao encerrar o script.
#
# Uso padrao (no labsin23):
#   chmod +x rodar_benchmarks_cpu.sh
#   nohup ./rodar_benchmarks_cpu.sh > progresso.log 2>&1 &
#
# Exemplos de personalizacao opcional via variaveis de ambiente:
#   WORK_DIR="/caminho/do/ssd/work" ./rodar_benchmarks_cpu.sh
#   ESCALAS="2 4" THREADS_LIST="2 4 8 16 32" ./rodar_benchmarks_cpu.sh
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SEQ_SRC="${SCRIPT_DIR}/Sequential/sequential_node/sequential_node/sequential_node.f90"
OMP_SRC="${SCRIPT_DIR}/openmp onloading/openmp_node/openmp_node/openmp_node.f90"

BUILD_DIR="${SCRIPT_DIR}/build_cpu"
WORK_DIR="${WORK_DIR:-/tmp/peridinamica_work_${USER:-user}}"
OUT_DIR="${SCRIPT_DIR}/resultados_escala_cpu"

ESCALAS="${ESCALAS:-2 4}"
N_RODADAS="${N_RODADAS:-6}"
RUN_SERIAL="${RUN_SERIAL:-1}"
SKIP_BUILD="${SKIP_BUILD:-0}"

mkdir -p "${BUILD_DIR}" "${WORK_DIR}" "${OUT_DIR}"

# Garante limpeza dos arquivos temporarios pesados no SSD mesmo se o script for cancelado
cleanup_work() {
    rm -rf "${WORK_DIR}"
}
trap cleanup_work EXIT INT TERM

# Tenta carregar Intel oneAPI caso exista no servidor e ifx ainda nao esteja no PATH
if ! command -v ifx >/dev/null 2>&1 && [ -f /opt/intel/oneapi/setvars.sh ]; then
    set +u
    # shellcheck disable=SC1091
    source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1 || true
    set -u
fi

# Seleciona compilador (prioridade: FC informado > ifx > ifort > gfortran)
if [ -n "${FC:-}" ]; then
    COMPILER="${FC}"
elif command -v ifx >/dev/null 2>&1; then
    COMPILER="ifx"
elif command -v ifort >/dev/null 2>&1; then
    COMPILER="ifort"
elif command -v gfortran >/dev/null 2>&1; then
    COMPILER="gfortran"
else
    echo "ERRO: Nenhum compilador Fortran encontrado (ifx, ifort ou gfortran)." >&2
    exit 1
fi

# Define flags de compilacao
case "${COMPILER}" in
    ifx|ifort)
        FFLAGS="-O3 -qopenmp -xHost"
        ;;
    gfortran)
        FFLAGS="-O3 -fopenmp -march=native -ffree-line-length-none"
        ;;
    *)
        FFLAGS="-O3 -fopenmp"
        ;;
esac

# Detecta numero de vCPUs e monta lista de threads se THREADS_LIST nao foi passada
MAX_CPUS="$(nproc 2>/dev/null || echo 1)"
if [ -z "${THREADS_LIST:-}" ]; then
    THREADS_LIST=""
    for t in 2 4 8 16 32 64; do
        if [ "${t}" -le "${MAX_CPUS}" ]; then
            THREADS_LIST="${THREADS_LIST} ${t}"
        fi
    done
    # Garante incluir MAX_CPUS caso nao seja potencia de 2 (ex.: 12, 24)
    if [ "${MAX_CPUS}" -gt 1 ]; then
        case " ${THREADS_LIST} " in
            *" ${MAX_CPUS} "*) ;;
            *) THREADS_LIST="${THREADS_LIST} ${MAX_CPUS}" ;;
        esac
    fi
    THREADS_LIST="$(echo "${THREADS_LIST}" | xargs)"
fi

# Registra informacoes do hardware e ambiente
{
    echo "===================================================="
    echo "INFORMACOES DO AMBIENTE E HARDWARE"
    echo "Data/Hora  : $(date '+%Y-%m-%d %H:%M:%S %Z')"
    echo "Host       : $(hostname)"
    echo "Compilador : ${COMPILER} ($(${COMPILER} --version | head -n 1))"
    echo "Flags      : ${FFLAGS}"
    echo "vCPUs      : ${MAX_CPUS}"
    echo "Escalas    : ${ESCALAS}"
    echo "Threads OMP: ${THREADS_LIST}"
    echo "Rodadas    : ${N_RODADAS} (rodada 1 = warm-up descartada)"
    echo "Work (SSD) : ${WORK_DIR}"
    echo "===================================================="
    if command -v df >/dev/null 2>&1; then
        df -h "${WORK_DIR}" | tail -n 2 || true
        echo ""
    fi
    if command -v lscpu >/dev/null 2>&1; then
        lscpu | grep -E "Model name|Architecture|CPU\(s\)|Thread|Core|Socket|MHz|cache" || true
    fi
    if command -v free >/dev/null 2>&1; then
        echo ""
        free -h
    fi
} > "${OUT_DIR}/hardware_info.txt"

cat "${OUT_DIR}/hardware_info.txt"

# Compilacao
if [ "${SKIP_BUILD}" -eq 1 ] && [ -x "${BUILD_DIR}/omp_node" ] && [ -x "${BUILD_DIR}/seq_node" ]; then
    echo ""
    echo "[BUILD] SKIP_BUILD=1: reutilizando binarios existentes em ${BUILD_DIR}/"
else
    echo ""
    echo "[BUILD] Compilando versao OpenMP CPU..."
    "${COMPILER}" ${FFLAGS} "${OMP_SRC}" -o "${BUILD_DIR}/omp_node"

    echo "[BUILD] Compilando versao Sequencial..."
    # Em gfortran, comenta linhas iniciadas com '#' em copia temporaria sem alterar o arquivo original
    SEQ_COMPILE_SRC="${SEQ_SRC}"
    if [ "${COMPILER}" = "gfortran" ]; then
        SEQ_COMPILE_SRC="${BUILD_DIR}/sequential_node_gfortran.f90"
        sed 's/^[[:space:]]*#/!/' "${SEQ_SRC}" > "${SEQ_COMPILE_SRC}"
    fi
    "${COMPILER}" ${FFLAGS} "${SEQ_COMPILE_SRC}" -o "${BUILD_DIR}/seq_node"

    echo "[BUILD] Binarios prontos em ${BUILD_DIR}/"
fi

# Ajustes recomendados de OpenMP para reduzir variacao entre rodadas
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_STACKSIZE=128M
ulimit -s unlimited 2>/dev/null || true

calcula_media() {
    local pasta="$1"
    local tag="$2"
    local n_rod="$3"
    local validas=$((n_rod - 1))

    local files=()
    local r
    for r in $(seq 2 "${n_rod}"); do
        files+=("${pasta}/rodada_${r}.txt")
    done

    awk -F':' -v validas="${validas}" -v tag="${tag}" '
    / s[[:space:]]*$/ {
        k = $1
        gsub(/^[[:space:]]+|[[:space:]]+$/, "", k)
        v = $2
        gsub(/[[:space:]]*s[[:space:]]*$/, "", v)
        gsub(/^[[:space:]]+|[[:space:]]+$/, "", v)
        val = v + 0.0
        if (!(k in seen)) {
            seen[k] = 1
            order[++n] = k
        }
        sum[k] += val
        sumsq[k] += val * val
    }
    END {
        printf "=== MEDIA DAS %d RODADAS VALIDAS (%s) ===\n", validas, tag
        for (i = 1; i <= n; i++) {
            k = order[i]
            mean = sum[k] / validas
            var = (sumsq[k] / validas) - (mean * mean)
            if (var < 0) var = 0
            sd = sqrt(var)
            printf "%-42s: %12.6f s  (dp: %9.6f s)\n", k, mean, sd
        }
    }
    ' "${files[@]}" > "${pasta}/MEDIA.txt"
}

rodar_config() {
    local modo="$1"    # seq ou omp
    local escala="$2"  # 2, 4, 8
    local threads="$3" # 1 para seq, ou N para omp

    local bin arq_saida tag tail_n
    if [ "${modo}" = "seq" ]; then
        bin="${BUILD_DIR}/seq_node"
        arq_saida="familia_resultados.txt"
        tag="seq_${escala}x"
        tail_n=12
        export OMP_NUM_THREADS=1
    else
        bin="${BUILD_DIR}/omp_node"
        arq_saida="familia_resultados_onloading.txt"
        tag="omp_${escala}x_${threads}t"
        tail_n=15
        export OMP_NUM_THREADS="${threads}"
    fi

    local pasta="${OUT_DIR}/${tag}"
    mkdir -p "${pasta}"

    echo ""
    echo "--------------------------------------------------------------------"
    echo "[$(date '+%H:%M:%S')] Iniciando configuracao: ${tag} (${N_RODADAS} rodadas)"
    echo "--------------------------------------------------------------------"

    local r
    for r in $(seq 1 "${N_RODADAS}"); do
        local ckpt="${pasta}/rodada_${r}.txt"
        if [ -s "${ckpt}" ]; then
            echo "  [SKIP] Rodada ${r}/${N_RODADAS} ja concluida em ${ckpt}"
            continue
        fi

        rm -f "${WORK_DIR}/${arq_saida}" "${WORK_DIR}"/coord_disp_pd_*.txt

        local t0 t1
        t0="$(date '+%H:%M:%S')"
        (cd "${WORK_DIR}" && "${bin}" "${escala}" >/dev/null)
        t1="$(date '+%H:%M:%S')"

        if [ ! -s "${WORK_DIR}/${arq_saida}" ]; then
            echo "ERRO: ${arq_saida} nao foi gerado na rodada ${r} de ${tag}." >&2
            exit 1
        fi

        tail -n "${tail_n}" "${WORK_DIR}/${arq_saida}" > "${ckpt}"

        # Guarda 1 copia dos snapshots (750, 1000, 1250) por escala para download posterior
        local snap_dir="${OUT_DIR}/snapshots_${escala}x"
        if [ ! -f "${snap_dir}/coord_disp_pd_1250_pwc_v20.txt" ]; then
            mkdir -p "${snap_dir}"
            cp -f "${WORK_DIR}"/coord_disp_pd_*.txt "${snap_dir}/" 2>/dev/null || true
        fi

        rm -f "${WORK_DIR}/${arq_saida}" "${WORK_DIR}"/coord_disp_pd_*.txt

        local wc_line
        wc_line="$(grep 'Tempo Total do Programa' "${ckpt}" | head -n 1 || true)"
        if [ "${r}" -eq 1 ]; then
            echo "  [${t0} -> ${t1}] Rodada ${r}/${N_RODADAS} (WARM-UP ignorada): ${wc_line}"
        else
            echo "  [${t0} -> ${t1}] Rodada ${r}/${N_RODADAS} (VALIDA)          : ${wc_line}"
        fi
    done

    calcula_media "${pasta}" "${tag}" "${N_RODADAS}"
    cat "${pasta}/MEDIA.txt"
}

gerar_resumo_final() {
    local resumo="${OUT_DIR}/resumo_final_cpu.txt"
    local esc th
    {
        cat "${OUT_DIR}/hardware_info.txt"
        echo ""
        echo "=========================================================================="
        echo "TABELA COMPARATIVA (WALL-CLOCK MEDIO DE $((N_RODADAS - 1)) RODADAS VALIDAS)"
        echo "=========================================================================="
        printf "%-18s | %14s | %10s | %12s\n" "Configuracao" "Wall-clock (s)" "Speedup" "Eficiencia"
        echo "-------------------+----------------+------------+-------------"

        for esc in ${ESCALAS}; do
            local seq_media_file="${OUT_DIR}/seq_${esc}x/MEDIA.txt"
            local t_seq=""
            if [ -s "${seq_media_file}" ]; then
                t_seq="$(awk -F':' '/Tempo Total do Programa/ { sub(/s.*/, "", $2); gsub(/[^0-9.]/, "", $2); print $2; exit }' "${seq_media_file}")"
                printf "%-18s | %14.6f | %10s | %12s\n" "seq_${esc}x" "${t_seq}" "1.00x" "100.0%"
            fi

            for th in ${THREADS_LIST}; do
                local omp_media_file="${OUT_DIR}/omp_${esc}x_${th}t/MEDIA.txt"
                if [ -s "${omp_media_file}" ]; then
                    local t_omp
                    t_omp="$(awk -F':' '/Tempo Total do Programa/ { sub(/s.*/, "", $2); gsub(/[^0-9.]/, "", $2); print $2; exit }' "${omp_media_file}")"
                    if [ -n "${t_seq}" ]; then
                        awk -v cfg="omp_${esc}x_${th}t" -v ts="${t_seq}" -v to="${t_omp}" -v p="${th}" \
                            'BEGIN { sp = ts / to; eff = (sp / p) * 100.0; printf "%-18s | %14.6f | %9.2fx | %11.1f%%\n", cfg, to, sp, eff }'
                    else
                        printf "%-18s | %14.6f | %10s | %12s\n" "omp_${esc}x_${th}t" "${t_omp}" "-" "-"
                    fi
                fi
            done
            echo "-------------------+----------------+------------+-------------"
        done

        echo ""
        echo "=========================================================================="
        echo "DETALHAMENTO COMPLETO POR CONFIGURACAO"
        echo "=========================================================================="
        for esc in ${ESCALAS}; do
            if [ -s "${OUT_DIR}/seq_${esc}x/MEDIA.txt" ]; then
                echo ""
                cat "${OUT_DIR}/seq_${esc}x/MEDIA.txt"
            fi
            for th in ${THREADS_LIST}; do
                if [ -s "${OUT_DIR}/omp_${esc}x_${th}t/MEDIA.txt" ]; then
                    echo ""
                    cat "${OUT_DIR}/omp_${esc}x_${th}t/MEDIA.txt"
                fi
            done
        done
    } > "${resumo}"
}

# Execucao principal na ordem solicitada:
# 1o: Sem paralelizacao (Sequencial) -> 2x e 4x
# 2o ao 6o: OpenMP (2, 4, 8, 16, 32 threads) -> 2x e 4x em cada nivel
if [ "${RUN_SERIAL}" -eq 1 ]; then
    for esc in ${ESCALAS}; do
        rodar_config "seq" "${esc}" 1
        gerar_resumo_final
    done
fi

for th in ${THREADS_LIST}; do
    for esc in ${ESCALAS}; do
        rodar_config "omp" "${esc}" "${th}"
        gerar_resumo_final
    done
done

echo ""
echo "===================================================================="
echo "CONCLUIDO! Resumo final salvo em:"
echo "  ${OUT_DIR}/resumo_final_cpu.txt"
echo "===================================================================="
cat "${OUT_DIR}/resumo_final_cpu.txt"
