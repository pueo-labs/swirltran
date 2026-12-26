#!/usr/bin/env bash
# SwirlMark Full-Rig CPU + GPU Benchmark Runner
#
# Compiles the untouched standard Fortran 2018 swirltran source across every
# available execution target on this machine (CPU 1-Core, CPU Multi-Core, and
# GPU Offload via Fortran 2018 do concurrent) and prints a unified scoreboard.
#
# Zero source edits, zero !$omp directives, zero C/CUDA/HIP code.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

MAX_TIER=6
REPS=5
SCREENSHOT=""
JSONL_DIR=""
USER_FC="${FC:-}"
GPU_ARCH=""
CPU_ONLY=0
INSTALL_FAST=""
INSTALL_TARGET="auto"

usage() {
  cat <<'EOF'
Usage: bash tools/swirlmark.sh [options]

Runs SwirlMark across every supported execution target on this machine:
  1. CPU Single-Core  (serial Fortran 2018 baseline)
  2. CPU Multi-Core   (do concurrent host threading, when supported)
  3. GPU Offload      (do concurrent device offload on AMD ROCm or NVIDIA HPC SDK)

Options:
  --max-tier N        Highest resolution tier 1..6 (1=Retro, 4=1080p, 6=4K; default: 6)
  --reps N            Timed repetitions per tier (default: 5)
  --screenshot PATH   Save Benchmark Scorecard PNG from the fastest detected target
  --jsonl-dir DIR     Write per-target JSONL logs into DIR
  --compiler BIN      Explicit Fortran compiler (amdflang, nvfortran, flang, gfortran)
  --gpu-arch ARCH     Explicit AMD GPU arch (e.g. gfx1151, gfx1100, gfx942)
  --cpu-only          Skip GPU offload target
  --install-fast PATH Build and install a persistent fast swirltran binary to PATH (skipping sweep)
  --install-target T  Target for --install-fast: auto|gpu|cpump|cpu1t (default: auto)
  -h, --help          Show this help text
EOF
}

while [ $# -gt 0 ]; do
  case "$1" in
    --max-tier)
      MAX_TIER="${2:-}"
      shift 2
      ;;
    --reps)
      REPS="${2:-}"
      shift 2
      ;;
    --screenshot)
      SCREENSHOT="${2:-}"
      shift 2
      ;;
    --jsonl-dir)
      JSONL_DIR="${2:-}"
      shift 2
      ;;
    --compiler)
      USER_FC="${2:-}"
      shift 2
      ;;
    --gpu-arch)
      GPU_ARCH="${2:-}"
      shift 2
      ;;
    --cpu-only)
      CPU_ONLY=1
      shift
      ;;
    --install-fast)
      INSTALL_FAST="${2:-}"
      shift 2
      ;;
    --install-target)
      INSTALL_TARGET="${2:-}"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

detect_compiler() {
  if [ -n "$USER_FC" ]; then
    command -v "$USER_FC" || { echo "Compiler not found: $USER_FC" >&2; exit 1; }
    return
  fi
  for cand in /opt/rocm/bin/amdflang amdflang nvfortran ifx flang flang-22 flang-21 flang-20 flang-new gfortran; do
    if command -v "$cand" >/dev/null 2>&1; then
      command -v "$cand"
      return
    fi
  done
  echo "No supported Fortran 2018 compiler found (tried amdflang, nvfortran, ifx, flang, gfortran)." >&2
  exit 1
}

FC_BIN="$(detect_compiler)"
FC_VER_ALL="$("$FC_BIN" --version 2>&1 || true)"
FC_VER="$(printf '%s\n' "$FC_VER_ALL" | head -n 1 || true)"
FC_KIND="gfortran"
case "$FC_BIN:$FC_VER" in
  *amdflang*|*AMD*flang*|*ROCm*)
    FC_KIND="amdflang"
    ;;
  *nvfortran*|*NVIDIA*)
    FC_KIND="nvfortran"
    ;;
  *ifx*|*Intel*)
    FC_KIND="ifx"
    ;;
  *flang*|*LLVM*)
    FC_KIND="flang"
    ;;
  *)
    FC_KIND="gfortran"
    ;;
esac

# Detect GPU hardware when not disabled.
DETECTED_GPU=""
GPU_ENV_NOTE=""
if [ "$CPU_ONLY" -eq 0 ]; then
  if [ "$FC_KIND" = "amdflang" ]; then
    ROCMINFO="$(command -v rocminfo 2>/dev/null || command -v /opt/rocm/bin/rocminfo 2>/dev/null || true)"
    ROCMINFO_OUT=""
    if [ -n "$ROCMINFO" ]; then
      ROCMINFO_OUT="$("$ROCMINFO" 2>/dev/null || true)"
    fi
    if [ -n "$GPU_ARCH" ]; then
      DETECTED_GPU="$GPU_ARCH"
    elif [ -n "$ROCMINFO_OUT" ]; then
      DETECTED_GPU="$(printf '%s\n' "$ROCMINFO_OUT" | awk '/Name:[[:space:]]+gfx[0-9a-z]+/ {print $2; exit}')"
    fi
    if [ -n "$DETECTED_GPU" ] && [ -z "${OMPX_EAGER_ZERO_COPY_MAPS:-}" ]; then
      # Unified-memory APUs (e.g. Strix/Gorgon Halo gfx1151) achieve full bandwidth
      # with zero-copy OpenMP target mapping when XNACK is disabled.
      if [ -n "$ROCMINFO_OUT" ] && printf '%s\n' "$ROCMINFO_OUT" | grep -qiE "gfx115|xnack-|Unified"; then
        export OMPX_EAGER_ZERO_COPY_MAPS=1
        GPU_ENV_NOTE="OMPX_EAGER_ZERO_COPY_MAPS=1 (unified memory zero-copy)"
      fi
    fi
  elif [ "$FC_KIND" = "nvfortran" ]; then
    if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
      DETECTED_GPU="$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -n 1 | xargs || echo "NVIDIA GPU")"
    fi
  fi
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/swirlmark.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

if [ -n "$JSONL_DIR" ]; then
  mkdir -p "$JSONL_DIR"
fi

# Resolve Fortran module dependency order dynamically across src/core and src/term.
resolve_sources() {
  if command -v python3 >/dev/null 2>&1; then
    python3 - "$REPO_ROOT" <<'PY'
import pathlib, re, sys

root = pathlib.Path(sys.argv[1])
files = (
    sorted((root / "src" / "core").glob("*.f90"))
    + sorted((root / "src" / "term").glob("*.f90"))
    + sorted((root / "src" / "extras").glob("*.F90"))
    + sorted(p for p in (root / "app").glob("*.f90") if p.name.lower() != "main.f90")
)
mod_def = re.compile(r"^\s*module\s+(?!procedure\b)([a-z0-9_]+)", re.I | re.M)
mod_use = re.compile(r"^\s*use(?:\s*,\s*non_intrinsic)?\s*(?:::)?\s*([a-z0-9_]+)", re.I | re.M)

providers = {}
uses = {}
for f in files:
    txt = f.read_text(encoding="utf-8", errors="ignore")
    for m in mod_def.findall(txt):
        providers[m.lower()] = f
    uses[f] = {u.lower() for u in mod_use.findall(txt)}

visited = set()
order = []
def visit(f):
    if f in visited:
        return
    visited.add(f)
    for dep in sorted(uses[f]):
        p = providers.get(dep)
        if p is not None and p != f:
            visit(p)
    order.append(f)

for f in files:
    visit(f)

for f in order:
    print(f.as_posix())
PY
  else
    echo "python3 is required to resolve Fortran module dependencies." >&2
    exit 1
  fi
}

mapfile -t ALL_SRCS < <(resolve_sources)

# Split shared host sources from:
#   - KERNEL_SRCS: 7 zero-derived-type GPU + multi-core benchmark kernels
#   - VISUAL_MP_SRCS: interactive raymarch, VFX, Earth, MHD3D, and Sixel do concurrent modules
#     (parallelized across all host CPU cores on cpump/gpu targets for 4K gaming rigs & HPC)
#   - CLI_MAIN_SRCS: benchmark CLI runner
KERNEL_SRCS=()
VISUAL_MP_SRCS=()
CLI_MAIN_SRCS=()
for src in "${ALL_SRCS[@]}"; do
  base="$(basename "$src")"
  case "$base" in
    swirltran_fft.f90|swirltran_lbm.f90|swirltran_bench.f90|swirltran_3d.f90|swirltran_euler.f90|swirltran_euler3d.f90|swirltran_mhd.f90)
      KERNEL_SRCS+=("$src")
      ;;
    swirltran_blackhole.f90|swirltran_grayscott.f90|swirltran_sky.f90|swirltran_nightsky.f90|swirltran_ocean.f90|swirltran_flowviz.f90|swirltran_earth.f90|swirltran_mhd3d.f90|swirltran_shoreline.f90|swirltran_sphere_swe.f90|swirltran_lava.f90|swirltran_gfx.f90)
      VISUAL_MP_SRCS+=("$src")
      ;;
    swirltran_bench_cli.f90)
      CLI_MAIN_SRCS+=("$src")
      ;;
  esac
done

MOD_DIR="$WORK/mod_common"
OBJ_DIR="$WORK/obj_common"
mkdir -p "$MOD_DIR" "$OBJ_DIR"

# Compiler module-output flag differs across Fortran compilers.
mod_flag_for() {
  case "$FC_KIND" in
    gfortran)  printf '%s' "-J$1" ;;
    nvfortran|ifx) printf '%s' "-module $1" ;;
    *)         printf '%s' "-module-dir $1" ;;
  esac
}

CPU_OPT_FLAGS=("-O3")
case "$FC_KIND" in
  gfortran|amdflang|flang)
    CPU_OPT_FLAGS+=("-march=native")
    ;;
  ifx)
    CPU_OPT_FLAGS+=("-xHost")
    ;;
esac

echo "================================================================================"
echo "SWIRLMARK FULL-RIG BENCHMARK RUNNER (CPU + GPU)"
echo "compiler: ${FC_BIN} (${FC_KIND})"
echo "version:  ${FC_VER}"
if [ -n "$DETECTED_GPU" ]; then
  echo "gpu:      ${DETECTED_GPU}"
  if [ -n "$GPU_ENV_NOTE" ]; then
    echo "runtime:  ${GPU_ENV_NOTE}"
  fi
else
  echo "gpu:      none detected (or --cpu-only)"
fi
echo "ladder:   tiers 1..${MAX_TIER}, reps=${REPS}"
echo "================================================================================"

echo "[build] Compiling shared Fortran 2018 modules once..."
COMMON_OBJS=()
# shellcheck disable=SC2207
MOD_COMMON_ARGS=($(mod_flag_for "$MOD_DIR"))
for src in "${ALL_SRCS[@]}"; do
  base="$(basename "$src")"
  if [ "$base" = "swirltran_bench_cli.f90" ]; then
    continue
  fi
  stem="${base%.*}"
  obj="$OBJ_DIR/${stem}.o"
  "$FC_BIN" "${CPU_OPT_FLAGS[@]}" "${MOD_COMMON_ARGS[@]}" "-I$MOD_DIR" -c "$src" -o "$obj"
  case "$base" in
    swirltran_fft.f90|swirltran_lbm.f90|swirltran_bench.f90|swirltran_3d.f90|swirltran_euler.f90|swirltran_euler3d.f90|swirltran_mhd.f90|swirltran_blackhole.f90|swirltran_grayscott.f90|swirltran_sky.f90|swirltran_nightsky.f90|swirltran_ocean.f90|swirltran_flowviz.f90|swirltran_earth.f90|swirltran_mhd3d.f90|swirltran_shoreline.f90|swirltran_sphere_swe.f90|swirltran_lava.f90|swirltran_gfx.f90)
      rm -f "$obj"
      ;;
    *)
      COMMON_OBJS+=("$obj")
      ;;
  esac
done

build_target() {
  local tag="$1"
  local kflags="$2"
  local mflags="$3"
  local lflags="$4"
  local vflags="${5:-$mflags}"
  local tdir="$WORK/tgt_${tag}"
  mkdir -p "$tdir"
  # shellcheck disable=SC2207
  local mod_t=($(mod_flag_for "$tdir"))
  local kobjs=()
  local vobjs=()
  local mobjs=()
  local src obj
  for src in "${KERNEL_SRCS[@]}"; do
    obj="$tdir/$(basename "$src" .f90).o"
    # shellcheck disable=SC2086
    "$FC_BIN" $kflags "${mod_t[@]}" "-I$tdir" "-I$MOD_DIR" -c "$src" -o "$obj"
    kobjs+=("$obj")
  done
  for src in "${VISUAL_MP_SRCS[@]}"; do
    obj="$tdir/$(basename "$src" .f90).o"
    # shellcheck disable=SC2086
    "$FC_BIN" $vflags "${mod_t[@]}" "-I$tdir" "-I$MOD_DIR" -c "$src" -o "$obj"
    vobjs+=("$obj")
  done
  for src in "${CLI_MAIN_SRCS[@]}"; do
    obj="$tdir/$(basename "$src" .f90).o"
    # shellcheck disable=SC2086
    "$FC_BIN" $mflags "${mod_t[@]}" "-I$tdir" "-I$MOD_DIR" -c "$src" -o "$obj" || return 1
    mobjs+=("$obj")
  done
  local main_obj="$tdir/main.o"
  # shellcheck disable=SC2086
  "$FC_BIN" $mflags "${mod_t[@]}" "-I$tdir" "-I$MOD_DIR" -c "$REPO_ROOT/app/main.f90" -o "$main_obj" || return 1
  # shellcheck disable=SC2086
  "$FC_BIN" $lflags "${COMMON_OBJS[@]}" "${kobjs[@]}" "${vobjs[@]}" "${mobjs[@]}" "$main_obj" -o "$tdir/swirltran" || return 1
  printf '%s\n' "$tdir/swirltran"
}

TARGETS=()
LABELS=()
BINS=()

# 1. CPU Single-Core
if [ -z "$INSTALL_FAST" ] || [ "$INSTALL_TARGET" = "cpu1t" ] || [ "$INSTALL_TARGET" = "auto" ]; then
  if [ -z "$INSTALL_FAST" ] || [ "$INSTALL_TARGET" = "cpu1t" ] || { [ "$FC_KIND" = "gfortran" ] && [ -z "$DETECTED_GPU" ]; }; then
    echo "[build] Target 1: CPU Single-Core..."
    if ! BIN_CPU1T="$(build_target "cpu1t" "${CPU_OPT_FLAGS[*]}" "${CPU_OPT_FLAGS[*]}" "${CPU_OPT_FLAGS[*]}")"; then
      echo "CPU Single-Core build failed." >&2
      exit 1
    fi
    TARGETS+=("cpu1t")
    LABELS+=("CPU Single-Core")
    BINS+=("$BIN_CPU1T")
  fi
fi

# 2. CPU Multi-Core (Fortran 2018 do concurrent -> host threads)
MP_KFLAGS=""
MP_LFLAGS=""
case "$FC_KIND" in
  amdflang)
    MP_KFLAGS="-O3 -march=native -fopenmp -fdo-concurrent=host"
    MP_LFLAGS="-O3 -march=native -fopenmp"
    ;;
  nvfortran)
    MP_KFLAGS="-O3 -stdpar=multicore"
    MP_LFLAGS="-O3 -stdpar=multicore"
    ;;
  ifx)
    MP_KFLAGS="-O3 -xHost -qopenmp -fopenmp-target-do-concurrent"
    MP_LFLAGS="-O3 -xHost -qopenmp"
    ;;
  flang)
    OMP_LIBDIR="$(dirname "$(find /usr/lib /usr/local/lib -name 'libomp.so*' 2>/dev/null | head -n 1 || true)" 2>/dev/null || true)"
    MP_KFLAGS="-O3 -march=native -fopenmp -fdo-concurrent-to-openmp=host"
    if [ -n "$OMP_LIBDIR" ] && [ -d "$OMP_LIBDIR" ]; then
      MP_LFLAGS="-O3 -march=native -fopenmp -L${OMP_LIBDIR} -Wl,-rpath,${OMP_LIBDIR}"
    else
      MP_LFLAGS="-O3 -march=native -fopenmp"
    fi
    ;;
esac

if [ -n "$MP_KFLAGS" ] && { [ -z "$INSTALL_FAST" ] || [ "$INSTALL_TARGET" = "cpump" ] || { [ "$INSTALL_TARGET" = "auto" ] && [ -z "$DETECTED_GPU" ]; }; }; then
  echo "[build] Target 2: CPU Multi-Core (${MP_KFLAGS})..."
  if BIN_CPUMP="$(build_target "cpump" "$MP_KFLAGS" "$MP_KFLAGS" "$MP_LFLAGS" 2>"$WORK/cpump_build.err")"; then
    TARGETS+=("cpump")
    LABELS+=("CPU Multi-Core")
    BINS+=("$BIN_CPUMP")
  else
    echo "[warn] CPU Multi-Core build skipped (runtime/OpenMP flags unavailable):" >&2
    head -n 5 "$WORK/cpump_build.err" >&2 || true
  fi
fi

# 3. GPU Offload (Fortran 2018 do concurrent -> GPU device)
if [ -n "$DETECTED_GPU" ] && { [ -z "$INSTALL_FAST" ] || [ "$INSTALL_TARGET" = "gpu" ] || [ "$INSTALL_TARGET" = "auto" ]; }; then
  GPU_KFLAGS=""
  GPU_MFLAGS=""
  GPU_LFLAGS=""
  if [ "$FC_KIND" = "amdflang" ]; then
    GPU_KFLAGS="-O3 -fopenmp --offload-arch=${DETECTED_GPU} -fdo-concurrent=device -fopenmp-offload-mandatory"
    GPU_MFLAGS="-O3 -fopenmp --offload-arch=${DETECTED_GPU}"
    GPU_LFLAGS="-O3 -fopenmp --offload-arch=${DETECTED_GPU}"
  elif [ "$FC_KIND" = "nvfortran" ]; then
    GPU_KFLAGS="-O3 -stdpar=gpu"
    GPU_MFLAGS="-O3 -stdpar=gpu"
    GPU_LFLAGS="-O3 -stdpar=gpu"
  fi
  if [ -n "$GPU_KFLAGS" ]; then
    echo "[build] Target 3: GPU Offload (${DETECTED_GPU})..."
    if BIN_GPU="$(build_target "gpu" "$GPU_KFLAGS" "$GPU_MFLAGS" "$GPU_LFLAGS" "${MP_KFLAGS:-$GPU_MFLAGS}" 2>"$WORK/gpu_build.err")"; then
      TARGETS+=("gpu")
      LABELS+=("GPU Offload (${DETECTED_GPU})")
      BINS+=("$BIN_GPU")
    else
      echo "[warn] GPU Offload build failed:" >&2
      head -n 10 "$WORK/gpu_build.err" >&2 || true
    fi
  fi
fi

if [ -n "$INSTALL_FAST" ]; then
  if [ "${#BINS[@]}" -eq 0 ]; then
    echo "Failed to build requested --install-target ${INSTALL_TARGET}." >&2
    exit 1
  fi
  FAST_IDX=$((${#BINS[@]} - 1))
  mkdir -p "$(dirname "$INSTALL_FAST")"
  cp -f "${BINS[$FAST_IDX]}" "$INSTALL_FAST"
  chmod +x "$INSTALL_FAST"
  echo "Installed fast swirltran binary (${LABELS[$FAST_IDX]}): ${INSTALL_FAST}"
  "$INSTALL_FAST" --version
  exit 0
fi

NTGT="${#TARGETS[@]}"
SCORES=()
TRIADS=()
VERDICTS=()
LBM3D_RATES=()
EULER_RATES=()
EULER3D_RATES=()
MHD_RATES=()
FFT_RATES=()

for idx in "${!TARGETS[@]}"; do
  tag="${TARGETS[$idx]}"
  lbl="${LABELS[$idx]}"
  bin="${BINS[$idx]}"
  log="$WORK/run_${tag}.log"
  log3d="$WORK/run3d_${tag}.log"
  loge="$WORK/runeuler_${tag}.log"
  loge3="$WORK/runeuler3d_${tag}.log"
  logm="$WORK/runmhd_${tag}.log"
  logf="$WORK/runfft_${tag}.log"

  run_args=("swirlmark" "--max-tier" "$MAX_TIER" "--reps" "$REPS")
  # Avoid repeating CPU 1T baseline on every target unless this is the final
  # screenshot target that displays the live CPU speedup badge on the PNG card.
  if [ "$idx" -eq $((NTGT - 1)) ] && [ -n "$SCREENSHOT" ]; then
    run_args+=("--screenshot" "$SCREENSHOT")
  elif [ "$tag" != "cpu1t" ]; then
    run_args+=("--no-compare-cpu")
  fi
  if [ -n "$JSONL_DIR" ]; then
    run_args+=("--jsonl" "${JSONL_DIR}/swirlmark_${tag}.jsonl")
  fi

  echo ""
  echo ">>> Running ${lbl} ..."
  "$bin" "${run_args[@]}" | tee "$log"

  b3d_args=("bench" "3d" "--size" "128x128" "--steps" "8" "--reps" "$REPS")
  be_args=("bench" "euler" "--size" "512x512" "--steps" "10" "--reps" "$REPS")
  be3_args=("bench" "euler3d" "--size" "96x96" "--steps" "6" "--reps" "$REPS")
  bm_args=("bench" "mhd" "--size" "512x512" "--steps" "10" "--reps" "$REPS")
  bf_args=("bench" "fft" "--size" "1024x1024" "--steps" "20" "--reps" "$REPS")
  if [ -n "$JSONL_DIR" ]; then
    b3d_args+=("--jsonl" "${JSONL_DIR}/bench3d_${tag}.jsonl")
    be_args+=("--jsonl" "${JSONL_DIR}/bencheuler_${tag}.jsonl")
    be3_args+=("--jsonl" "${JSONL_DIR}/bencheuler3d_${tag}.jsonl")
    bm_args+=("--jsonl" "${JSONL_DIR}/benchmhd_${tag}.jsonl")
    bf_args+=("--jsonl" "${JSONL_DIR}/benchfft_${tag}.jsonl")
  fi
  "$bin" "${b3d_args[@]}" | tee "$log3d"
  "$bin" "${be_args[@]}" | tee "$loge"
  "$bin" "${be3_args[@]}" | tee "$loge3"
  "$bin" "${bm_args[@]}" | tee "$logm"
  "$bin" "${bf_args[@]}" | tee "$logf"

  sc="$(awk '/^SWIRLMARK SCORE:/ {print $3; exit}' "$log" || echo "0")"
  tr="$(awk '/^STREAM triad \(target\):/ {print $4; exit}' "$log" || echo "0.0")"
  vd="$(sed -n 's/^SWIRLMARK SCORE: *[0-9]* *| *VERDICT: *//p; s/^SWIRLMARK SCORE: *[0-9]* *(\([^)]*\)).*/\1/p' "$log" | head -n 1)"
  r3d="$(awk '/^result:/ {print $2; exit}' "$log3d" || echo "0.0")"
  reu="$(awk '/^result:/ {print $2; exit}' "$loge" || echo "0.0")"
  re3="$(awk '/^result:/ {print $2; exit}' "$loge3" || echo "0.0")"
  rmh="$(awk '/^result:/ {print $2; exit}' "$logm" || echo "0.0")"
  rff="$(awk '/^result:/ {print $2; exit}' "$logf" || echo "0.0")"
  SCORES+=("${sc:-0}")
  TRIADS+=("${tr:-0.0}")
  VERDICTS+=("${vd:-UNKNOWN}")
  LBM3D_RATES+=("${r3d:-0.0}")
  EULER_RATES+=("${reu:-0.0}")
  EULER3D_RATES+=("${re3:-0.0}")
  MHD_RATES+=("${rmh:-0.0}")
  FFT_RATES+=("${rff:-0.0}")
done

BASE_SCORE="${SCORES[0]:-1}"
if [ "$BASE_SCORE" -lt 1 ] 2>/dev/null; then
  BASE_SCORE=1
fi

echo ""
echo "================================================================================"
echo "SWIRLMARK 7-ARCHETYPE RIG SUMMARY (MAC+LBM + 3D + EULER2D/3D + MHD + FFT)"
echo "--------------------------------------------------------------------------------"
printf "%-20s %8s %7s %7s %9s %9s %9s %9s %9s  %s\n" \
  "Target" "Triad" "Score" "Speedup" "3D 128^3" "Euler2D" "Euler3D" "MHD 512" "FFT 1024" "Verdict"
for idx in "${!TARGETS[@]}"; do
  spd="$(awk -v s="${SCORES[$idx]}" -v b="$BASE_SCORE" 'BEGIN { printf "%.2fx", (b > 0 ? s / b : 1.0) }')"
  printf "%-20s %5s GB %7s %7s %6s ML %6s MC %6s MC %6s MC %6s GF  %s\n" \
    "${LABELS[$idx]}" "${TRIADS[$idx]}" "${SCORES[$idx]}" "$spd" \
    "${LBM3D_RATES[$idx]}" "${EULER_RATES[$idx]}" "${EULER3D_RATES[$idx]}" "${MHD_RATES[$idx]}" "${FFT_RATES[$idx]}" "${VERDICTS[$idx]}"
done
echo "================================================================================"
if [ -n "$SCREENSHOT" ]; then
  echo "Saved top-target scorecard PNG: ${SCREENSHOT}"
fi
