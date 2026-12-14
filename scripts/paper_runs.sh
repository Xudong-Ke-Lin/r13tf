#!/usr/bin/env bash
# r13tf command lines for the calculations reported in the paper.
# Each case is a deck in inputs/ plus key=value overrides.
#
#   scripts/paper_runs.sh list               print every case with its command
#   scripts/paper_runs.sh run CASE [CASE...]  run cases (shell patterns allowed,
#                                             for example 'landau_r13_*')
#
# Environment: BUILD (directory with r13tf1d and r13tf2d, default build),
# OUT (output directory, default paper_runs), OMP_NUM_THREADS for 2D runs.
# Output of case NAME goes to $OUT/NAME/plt*, its log to $OUT/NAME.log.
# The exit status is 1 if any case failed.
#
# A few cases continue from a plotfile of another case at a given time
# (amr.restart_from_plotfile), as the paper's calculations continued from a
# checkpoint. Pass the parent before its continuation on the command line.
# Within each shell pattern, matching cases run in the order listed here.
#
# Some calculations break down, as reported in the paper (for example the Grad
# closure in Brio-Wu and in the stronger shock tubes). r13tf then stops at the
# first non-finite value with a message, and the case is reported as failed.
#
# Run times on two cores, as a guide: Landau 4 to 15 s, shock tubes about
# 20 min, Brio-Wu 5M and 10M about 10 min, Brio-Wu 13-moment about two days
# (the time step is set by c and the electron regularisation is sub-cycled
# thousands of times per step), GEM 512x256 to t = 10 about 5 h. On eight
# threads, GEM 512x256 to t = 10 took 1.9 h and LHDI 256x512 to t = 7.75 took 15 h.

set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${BUILD:-$ROOT/build}
OUT=${OUT:-paper_runs}
IN=$ROOT/inputs

# Grad and Pearson two-fluid runs: the same decks with the closure changed and
# swi.useSourceSubCycling = 0 (swi.useHeatFlux = 0, sim.solveResistiveTerms = 0),
# since these closures have no diffusive terms to sub-cycle.
UNREG=${UNREG:-swi.useSourceSubCycling=0}

NAMES=()
DIMS=()
DECKS=()
OVERRIDES=()
FROM=()
add() {   # add NAME DIM DECK [overrides...]
    local name=$1 dim=$2 deck=$3
    shift 3
    NAMES+=("$name"); DIMS+=("$dim"); DECKS+=("$deck"); OVERRIDES+=("$*"); FROM+=("")
}
add_from() {   # add_from NAME DIM DECK BASECASE TIME [overrides...]: continue BASECASE from t = TIME
    local name=$1 dim=$2 deck=$3 base=$4 t=$5
    shift 5
    NAMES+=("$name"); DIMS+=("$dim"); DECKS+=("$deck"); OVERRIDES+=("$*"); FROM+=("$base:$t")
}

# ---------------------------------------------------------------------------
# 4.1 Landau damping (1D electrons, Poisson). Domain [0, 2 pi/k], N = 256.
klist=(0.30 0.35 0.40 0.45 0.50)
klen() { python3 -c "import math; print(repr(2*math.pi/$1))"; }
for k in "${klist[@]}"; do
    tag=k${k#0.}
    L=$(klen "$k")
    geo="sim.k=$k geometry.prob_hi=\"$L 1.0 1.0\""
    # R13, nu scaled by a = sim.regNuFactor (nu = a nu_ee, no floor)
    for a in 0.125 0.25 0.5 0.6666666666666666 1 2 10; do
        atag=$(echo "$a" | sed 's/0\.6666666666666666/0p667/; s/\./p/')
        add "landau_r13_${tag}_nu${atag}" 1 LandauDampingk3 "$geo sim.regNuFactor=$a"
    done
    add "landau_grad_${tag}" 1 LandauDampingk3 "$geo swi.closure=None"
    add "landau_pearson_${tag}" 1 LandauDampingk3 "$geo swi.closure=Pearson"
    # 10-moment, trace-free Landau-fluid closure, k0 = sim.kappa
    tf10="mat.diffuseProblem=Electron10MePoisson swi.closure=None swi.useHeatFlux=1 sim.solveResistiveTerms=1 swi.landauVariant=trace_free"
    for k0 in 0.1 0.339 1 "$k"; do
        k0tag=$(echo "$k0" | sed 's/\./p/')
        [ "$k0" = "$k" ] && k0tag=eqk
        add "landau_10m_${tag}_kappa${k0tag}" 1 LandauDampingk3 "$geo $tf10 sim.kappa=$k0"
    done
done
# Grid study, R13 at k = 0.5
for n in 128 512 1024; do
    add "landau_r13_k50_n$n" 1 LandauDampingk3 "sim.k=0.50 geometry.prob_hi=\"$(klen 0.5) 1.0 1.0\" amr.n_cell=\"$n 256 1600\""
done

# ---------------------------------------------------------------------------
# 4.2 Neutral-gas shock tubes (1D, BGK collisions at nu = 200 n). Three
# settings: C_CFL 0.4 with alpha 2, 0.1 with alpha 8, 0.1 with alpha 2 (figure).
for m in M140 M207 M338; do
    for cl in r13:GradReg grad:None; do
        cname=${cl%%:*}
        closure=${cl#*:}
        add "shock_${cname}_${m}_c04a2" 1 "ShockTube$m" "swi.closure=$closure adv.cfl=0.4 mat.forceAlpha=2"
        add "shock_${cname}_${m}_c01a8" 1 "ShockTube$m" "swi.closure=$closure adv.cfl=0.1 mat.forceAlpha=8"
        add "shock_${cname}_${m}_c01a2" 1 "ShockTube$m" "swi.closure=$closure adv.cfl=0.1 mat.forceAlpha=2"
    done
done
# Grid check on 12 800 cells: R13 at Mach 3.38 and Grad at Mach 2.07
add "shock_r13_M338_c01a2_n12800" 1 ShockTubeM338 "swi.closure=GradReg adv.cfl=0.1 mat.forceAlpha=2 amr.n_cell=\"12800 4 1\""
add "shock_grad_M207_c01a2_n12800" 1 ShockTubeM207 "swi.closure=None adv.cfl=0.1 mat.forceAlpha=2 amr.n_cell=\"12800 4 1\""

# ---------------------------------------------------------------------------
# 4.3 Brio-Wu (1D). RI10 (delta_i = 0.1) is sim.chargeToMassRatio = 10.
for deck in BrioWuAbgrall:bw BrioWuAbgrallM100:bwm100; do
    d=${deck%%:*}
    p=${deck#*:}
    for ri in 1 10; do
        add "${p}_r13_ri$ri" 1 "$d" "sim.chargeToMassRatio=$ri"
        add "${p}_pearson_ri$ri" 1 "$d" "sim.chargeToMassRatio=$ri swi.closure=Pearson $UNREG"
        add "${p}_grad_ri$ri" 1 "$d" "sim.chargeToMassRatio=$ri swi.closure=Grad $UNREG"
        add "${p}_5m_ri$ri" 1 "$d" "sim.chargeToMassRatio=$ri mat.sharpProblem=TwoFluidPlasma"
        # 10-moment with zero heat flux, compared at m_i/m_e = 1836 only
        if [ "$p" = bw ]; then
            add "${p}_10m_ri$ri" 1 "$d" "sim.chargeToMassRatio=$ri mat.sharpProblem=TwoFluid10MPlasma"
        fi
    done
done
# Regularisation-rate scan, m_i/m_e = 1836, delta_i = 1
add bw_r13_ri1_a0p5 1 BrioWuAbgrall "sim.regNuFactor=0.5"
add bw_r13_ri1_a2 1 BrioWuAbgrall "sim.regNuFactor=2"
add bw_r13_ri1_f5 1 BrioWuAbgrall "sim.regNuFloor=5"
add bw_r13_ri1_f20 1 BrioWuAbgrall "sim.regNuFloor=20"

# ---------------------------------------------------------------------------
# 4.4 GEM reconnection (2D, 512x256), to t = 25.
gem="adv.stop_time=25"
add gem_r13 2 HarrisReconnection "$gem"
# R13 with the first-order fallback, continued from the base run at t = 20.
# The fallback first acts at t = 20.45.
add_from gem_r13_mood 2 HarrisReconnection gem_r13 20 "$gem sim.moodFallback=1 sim.moodLambdaMin=0.3"
# Electromagnetic source update sub-cycled four times per half step, from t = 0,
# with the same fallback as gem_r13_mood switched on throughout. The fallback
# first acts at t = 20.67.
add gem_r13_emsub4 2 HarrisReconnection "$gem sim.emSourceSubSteps=4 sim.moodFallback=1 sim.moodLambdaMin=0.3"
add gem_grad 2 HarrisReconnection "$gem swi.closure=Grad $UNREG"
add gem_pearson 2 HarrisReconnection "$gem swi.closure=Pearson $UNREG"
add gem_10m 2 HarrisReconnection "$gem mat.sharpProblem=TwoFluid10MPlasma swi.useHeatFlux=1 sim.solveResistiveTerms=1"
# Regularisation-rate scan. Each variant is continued from its own output at
# t = 15 with the same fallback as gem_r13_mood, as in the paper's figure.
for v in a0p5:sim.regNuFactor=0.5 a2:sim.regNuFactor=2 f5:sim.regNuFloor=5 f20:sim.regNuFloor=20; do
    vtag=${v%%:*}
    vset=${v#*:}
    add "gem_r13_$vtag" 2 HarrisReconnection "$gem $vset"
    add_from "gem_r13_${vtag}_mood" 2 HarrisReconnection "gem_r13_$vtag" 15 "$gem $vset sim.moodFallback=1 sim.moodLambdaMin=0.3"
done
add gem_r13_n256x128 2 HarrisReconnection "$gem amr.n_cell=\"256 128 100\""
# 1024x512 without the fallback breaks down at about t = 19.7. The fallback
# run continues it from t = 17.5. The fallback first acts at t = 18.09.
add gem_r13_n1024x512 2 HarrisReconnection "$gem amr.n_cell=\"1024 512 100\""
add_from gem_r13_mood_n1024x512 2 HarrisReconnection gem_r13_n1024x512 17.5 "$gem amr.n_cell=\"1024 512 100\" sim.moodFallback=1 sim.moodLambdaMin=0.3"

# ---------------------------------------------------------------------------
# 4.5 LHDI (2D, 256x512), to t = 7.75.
lhdi="adv.stop_time=7.75"
add lhdi_r13 2 LHDIes "$lhdi"
add lhdi_grad 2 LHDIes "$lhdi swi.closure=Grad $UNREG"
add lhdi_pearson 2 LHDIes "$lhdi swi.closure=Pearson $UNREG"
add lhdi_r13_a0p5 2 LHDIes "$lhdi sim.regNuFactor=0.5"
add lhdi_r13_a2 2 LHDIes "$lhdi sim.regNuFactor=2"
add lhdi_r13_f5 2 LHDIes "$lhdi sim.regNuFloor=5"
add lhdi_r13_f20 2 LHDIes "$lhdi sim.regNuFloor=20"
add lhdi_r13_n128x256 2 LHDIes "$lhdi amr.n_cell=\"128 256 100\""
# The 512x1024 run and the time-step study use the wall-consistent projection
# (sim.projWallConsistent = 1). With the default projection the time-step runs
# at C_CFL = 0.4 and 0.2 fail early. The time-step study has alpha*C_CFL = 4
# (alpha*dt fixed).
wall="sim.projWallConsistent=1"
add lhdi_r13_n512x1024 2 LHDIes "$lhdi amr.n_cell=\"512 1024 100\" $wall"
add lhdi_r13_c08a5_wall 2 LHDIes "$lhdi adv.cfl=0.8 mat.forceAlpha=5 $wall"
add lhdi_r13_c04a10_wall 2 LHDIes "$lhdi adv.cfl=0.4 mat.forceAlpha=10 $wall"
add lhdi_r13_c02a20_wall 2 LHDIes "$lhdi adv.cfl=0.2 mat.forceAlpha=20 $wall"

# ---------------------------------------------------------------------------
# Time stored in the Header of plotfile directory P.
plot_time() {
    awk 'NR == 2 { n = $1 } NR == n + 4 { print; exit }' "$1/Header"
}

# Plotfile of run directory DIR with the smallest time >= T.
plotfile_at() {
    local dir=$1 t=$2 h p time best="" bestTime=""
    for h in "$dir"/plt*/Header; do
        [ -f "$h" ] || continue
        p=${h%/Header}
        time=$(plot_time "$p")
        if awk -v a="$time" -v b="$t" 'BEGIN { exit !(a >= b - 1e-9 * (b > 1 ? b : 1)) }'; then
            if [ -z "$best" ] || awk -v a="$time" -v b="$bestTime" 'BEGIN { exit !(a < b) }'; then
                best=$p
                bestTime=$time
            fi
        fi
    done
    [ -n "$best" ] || return 1
    printf '%s\n' "$best"
}

# Time step of the step that wrote plotfile P, from the run log LOG
# (the "step ... dt = ..." line before "wrote P").
plot_dt() {
    local p=$1 log=$2
    [ -f "$log" ] || return 1
    P=$p awk '
        BEGIN { p = ENVIRON["P"] }
        $1 == "step" { for (k = 1; k < NF; ++k) if ($k == "dt") dt = $(k + 2) }
        /^ *wrote / { w = $0; sub(/^ *wrote /, "", w); if (w == p) found = dt }
        END { if (found == "") exit 1; print found }' "$log"
}

# Plotfile of BASE at which a case continues from time T. It must be the
# output of the step that crossed T, so it lies less than one time step after T.
restart_plotfile() {
    local base=$1 t=$2 plt tsel dtsel
    plt=$(plotfile_at "$OUT/$base" "$t") || {
        echo "   no plotfile of $base at t >= $t in $OUT/$base, run $base first" >&2
        return 1
    }
    tsel=$(plot_time "$plt")
    dtsel=$(plot_dt "$plt" "$OUT/$base.log") || {
        echo "   cannot check $plt: no step line for it in $OUT/$base.log" >&2
        return 1
    }
    if ! awk -v a="$tsel" -v b="$t" -v d="$dtsel" 'BEGIN { exit !(a - b <= d * (1 + 1e-9)) }'; then
        echo "   requested t = $t, but the first plotfile of $base after it, $plt, is at t = $tsel," >&2
        echo "   more than one time step (dt = $dtsel) later. Rerun $base with its plotfiles." >&2
        return 1
    fi
    echo "   continuing from $plt at t = $tsel (requested $t)" >&2
    printf '%s\n' "$plt"
}

# Command of case i as an argument array in CMD. Paths are passed as quoted
# values, so that directories with spaces work.
build_cmd() {
    local i=$1 base t plt
    local -a ov=()
    NOTE=""
    eval "ov=(${OVERRIDES[$i]})"
    CMD=("$BUILD/r13tf${DIMS[$i]}d" "$IN/${DECKS[$i]}" "${ov[@]}")
    if [ -n "${FROM[$i]}" ]; then
        base=${FROM[$i]%%:*}
        t=${FROM[$i]#*:}
        if [ "${2:-}" = list ]; then
            NOTE=" amr.restart_from_plotfile=\"<plotfile of $base at t >= $t>\""
        else
            plt=$(restart_plotfile "$base" "$t") || return 1
            CMD+=("amr.restart_from_plotfile=\"$plt\"")
        fi
    fi
    CMD+=("amr.plot_file=\"$OUT/${NAMES[$i]}/plt\"")
}

case "${1:-list}" in
    list)
        for i in "${!NAMES[@]}"; do
            build_cmd "$i" list
            printf '%s\n   ' "${NAMES[$i]}"
            printf ' %q' "${CMD[@]}"
            printf '%s\n' "$NOTE"
        done
        ;;
    run)
        shift
        [ $# -gt 0 ] || { echo "usage: $0 run CASE [CASE...]"; exit 1; }
        mkdir -p "$OUT"
        found=0
        failed=()
        for pat in "$@"; do
            for i in "${!NAMES[@]}"; do
                # shellcheck disable=SC2053
                [[ ${NAMES[$i]} == $pat ]] || continue
                found=1
                name=${NAMES[$i]}
                log="$OUT/$name.log"
                echo "== $name"
                rm -f "$log"
                if build_cmd "$i" && "${CMD[@]}" > "$log" 2>&1; then
                    tail -n 1 "$log"
                elif [ -f "$log" ]; then
                    echo "   failed, see $log"
                    tail -n 1 "$log" | sed 's/^/   /'
                    failed+=("$name")
                else
                    echo "   failed"
                    failed+=("$name")
                fi
            done
        done
        [ $found -eq 1 ] || { echo "no case matches $*"; exit 1; }
        if [ ${#failed[@]} -gt 0 ]; then
            echo "${#failed[@]} case(s) failed: ${failed[*]}"
            exit 1
        fi
        ;;
    *)
        echo "usage: $0 list | run CASE [CASE...]"
        exit 1
        ;;
esac
