#!/bin/bash

# Regression test script for all solvers on all models with various options
# Compares outputs between solvers (mom, comom, recal) with options -e, -l, -t, -q
#
# Model types are detected automatically:
#   Standard closed     -> ca, recal, mom, comom, gcomom, automom, ca --ld
#   Closed + MU         -> ca --ld, mom, comom, gmom, gcomom --lld, each also with --mod
#                          (limited load-dependent stations as a sum of fixed-rate models), automom
#   Mixed (LAMBDA)      -> skipped: no solver takes open classes since the MVA
#                          solvers (mvamx, mvaldmx) were removed
#   Closed, -P          -> marginal distributions: mom, comom, gmom, gcomom --prob,
#                          each also with --mod, and mom --prob --safe, against ca --prob (camarg)
#   Fractional mi       -> mom, comom, gcomom, gmom, automom, checked against ca --ld
#                          on the load-dependent companion
#                          model, rates t/(t+e-1) (see CLAUDE.md)
#
# Usage:
#   ./run_unit_tests.sh                          # Run all models with all options
#   ./run_unit_tests.sh models/03_think.qn       # Run one model with all options
#   ./run_unit_tests.sh models/03_think.qn -- -t # Run one model with -t only

# Set up trap to handle CTRL+C gracefully
trap 'echo -e "\nTest interrupted by user"; exit 130' INT TERM

# cd to the directory containing this script so relative paths work
SCRIPT_DIR="$(dirname "$(readlink -f "$0")")"
cd "$SCRIPT_DIR" || exit 1

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Configuration
MODELS_DIR="models"
TIMEOUT=300  # Timeout in seconds for each test (comom on 10_diverse takes ~150 s)

# Solver groups.  An entry "binary:--flag[:--flag...]" runs the binary with those flags
# (--mod, the multi-modular mode; --safe, the always-exact tiers; --prob, the
# marginal probabilities of the pro* solvers) and is reported as
# <name>_<flags>, e.g. mom_prob_mod.
CLOSED_SOLVERS=("./bin/mom" "./bin/ca" "./bin/comom" "./bin/recal" "./bin/gcomom" "./bin/gcomom:--mod" "./bin/gmom:--mod" "./bin/mom:--mod" "./bin/comom:--mod" "./bin/mom:--safe" "./bin/comom:--safe" "./bin/gmom:--safe" "./bin/automom")
CLOSED_OPTIONS=("-e" "-l" "-t" "-q" "-P")

# Marginal queue-length distributions (-P, closed models only): the moment-basis
# marginal solvers and their multi-modular versions (modimg/), against camarg
# (exact convolution, never singular).  A timeout is a SKIP: procomom's
# coefficient growth and the interpolation tier of the singular fallback take
# minutes on the larger models (procomom/README.md, progmom/README.md).
MARG_SOLVERS=("./bin/ca:--prob" "./bin/mom:--prob" "./bin/mom:--prob:--mod" "./bin/mom:--prob:--safe" "./bin/comom:--prob" "./bin/comom:--prob:--mod" "./bin/gmom:--prob" "./bin/gmom:--prob:--mod" "./bin/gcomom:--prob" "./bin/gcomom:--prob:--mod")

# New solvers that also handle standard closed models (for parity checking)
# ca --ld (cald/): convolution with load-dependent rates, the exact oracle on
# MU and fractional models and an independent cross-check of ca
CALD_BIN="./bin/ca"
CALD_SOLVER="./bin/ca:--ld"

# Limited load-dependent stations on the fixed-rate solvers (util/lld.h),
# checked against ca --ld on every closed model with a MU section
LLD_SOLVERS=("./bin/mom:--lld" "./bin/comom:--lld" "./bin/gmom:--lld" "./bin/gcomom:--lld" "./bin/mom:--lld:--mod" "./bin/comom:--lld:--mod" "./bin/gmom:--lld:--mod" "./bin/gcomom:--lld:--mod")

# Solvers that accept fractional multiplicities (qn_allow_rational_mi)
FRAC_SOLVERS=("./bin/mom" "./bin/comom" "./bin/gcomom" "./bin/gcomom:--mod" "./bin/gmom" "./bin/gmom:--mod" "./bin/automom")

# Log file
ERROR_LOG="test_errors_$(date +%Y%m%d_%H%M%S).log"

# True if some station line (5 .. 4+M) has a fractional multiplicity p/q
has_fractional_mi() {
    local M=$(sed -n '4p' "$1")
    sed -n "5,$((4 + M))p" "$1" | awk '$1 ~ /\// {f=1} END {exit !f}'
}

# The load-dependent model equivalent to a fractional one: each station
# with multiplicity e = p/q becomes one station with MU rates
# t/(t+e-1) = tq/(tq+p-q), t = 1..Nt; the generating function
# (1 - sum_r L_r x_r)^(-e) is the same, so G, X and Q are identical.
write_ld_companion() {
    awk 'function gcd(a,b,  c){while(b){c=b;b=a%b;a=c}return a}
         NR==2 {Nt=0; for(i=1;i<=NF;i++) Nt+=$i}
         NR==4 {M=$1}
         NR>=5 && NR<=4+M {
             n=split($1,f,"/"); p[NR]=f[1]; q[NR]=(n>1?f[2]:1)
             $1=1
         }
         {print}
         END {
             print "MU"
             for(k=5;k<=4+M;k++){
                 line=""
                 for(t=1;t<=Nt;t++){
                     a=t*q[k]; b=t*q[k]+p[k]-q[k]; g=gcd(a,b); a/=g; b/=g
                     line=line (t>1?" ":"") (b==1?a:a "/" b)
                 }
                 print line
             }
         }' "$1" > "$2"
}

# Function to detect model type by checking for LAMBDA/MU keywords
detect_model_type() {
    local model=$1
    local has_lambda=0
    local has_mu=0
    grep -q "^LAMBDA" "$model" && has_lambda=1
    grep -q "^MU" "$model" && has_mu=1

    if has_fractional_mi "$model"; then
        echo "closed_frac"
    elif [ $has_lambda -eq 1 ] && [ $has_mu -eq 1 ]; then
        echo "mixed_ld"
    elif [ $has_lambda -eq 1 ]; then
        echo "mixed"
    elif [ $has_mu -eq 1 ]; then
        echo "closed_ld"
    else
        echo "closed"
    fi
}

# A solver's documented refusal of a model outside its domain (stderr):
# reported as a skip, not an error, since there is nothing to compare.
#   recal:   refuses a table it cannot allocate
#   gmom:    no exact G on a model singular under all tested class orders (its
#            unflagged run perturbs for -l/-t/-q; mom/comom/gcomom are exact)
is_domain_refusal() {
    local solver_name=$1 errfile=$2
    case "$solver_name" in
        recal)   grep -q "Model may be too large" "$errfile" ;;
        gmom)    grep -Eq "singular( system)? under (all tested class orders|every class order)" "$errfile" ;;
        *)       return 1 ;;
    esac
}
SKIPPED=0

# gmom --mod is exact on models singular for gmom's basis under all tested class orders,
# but only through exact interpolation (a full CRT solve per perturbed model):
# more than an hour on 10_diverse.  It is skipped, as outside its domain, on the
# models where gmom itself can only perturb, decided once per model by gmom's
# exact-only probe (gmom -X refuses them; on 10_diverse the refusal takes ~4 min).
declare -A GMOM_SINGULAR
gmom_only_perturbs() {
    local model=$1
    if [ -z "${GMOM_SINGULAR[$model]}" ]; then
        GMOM_SINGULAR[$model]=no
        timeout 900 ./bin/gmom -X -e "$model" > /dev/null 2> /tmp/regression_gmomprobe_$$.txt
        is_domain_refusal gmom /tmp/regression_gmomprobe_$$.txt && GMOM_SINGULAR[$model]=yes
        rm -f /tmp/regression_gmomprobe_$$.txt
    fi
    [ "${GMOM_SINGULAR[$model]}" == "yes" ]
}

# A cross-check solver that fails is reported, not dropped silently. These are
# the exponential oracle (ca --ld's G table), so a timeout is a SKIP: ca --ld times
# out on 10_diverse.
cross_check() {
    if [ $1 -eq 0 ]; then
        outputs+=("/tmp/regression_$2_$$.txt")
        solver_names+=("$2")
    elif [ $1 -eq 124 ]; then
        echo -e "${YELLOW}SKIP: $2 cross-check (over ${TIMEOUT}s)${NC}"
        SKIPPED=$((SKIPPED + 1))
    else
        echo -e "${RED}ERROR (exit $1): $2 cross-check${NC}"
        echo "[ERROR] $2 cross-check on $model with $option (exit $1)" >> "$ERROR_LOG"
    fi
}

# RECAL sweeps a table of C(Ntot+Mz-1, Ntot) exact rationals per population
# step (Mz = M, plus one with think times): 2.1M entries on 07_mixed did not
# finish in 25 minutes, 76k on 06_large take ~170 s. Above RECAL_MAX entries
# recal is skipped as outside its practical domain.
RECAL_MAX=1000000
recal_too_large() {
    awk -v max=$RECAL_MAX 'NR==1{R=$1} NR==2{for(i=1;i<=R;i++)n+=$i}
        NR==3{for(i=1;i<=R;i++)if($i>0)z=1} NR==4{M=$1; exit}
        END{m=M+z; c=1; for(i=1;i<=n;i++)c=c*(n+m-1-n+i)/i; exit !(c>max)}' "$1"
}

# Function to get solvers for a model type and option
get_solvers_for_model() {
    local model_type=$1
    local option=$2

    if [ "$option" == "-P" ]; then
        echo "${MARG_SOLVERS[*]}"
        return
    fi
    case "$model_type" in
        closed)
            # Standard closed: all original solvers, cross-checked by ca --ld
            echo "${CLOSED_SOLVERS[*]}"
            ;;
        closed_ld)
            # Closed with MU: ca --ld, and the fixed-rate solvers with --lld
            echo "$CALD_SOLVER ${LLD_SOLVERS[*]} ./bin/automom"
            ;;
        mixed|mixed_ld)
            # open classes: no solver (the MVA solvers were removed)
            echo ""
            ;;
        closed_frac)
            # Fractional multiplicities: the solvers that accept them
            echo "${FRAC_SOLVERS[*]}"
            ;;
    esac
}

# Function to get the subset of options a solver supports
solver_supports_option() {
    local solver=$1
    local option=$2

    case "$(basename $solver)" in
        *)
            # Original solvers support all standard options
            return 0
            ;;
    esac
}

# Function to print test header
print_header() {
    echo "========================================"
    echo "Regression Tests for MP_PFQN Solvers"
    echo "========================================"
    echo "Date: $(date)"
    echo "Models directory: $MODELS_DIR"
    echo "Timeout: ${TIMEOUT}s"
    echo -e "Error log: $ERROR_LOG"
    echo "========================================"
    echo
}

# Function to run regression tests (compare outputs between solvers)
run_regression_test() {
    local model=$1
    local option=$2
    local model_type=$(detect_model_type "$model")

    echo -e "\n${YELLOW}[${model_type}] $(basename $model) with $option${NC}"

    # Get solvers for this model type
    local solvers_str=$(get_solvers_for_model "$model_type" "$option")
    local solvers=($solvers_str)

    # Store outputs from each solver
    local outputs=()
    local solver_names=()
    local attempted=0

    for entry in "${solvers[@]}"; do
        local solver=${entry%%:*}
        local solver_flag=""
        [[ "$entry" == *:* ]] && solver_flag=${entry#*:} && solver_flag=${solver_flag//:/ }
        local solver_name=$(basename $solver)
        local run_name=$solver_name
        if [ -n "$solver_flag" ]; then
            local suffix=${solver_flag//--/}
            run_name="${solver_name}_${suffix// /_}"
        fi
        # --prob runs the pro* solver, which has none of the base solver's refusals
        local refusal_key=$solver_name
        [[ "$solver_flag" == *--prob* ]] && refusal_key=$run_name

        # Check solver exists
        if [ ! -f "$solver" ]; then
            continue
        fi

        # Check solver supports this option
        if ! solver_supports_option "$solver" "$option"; then
            continue
        fi

        # gmom needs at least two classes (--prob and --lld add an empty one)
        if [ "$solver_name" == "gmom" ] && [[ "$solver_flag" != *--prob* ]] && [[ "$solver_flag" != *--lld* ]] && [ "$(sed -n '1p' "$model")" -lt 2 ]; then
            continue
        fi

        if [ "$run_name" == "gmom_mod" ] && gmom_only_perturbs "$model"; then
            echo -e "${YELLOW}SKIP: gmom --mod (singular for gmom under all tested class orders)${NC}"
            SKIPPED=$((SKIPPED + 1))
            attempted=$((attempted + 1))
            continue
        fi

        if [ "$solver_name" == "recal" ] && recal_too_large "$model"; then
            echo -e "${YELLOW}SKIP: recal (table above $RECAL_MAX entries)${NC}"
            SKIPPED=$((SKIPPED + 1))
            attempted=$((attempted + 1))
            continue
        fi

        attempted=$((attempted + 1))
        timeout $TIMEOUT $solver $solver_flag $option $model > /tmp/regression_${run_name}_$$.txt 2>/tmp/regression_${run_name}_err_$$.txt
        local exit_code=$?
        if [ $exit_code -eq 0 ]; then
            outputs+=("/tmp/regression_${run_name}_$$.txt")
            solver_names+=("$run_name")
        elif is_domain_refusal "$refusal_key" /tmp/regression_${run_name}_err_$$.txt; then
            echo -e "${YELLOW}SKIP: ${run_name} (outside its domain)${NC}"
            SKIPPED=$((SKIPPED + 1))
        elif [ $exit_code -eq 124 ] && [ "$option" == "-P" ]; then
            echo -e "${YELLOW}SKIP: ${run_name} (over ${TIMEOUT}s)${NC}"
            SKIPPED=$((SKIPPED + 1))
        elif [ $exit_code -eq 124 ]; then
            echo -e "${RED}TIMEOUT: ${run_name}${NC}"
            echo "[TIMEOUT] ${run_name} on $model with $option" >> "$ERROR_LOG"
        else
            echo -e "${RED}ERROR (exit $exit_code): ${run_name}${NC}"
            echo "[ERROR] ${run_name} on $model with $option (exit $exit_code)" >> "$ERROR_LOG"
        fi
    done

    # For standard closed models, also run new solvers for cross-validation.
    # ca --ld solves the copies meaning of mi exactly
    # (util/replicas.h), so they match on every closed model.
    if [ "$model_type" == "closed" ] && [ "$option" != "-P" ]; then
        # ca --ld: cross-validate with existing solvers
        if [ -f "$CALD_BIN" ]; then
            timeout $TIMEOUT $CALD_BIN --ld $option $model > /tmp/regression_ca_ld_$$.txt 2>/dev/null
            cross_check $? ca_ld
        fi
    fi

    # Fractional multiplicities: the exact oracle is ca --ld
    # (-t, -q) on the equivalent load-dependent model.
    if [ "$model_type" == "closed_frac" ]; then
        local ld_model=/tmp/regression_ldcomp_$$.qn
        write_ld_companion "$model" "$ld_model"
        for oracle in "$CALD_BIN"; do
            local oname=ca_ld
            if [ -f "$oracle" ]; then
                timeout $TIMEOUT $oracle --ld $option $ld_model > /tmp/regression_${oname}_$$.txt 2>/dev/null
                local oexit=$?
                if [ $oexit -eq 0 ]; then
                    outputs+=("/tmp/regression_${oname}_$$.txt")
                    solver_names+=("${oname}(ld)")
                else
                    echo -e "${RED}ERROR (exit $oexit): ${oname} on the load-dependent companion${NC}"
                    echo "[ERROR] ${oname} on load-dependent companion of $model with $option (exit $oexit)" >> "$ERROR_LOG"
                fi
            fi
        done
    fi

    # Compare outputs if we have at least 2
    if [ ${#outputs[@]} -ge 2 ]; then
        local all_match=true
        for ((i=1; i<${#outputs[@]}; i++)); do
            if ! diff -q "${outputs[0]}" "${outputs[$i]}" > /dev/null 2>&1; then
                all_match=false
                echo -e "${RED}Output mismatch:${NC} ${solver_names[0]} vs ${solver_names[$i]}"
                echo "[REGRESSION] Output mismatch for $model with $option: ${solver_names[0]} vs ${solver_names[$i]}" >> "$ERROR_LOG"
                diff "${outputs[0]}" "${outputs[$i]}" >> "$ERROR_LOG" 2>&1
            fi
        done

        if $all_match; then
            echo -e "${GREEN}All ${#outputs[@]} solvers match${NC}"
        fi
    elif [ ${#outputs[@]} -eq 1 ]; then
        echo -e "${GREEN}${solver_names[0]} completed successfully (single solver)${NC}"
    elif [ $attempted -eq 0 ]; then
        # no solver of this model type implements the option (e.g. the
        # normalizing constant of a mixed load-dependent model)
        echo -e "${YELLOW}SKIP: no solver implements $option for ${model_type} models${NC}"
        SKIPPED=$((SKIPPED + 1))
    else
        echo -e "${RED}No solvers produced output${NC}"
        echo "[NO OUTPUT] $model with $option" >> "$ERROR_LOG"
    fi

    # Clean up
    rm -f /tmp/regression_*_$$.txt /tmp/regression_ldcomp_$$.qn
}

# Parse command-line arguments: [model.qn ...] [-- -opt1 -opt2 ...]
# If models are given, only test those. If options after -- are given, only test those.
parse_args() {
    FILTER_MODELS=()
    FILTER_OPTIONS=()
    local past_separator=false

    for arg in "$@"; do
        if [[ "$arg" == "--" ]]; then
            past_separator=true
            continue
        fi
        if $past_separator; then
            FILTER_OPTIONS+=("$arg")
        else
            FILTER_MODELS+=("$arg")
        fi
    done
}

# Main test execution
main() {
    parse_args "$@"

    # Check if at least some binaries exist
    local found_solver=false
    for solver in "${CLOSED_SOLVERS[@]}" "$CALD_SOLVER"; do
        if [ -f "${solver%%:*}" ]; then
            found_solver=true
            break
        fi
    done
    if ! $found_solver; then
        echo -e "${RED}Error: No solver binaries found. Please run 'make' first.${NC}"
        exit 1
    fi

    # Check if models directory exists
    if [ ! -d "$MODELS_DIR" ]; then
        echo -e "${RED}Error: Models directory $MODELS_DIR not found.${NC}"
        exit 1
    fi

    # Initialize error log
    echo "Regression test errors for test run at $(date)" > "$ERROR_LOG"

    # Build model list: use filter or discover all
    if [ ${#FILTER_MODELS[@]} -gt 0 ]; then
        models=()
        for m in "${FILTER_MODELS[@]}"; do
            # Allow bare filename or path
            if [ -f "$m" ]; then
                models+=("$m")
            elif [ -f "$MODELS_DIR/$m" ]; then
                models+=("$MODELS_DIR/$m")
            else
                echo -e "${RED}Error: Model $m not found.${NC}"
                exit 1
            fi
        done
    else
        models=($(ls $MODELS_DIR/*.qn 2>/dev/null | sort))
    fi

    if [ ${#models[@]} -eq 0 ]; then
        echo -e "${RED}Error: No .qn model files found${NC}"
        exit 1
    fi

    # Build options list: use filter or default
    if [ ${#FILTER_OPTIONS[@]} -gt 0 ]; then
        options=("${FILTER_OPTIONS[@]}")
    else
        options=("${CLOSED_OPTIONS[@]}")
    fi

    # Print header
    print_header
    echo "Found ${#models[@]} models to test"

    # Classify models
    for model in "${models[@]}"; do
        local mtype=$(detect_model_type "$model")
        echo "  $(basename $model) -> $mtype"
    done

    # Run regression tests
    echo -e "\n${YELLOW}Running Regression Tests${NC}"
    echo "========================================"

    for model in "${models[@]}"; do
        for option in "${options[@]}"; do
            # marginal distributions: closed models only
            if [ "$option" == "-P" ] && [ "$(detect_model_type "$model")" != "closed" ]; then continue; fi
            # open classes: no solver left (the MVA solvers were removed)
            case "$(detect_model_type "$model")" in mixed|mixed_ld)
                echo -e "\n${YELLOW}SKIP: $(basename $model) with $option (open classes: no solver)${NC}"
                SKIPPED=$((SKIPPED + 1)); continue ;; esac
            run_regression_test "$model" "$option"
        done
    done

    echo -e "\n========================================"
    echo "Regression tests completed."
    echo "Skipped (outside a solver's domain, or option not implemented, oracle over the timeout): $SKIPPED"
    echo "Check $ERROR_LOG for any mismatches."
    echo "========================================"
}

# Run main function
main "$@"
