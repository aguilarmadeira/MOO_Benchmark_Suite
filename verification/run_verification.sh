#!/usr/bin/env bash
# Independent verification of the reference fronts of WFG2-WFG9 (folders 07-14), and a cross-check of the C references of
# all 35 problems (CROSS), and a rebuild and check of the indicator references of DTLZ4 and DTLZ4n2 (INDICATOR, 2.0.1), and a check of the coverage of
# the sampled references, of the other indicator references and of front_hypervolume (COVERAGE, 2.1.0). Only the public wrappers (core/), the
# stored fronts (reference_fronts/) and the catalogue are read. Requires Octave (octave-cli) and Python 3 with numpy,
# scipy and mpmath (COVERAGE also needs moocore). Each verifier writes <log dir>/<name>.log ending with its exit code; summary.txt lists them all.
# Usage: bash verification/run_verification.sh [log dir] [families, e.g. "WFG2 WFG9"; default all]
# Without a log dir the logs go to a new temporary folder, printed at the start and at the end; the logs of the
# release validation in verification/logs/ are never overwritten by default (2.0.1). summary.txt is appended to,
# so one log dir can collect several batches.
# The script exits with 1 if any verifier fails (a verifier listed in EXPECTED_FAIL, with its reason, would be reported
# separately and not counted; the list is empty in release 2.0.0). Expected result: every exit code 0.
set -u
EXPECTED_FAIL=""   # names of verifiers whose failure is a declared limitation (none in release 2.0.0)
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/.." && pwd)
LOG=${1:-$(mktemp -d "${TMPDIR:-/tmp}/moo_verification_XXXXXX")}; FAMS=${2:-"WFG2 WFG3 WFG4 WFG5 WFG6 WFG7 WFG8 WFG9 CROSS INDICATOR COVERAGE"}
echo "logs: $LOG"
mkdir -p "$LOG"; W=$(mktemp -d)
declare -A MODULE=([WFG2]=07_WFG2 [WFG3]=08_WFG3 [WFG4]=09_WFG4 [WFG5]=10_WFG5 [WFG6]=11_WFG6 [WFG7]=12_WFG7 [WFG8]=13_WFG8 [WFG9]=14_WFG9)

view() {   # a module directory as the verifiers expect it: core/<C_baseline|CD_baseline|CK_baseline|CDK_baseline|D|K|DK>/
           # (links to the module's wrappers), reference_fronts/, catalogue.csv (rows of the module)
  local d=$W/$1; mkdir -p "$d"; ln -sfn "$ROOT/reference_fronts" "$d/reference_fronts"
  python3 -c "
import csv, os, sys
root, mod, d = sys.argv[1:]
R = [r for r in csv.DictReader(open(os.path.join(root, 'catalogue.csv'))) if r['module'] == mod]
w = csv.DictWriter(open(os.path.join(d, 'catalogue.csv'), 'w', newline=''), fieldnames=list(R[0])); w.writeheader(); w.writerows(R)
for r in R:
    f = r['pattern'] if r['pattern'] in ('D', 'K', 'DK') else r['pattern'] + '_baseline'
    os.makedirs(os.path.join(d, 'core', f), exist_ok=True)
    os.symlink(os.path.join(root, r['wrapper']), os.path.join(d, 'core', f, r['instance'] + '.m'))
" "$ROOT" "$1" "$d"
  echo "$d"
}
NRUN=0; NFAIL=0; NEXP=0
run() {    # run <name> <command...>: log and exit code
  local name=$1; shift
  "$@" > "$LOG/$name.log" 2>&1; local rc=$?
  echo "exit code: $rc" >> "$LOG/$name.log"; echo "$name: exit $rc" | tee -a "$LOG/summary.txt"
  NRUN=$((NRUN + 1))
  if [ $rc -ne 0 ]; then
    if [[ " $EXPECTED_FAIL " == *" $name "* ]]; then NEXP=$((NEXP + 1)); else NFAIL=$((NFAIL + 1)); fi
  fi
}
oct() { octave-cli --no-gui --quiet --eval "$1"; }

for F in $FAMS; do
  if [ "$F" = CROSS ]; then run CROSS_check_c python3 "$HERE/CROSS/cross_check_c.py" "$ROOT"; continue; fi
  if [ "$F" = INDICATOR ]; then
    X=$W/x_INDICATOR; mkdir -p "$X"
    run INDICATOR_build oct "addpath('$HERE/INDICATOR'); for i = {'dtlz4_c_12D','dtlz4_cd_12D','dtlz4_ck_12D','dtlz4_cdk_12D','dtlz4n2_c_2D','dtlz4n2_cd_2D','dtlz4n2_ck_2D'}, build_indicator('$ROOT', i{1}, ['$X/' i{1} '_indicator.csv']); end"
    run INDICATOR_check python3 "$HERE/INDICATOR/check_indicator.py" "$ROOT" "$X"; continue
  fi
  if [ "$F" = COVERAGE ]; then run COVERAGE_check python3 "$HERE/COVERAGE/coverage.py" check "$ROOT"; continue; fi
  V=$(view "${MODULE[$F]}"); X=$W/x_$F; mkdir -p "$X"
  case $F in
    WFG2)
      run WFG2_indep python3 "$HERE/WFG2/wfg2_indep.py" "$V" ;;
    WFG3)
      run WFG3_enum oct "addpath('$HERE/WFG3'); for p = {'d','k','dk'}, wfg3_finite_enum('$V', ['wfg3_' p{1} '_8D'], ['$X/cand_' p{1} '.csv']); end"
      run WFG3_indep python3 "$HERE/WFG3/wfg3_indep.py" "$V" "$X"
      run WFG3_characterization python3 "$HERE/WFG3/verify_wfg3_characterization.py" ;;
    WFG4|WFG5|WFG6)
      f=$(echo $F | tr A-Z a-z)
      run ${F}_enum oct "addpath('$HERE/WFG4-6'); for p = {'d','k','dk'}, i = ['$f' '_' p{1} '_8D']; wfg46_finite_enum('$V', i, ['$X/cand_' i '.csv']); end"
      run ${F}_indep python3 "$HERE/WFG4-6/wfg46_indep.py" "$V" "$F" "$X" ;;
    WFG7)
      run WFG7_export oct "addpath('$HERE/WFG7'); for p = {'d','k','dk'}, wfg7_finite_export('$V', ['wfg7_' p{1} '_8D'], '$X'); end"
      run WFG7_indep_cont python3 "$HERE/WFG7/wfg7_indep_cont.py" "$V"
      run WFG7_indep_finite python3 "$HERE/WFG7/wfg7_indep_finite.py" "$V" "$X"
      run WFG7_jmadeira_public oct "addpath('$HERE/WFG7/jmadeira'); verify_wfg7_public('$V')"
      run WFG7_jmadeira_math python3 "$HERE/WFG7/jmadeira/verify_wfg7_math.py"
      run WFG7_jmadeira_witness python3 "$HERE/WFG7/jmadeira/certify_finite_witness.py" ;;
    WFG8|WFG9)
      f=$(echo $F | tr A-Z a-z)
      run ${F}_export oct "addpath('$HERE/$F'); for p = {'d','k','dk'}, ${f}_finite_export('$V', ['$f' '_' p{1} '_8D'], '$X'); end; for p = {'cd','ck','cdk'}, ${f}_nodes_export('$V', ['$f' '_' p{1} '_8D'], '$X'); end"
      run ${F}_indep_cont python3 "$HERE/$F/${f}_indep_cont.py" "$V"
      run ${F}_indep_finite python3 "$HERE/$F/${f}_indep_finite.py" "$V" "$X"
      run ${F}_check_mixed python3 "$HERE/$F/${f}_check_mixed.py" "$V" "$X" ;;
  esac
done
rm -rf "$W"
echo "RESULT: $NRUN verifiers, $NFAIL unexpected failure(s), $NEXP declared failure(s)" | tee -a "$LOG/summary.txt"
echo "logs: $LOG"
[ $NFAIL -eq 0 ] || exit 1
