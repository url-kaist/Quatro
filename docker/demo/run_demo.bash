#!/usr/bin/env bash
# Headless Quatro demo: run the example node TRIALS times on the toy KITTI pair
# and score each estimate against ground truth. Prints [demo] RESULT: PASS|FAIL.
set -u
source /opt/ros/noetic/setup.bash
source /ws/devel/setup.bash
TRIALS="${TRIALS:-10}"
MIN_RATE="${MIN_RATE:-0.8}"   # Quatro is randomized (FLANN + heuristic max clique); rare outliers happen
TIMEOUT="${TRIAL_TIMEOUT:-120}"
GT=/opt/demo/gt_05_540_1319.txt
echo "[demo] Quatro global registration, KITTI seq 05 scan 000540 -> 001319, ${TRIALS} trial(s), OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset}"
echo "[demo] ground truth (velodyne frame, row-major): $(cat $GT)"
pass=0
for i in $(seq 1 "$TRIALS"); do
    log=/tmp/trial_$i.log; : > "$log"
    roslaunch quatro quatro_headless.launch > "$log" 2>&1 &
    lp=$!
    for _ in $(seq 1 "$TIMEOUT"); do
        grep -q '^\[QUATRO_OUTPUT\]' "$log" && break
        kill -0 $lp 2>/dev/null || break
        sleep 1
    done
    kill -INT $lp 2>/dev/null; wait $lp 2>/dev/null
    if [[ $i -eq 1 ]]; then
        echo "----- trial 1 node output -----"
        sed -n '/Quatro path/,/QUATRO_OUTPUT/p' "$log" | sed 's/\x1b\[[0-9;]*m//g'
        echo "-------------------------------"
    fi
    line=$(grep -m1 '^\[QUATRO_OUTPUT\]' "$log" || true)
    timing=$(grep -m1 'Total takes' "$log" | sed 's/\x1b\[[0-9;]*m//g' || true)
    if [[ -z "$line" ]]; then
        echo "[demo] trial $i: no [QUATRO_OUTPUT] (see log below)"; tail -20 "$log"; continue
    fi
    # shellcheck disable=SC2086
    if res=$(python3 /opt/demo/evaluate.py "$GT" ${line#\[QUATRO_OUTPUT\]}); then
        pass=$((pass+1)); st=ok
    else st=FAIL; fi
    echo "[demo] trial $i: $st $res | $timing"
done
echo "[demo] ${pass}/${TRIALS} trials succeeded (RRE<5deg, RTE<2m and upstream regress bounds); PASS needs >= ${MIN_RATE} of trials"
if python3 -c "import sys; sys.exit(0 if $pass >= $MIN_RATE * $TRIALS else 1)"; then echo "[demo] RESULT: PASS"; exit 0; else echo "[demo] RESULT: FAIL"; exit 1; fi
