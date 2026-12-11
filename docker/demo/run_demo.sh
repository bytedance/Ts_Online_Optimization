#!/bin/bash
# Headless demo of "Universal Online Temporal Calibration for Optimization-Based Visual-Inertial Navigation
# Systems" (Fan et al., ICRA 2025). The repo is VINS-Mono plus a new visual factor (ProjectionTd2Factor) that
# compensates the camera pose with td * (IMU angular velocity, system velocity) instead of td * (feature
# image-plane velocity). Both are in the same binary:
#   ours : estimate_td2: 1, estimate_td: 0   (proposed method, paper "Ours")
#   vm   : estimate_td2: 0, estimate_td: 1   (original VINS-Mono online temporal calibration, paper "VM")
#   off  : both 0                            (no temporal calibration, td fixed at 0)
# Protocol (paper Sect. IV-A, Tables I/II): EuRoC sequences with an artificial camera-IMU time offset of
# 30/60/90 ms, monocular VIO (feature_tracker + vins_estimator, loop closure off), td initialised at 0.
# The offset is injected by adding +D ms to the IMU header stamps (IMU-only side bag, same record times), so
# the expected estimate is td = +D (t_IMU = t_cam + td). INJECT=perturb uses the repo's own td_perturbation
# channel on the unshifted bag instead (td_perturbation = -D ms, again expected td = +D).
# Args: [SEQ ...] (default V1_01_easy MH_05_difficult). Env: DATA=/data (bags/<SEQ>.bag + EuRoC/<SEQ>/mav0 GT),
# OUT=/tmp/ts_td, OFFSETS="0 30 60 90", MODES="ours vm off", OFF_OFFSETS (offsets for mode off; default
# "0 <max>"), PAR=2 runs in parallel (own roscore on port base+k), RATE=1.0, INJECT=imu|perturb, EVAL_ONLY=1.
source /opt/ros/kinetic/setup.bash
source /root/catkin_ws/devel/setup.bash
DATA=${DATA:-/data}; OUT=${OUT:-/tmp/ts_td}; RATE=${RATE:-1.0}; PAR=${PAR:-2}; INJECT=${INJECT:-imu}
OFFSETS=${OFFSETS:-0 30 60 90}; MODES=${MODES:-ours vm off}
DMAX=$(echo $OFFSETS | tr ' ' '\n' | sort -n | tail -n1)
OFF_OFFSETS=${OFF_OFFSETS:-$(echo 0 $DMAX | tr ' ' '\n' | sort -nu | xargs)}
SEQS=${*:-V1_01_easy MH_05_difficult}
WS=/root/catkin_ws/src/VINS-Mono
PORT0=$(echo "$ROS_MASTER_URI" | sed -E 's|.*:([0-9]+).*|\1|'); PORT0=${PORT0:-11574}
mkdir -p "$OUT/imu_bags" "$OUT/runs"
echo "[demo] host: $(nproc) CPUs visible, $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2 | xargs); loadavg $(cut -d' ' -f1-3 /proc/loadavg)"
echo "[demo] sequences: $SEQS | offsets (ms): $OFFSETS (off: $OFF_OFFSETS) | modes: $MODES | inject: $INJECT | parallel: $PAR | rate $RATE"

for S in $SEQS; do
  GT=$DATA/EuRoC/$S/mav0/state_groundtruth_estimate0/data.csv
  [ -s "$GT" ] || { echo "[demo] missing $GT (run docker/demo/fetch_euroc.sh <data> $S)"; echo "[demo] RESULT: FAIL"; exit 1; }
  if [ ! -s "$DATA/bags/$S.bag" ]; then
    mkdir -p "$DATA/bags" && python /opt/demo/asl_to_bag.py "$DATA/EuRoC/$S" "$DATA/bags/$S.bag" || { echo "[demo] RESULT: FAIL"; exit 1; }
  fi
  [ "$INJECT" = imu ] && for D in $OFFSETS; do
    [ -s "$OUT/imu_bags/${S}_imu_${D}ms.bag" ] || python /opt/demo/imu_shift_bag.py "$DATA/bags/$S.bag" "$OUT/imu_bags/${S}_imu_${D}ms.bag" "$D" \
      || { echo "[demo] RESULT: FAIL"; exit 1; }
  done
done

run_one() { # seq offset_ms mode port
  local S=$1 D=$2 M=$3 P=$4 R=$OUT/runs/${1}_d${2}_${3}
  local E1=0 E2=0; [ "$M" = vm ] && E1=1; [ "$M" = ours ] && E2=1
  local PERT=0.0 IMUT=/imu0_shift PLAY="$DATA/bags/$S.bag $OUT/imu_bags/${S}_imu_${D}ms.bag"
  if [ "$INJECT" = perturb ]; then PERT=$(python -c "print(-$D*1e-3)"); IMUT=/imu0; PLAY="$DATA/bags/$S.bag"; fi
  rm -rf "$R"; mkdir -p "$R/roslog"
  sed -e "s|^imu_topic:.*|imu_topic: \"$IMUT\"|" \
      -e "s|^output_path:.*|output_path: \"$R/\"|" -e "s|^pose_graph_save_path:.*|pose_graph_save_path: \"$R/pg/\"|" \
      -e "s|^loop_closure:.*|loop_closure: 0|" -e "s|^estimate_td:.*|estimate_td: $E1|" -e "s|^estimate_td2:.*|estimate_td2: $E2|" \
      -e "s|^td:.*|td: 0.0|" -e "s|^td_perturbation:.*|td_perturbation: $PERT|" \
      -e "s|^save_image:.*|save_image: 0|" -e "s|^show_track:.*|show_track: 0|" \
      $WS/config/euroc/euroc_config.yaml > "$R/config.yaml"
  export ROS_MASTER_URI=http://localhost:$P ROS_LOG_DIR=$R/roslog
  roscore -p $P > "$R/roscore.log" 2>&1 & local RC=$!
  sleep 5
  roslaunch /opt/demo/vins_headless.launch config_path:="$R/config.yaml" > "$R/estimator.log" 2>&1 & local RL=$!
  sleep 5
  local t0=$(date +%s) l0=$(cut -d' ' -f1 /proc/loadavg)
  rosbag play -q -r "$RATE" $PLAY --topics /cam0/image_raw $IMUT > "$R/play.log" 2>&1
  sleep 5
  kill -INT $RL; wait $RL 2>/dev/null; kill -INT $RC; wait $RC 2>/dev/null
  echo "[demo] run $S offset ${D} ms mode $M: $(( $(date +%s) - t0 )) s, loadavg $l0 -> $(cut -d' ' -f1 /proc/loadavg)"
}

JOBS=()
for S in $SEQS; do for D in $OFFSETS; do for M in $MODES; do
  [ "$M" = off ] && ! echo " $OFF_OFFSETS " | grep -q " $D " && continue
  JOBS+=("$S $D $M")
done; done; done
echo "[demo] ${#JOBS[@]} runs"
T0=$(date +%s)
[ -n "$EVAL_ONLY" ] && PAR=0
for k in $(seq 0 $((PAR-1))); do
  ( for ((j=k; j<${#JOBS[@]}; j+=PAR)); do run_one ${JOBS[$j]} $((PORT0+k)); done ) &
done
wait
echo "[demo] all runs done in $(( $(date +%s) - T0 )) s, loadavg $(cut -d' ' -f1-3 /proc/loadavg)"

# ---- evaluation
FAIL=0
check() { if python -c "import sys; sys.exit(0 if ($2) else 1)"; then echo "[demo] check OK  : $1"; else echo "[demo] check FAIL: $1"; FAIL=1; fi; }
val() { echo "$1" | tr '|' '\n' | grep "^$2=" | cut -d= -f2; }
declare -A E
for J in "${JOBS[@]}"; do set -- $J
  E["$1 $2 $3"]=$(python /opt/demo/eval_td.py "$OUT/runs/${1}_d${2}_${3}" "$DATA/EuRoC/$1/mav0/state_groundtruth_estimate0/data.csv" "$2")
  grep -hE "failure|restart|reboot" "$OUT/runs/${1}_d${2}_${3}/estimator.log" | sed 's/\x1b\[[0-9;]*m//g' | sort | uniq -c | head -n 3 | sed "s/^/[demo] $1 d=$2 $3: /"
done
echo "================ [demo] summary (td in ms; ATE RMSE of VIO in m, SE3-aligned) ================"
printf '%-16s %4s %-4s | %8s %8s %7s %7s %7s | %7s\n' sequence inj mode td_final td_mean2 td_std2 td_at5s t_conv ATE
for S in $SEQS; do for D in $OFFSETS; do for M in $MODES; do
  r=${E["$S $D $M"]}; [ -n "$r" ] || continue
  printf '%-16s %4s %-4s | %8s %8s %7s %7s %7s | %7s\n' $S $D $M "$(val "$r" td_final)" "$(val "$r" td_mean_last)" \
    "$(val "$r" td_std_last)" "$(val "$r" td_at5s)" "$(val "$r" t_conv)" "$(val "$r" ate)"
done; done; done
f() { val "${E["$1"]}" "$2"; }
for S in $SEQS; do
  for D in $OFFSETS; do
    for M in ours vm; do
      [ -n "${E["$S $D $M"]}" ] || continue
      check "$S $M: estimated td within 3 ms of injected $D ms" "abs(float('$(f "$S $D $M" td_mean_last)' or 'nan') - $D) < 3"
    done
    [ -n "${E["$S $D ours"]}" ] && [ -n "${E["$S 0 ours"]}" ] && [ "$D" != 0 ] && \
      check "$S ours: ATE with $D ms offset < 1.5 x ATE at 0 ms + 0.02 m" \
        "float('$(f "$S $D ours" ate)' or 'nan') < 1.5*float('$(f "$S 0 ours" ate)' or 'nan') + 0.02"
  done
  if [ -n "${E["$S $DMAX off"]}" ] && [ -n "${E["$S $DMAX ours"]}" ] && [ "$DMAX" != 0 ]; then
    check "$S: at $DMAX ms, ATE without calibration > ATE with the proposed calibration" \
      "not float('$(f "$S $DMAX ours" ate)' or 'nan') >= float('$(f "$S $DMAX off" ate)' or 'nan')"
  fi
done
[ $FAIL -eq 0 ] && echo "[demo] RESULT: PASS" || { echo "[demo] RESULT: FAIL"; exit 1; }
