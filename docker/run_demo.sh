#!/usr/bin/env bash
# Headless demo. Environment variables:
#   OUT_DIR      output folder (default: a new temporary folder)
#   REPETITIONS  timing repetitions per case (default 5)
#   QUERIES      extra random queries per map (default 50, 0 = none)
#   STRICT       1 = the exit code asks for every criterion, not only the working parts
#
# Criteria, fixed before our first run:
#   A  README request: number and lengths of the paths as in an exact enumeration
#   B  600 x 600 map, 4 goals, K = 1..4: exactly the K shortest paths of the enumeration
#   C  paths within 5 cells of the figures of arXiv:2207.13604 (another algorithm)
#   D  time at most 7 % of a grid search of our own (not the baseline of a paper)
# The exit code is 0 if every search is complete, B is met, and the different paths of A
# are those of the enumeration.
set -eo pipefail
cd /ws
source /opt/ros/humble/setup.bash
source install/setup.bash
out="${OUT_DIR:-$(mktemp -d)}"
export ROS_LOG_DIR="$out/ros"
testmap=/ws/src/raystar/raystar/test/testmap.pgm
bench=/ws/build/bench
launch_pid=""
broken=""
unmet=""

stop_stack() {
  if [[ -n "$launch_pid" ]]; then
    # launch and its nodes form their own process group (see setsid below)
    kill -TERM -- "-$launch_pid" 2> /dev/null || true
    wait "$launch_pid" 2> /dev/null || true
    kill -KILL -- "-$launch_pid" 2> /dev/null || true
    launch_pid=""
  fi
}
trap stop_stack EXIT

start_stack() {  # arguments: log file, launch arguments...
  local log="$1"
  shift
  setsid ros2 launch raystar raystar_demo.launch.py start_rviz:=false "$@" > "$log" 2>&1 &
  launch_pid=$!
}

# Arguments: criterion (or "X:Y": X if the command fails, Y if only a limit is not met),
# command... Exit code 3 of the command means: works, but the limit is not met.
check() {
  local name="$1" code=0
  shift
  "$@" || code=$?
  case "$code" in
    0) ;;
    3) unmet+=" ${name#*:}" ;;
    *) broken+=" ${name%:*}" ;;
  esac
}

python3 docker/prepare_map.py arxiv/src/figures/new_exp/simu.png "$out"

start_stack "$out/launch_readme.log"
check A python3 docker/action_demo.py readme "$testmap" "$bench/enumerate_paths"
stop_stack

start_stack "$out/launch_rvrl.log" "map_yaml:=$out/rvrl.yaml"
check actions python3 docker/action_demo.py rvrl
stop_stack

check B:D "$bench/bench_ros2" "$out/rvrl.pgm" "$testmap" "$out" "${REPETITIONS:-5}" "${QUERIES:-50}"
check C python3 docker/check_figures.py "$out/ros2_paths.csv" arxiv/src/figures/ros_exp_with_goal "$out"

echo "[demo] criteria not met:${unmet:- none}"
if [[ -n "$broken" ]]; then
  echo "[demo] RESULT: ERROR in:$broken"
  exit 1
fi
echo "[demo] RESULT: the planner works"
if [[ "${STRICT:-0}" == 1 && -n "$unmet" ]]; then
  exit 1
fi
