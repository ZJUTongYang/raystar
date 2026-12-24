#!/usr/bin/env bash
# Upstream test suite (unit, integration, lint), as in .github/workflows/ci.yml.
set -eo pipefail
cd /ws
source /opt/ros/humble/setup.bash
source install/setup.bash
ROS_LOG_DIR="$(mktemp -d)"
export ROS_LOG_DIR
status=0
colcon test --base-paths src --merge-install --parallel-workers 1 --event-handlers console_cohesion+ \
  --return-code-on-test-failure --ctest-args -j1 || status=1
colcon test-result --verbose || status=1
exit "$status"
