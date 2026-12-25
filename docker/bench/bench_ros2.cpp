// Ray* for ROS 2: direct calls to raystar::RaystarCore.
#include "runner.hpp"

#include <raystar/raystar_core.h>

namespace {

// Points are given in units of `unit` cells (1, or 0.5 for the centres of cells).
runner::Answer planScaled(
  const reference::World& w, double unit, runner::Pt s, runner::Pt g, int k, bool crossing) {
  raystar::GridMap map;
  map.width = unsigned(w.w);
  map.height = unsigned(w.h);
  map.resolution = 1.0F;
  map.data = w.occ;
  raystar::RaystarCore core;
  const raystar::PlanResult r = core.plan(map,
                                          raystar::Point2d{s.x * unit, s.y * unit},
                                          raystar::Point2d{g.x * unit, g.y * unit},
                                          k,
                                          crossing);
  const int factor = unit == 1.0 ? 1 : 2;
  runner::Answer a;
  a.ok = r.success;
  a.message = r.message;
  a.map_ms = r.map_time_ms;
  a.ms = r.map_time_ms + r.plan_time_ms;
  for (const auto& solution : r.path_solutions) {
    reference::Path p{s};
    for (const auto& q : solution.turning_points_)
      p.push_back({q.first * factor, q.second * factor});
    p.push_back(g);
    a.paths.push_back(p);
    a.costs.push_back(solution.path_cost_ / unit);
  }
  return a;
}

runner::Answer plan(const reference::World& w, runner::Pt s, runner::Pt g, int k, bool crossing) {
  return planScaled(w, 1.0, s, g, k, crossing);
}

runner::Planner centres(const reference::World& original) {
  return [original](const reference::World&, runner::Pt s, runner::Pt g, int k, bool crossing) {
    return planScaled(original, 0.5, s, g, k, crossing);
  };
}

}  // namespace

int main(int argc, char** argv) {
  try {
    return runner::run("ros2", plan, centres, argc, argv);
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 2;
  }
}
