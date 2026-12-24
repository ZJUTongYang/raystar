---
venue: ICRA
year: 2024
repo: ZJUTongYang__raystar
url: https://github.com/ZJUTongYang/raystar
commit: ad870c2
paper: "Tree-based Representation of Locally Shortest Paths for 2D k-Shortest Non-homotopic Path Planning"
languages: C++, Python
ros: ROS 2 Humble (branch ros2, default)
upstream_docker: none
base_image: ros:humble-ros-base
gpu_required: "no"
data: "bundled 50x50 test map; the authors' 600x600 RVRL map and figures, downloaded from the sources of arXiv 2207.13604 (about 10 MB)"
demo: "README multi-goal request and top-4 requests through the ROS 2 actions, then K = 1..4 on the authors' map against an independent exact enumeration"
run_command: "docker build -t raystar:demo . && docker run --rm --cpus=2 raystar:demo"
result: partial
result_detail: "authors' map: 16/16 cases (4 goals, K = 1..4) equal to an exact enumeration; upstream tests 387, 0 failures; the README demo finds all 62 paths of the enumeration, but returns 81, because 19 are repeated; no number of the ICRA paper could be compared (full text not available to us)"
fixes: "headless launch without RViz; authors' map taken from the sources of their preprint and inflated by 0.8 m; upstream code not changed"
image_size: 2.7 GB
date: "2026-12-24"
---

## Summary

Ray* finds the K shortest non-homotopic paths on a 2D grid map. We tested the
ROS 2 version (branch `ros2`, 0.3.0, last commit 2026-10-11).

- On the authors' 600 x 600 map, all 16 cases (4 goals, K = 1..4) give exactly
  the K shortest paths of an independent enumeration.
- The upstream tests pass: 387 tests, 0 failures, 2 skipped.
- If the goal lies exactly on a line through obstacle corners, the same path can
  be returned twice. In the README demo this gives 81 paths, 62 different.
- If the start lies exactly in line with two obstacle corners, a path can be
  missing (rare: 3 of 300 random queries on the bundled map).
- No number of the ICRA paper could be compared, because we could not get its
  full text. Result: partial.

## Steps

1. **Criteria, written before the first build or run** (our own, because we knew no number of the paper):
   - **A (bundled demo):** the README's multi-goal request, sent without a display to `/raystar/plan_goal_set`, finishes with a complete search for both goals, and the number and lengths (1 mm) of the paths equal those of an exact enumeration.
   - **B (600 x 600 map, 4 goals, K = 1..4):** the K path lengths equal the K shortest of the enumeration within 1e-6 cells, and the K paths have different homotopy words. Asked of the ROS 2 and the ROS 1 version.
   - **C (figures of arXiv 2207.13604, 6 panels):** at least 95 % of the red path pixels lie within 5 cells of the paths of Ray*, and the other way round.
   - **D (speed):** Ray* needs at most 7 % of the time of a grid search over (cell, homotopy word) of our own.
   - **E:** the upstream tests pass.
2. **Map.** The sources of the authors' preprint arXiv 2207.13604 contain the
   600 x 600 grid of the RoboCup 2019 RVRL environment (0.2 m per cell), and its
   Table II gives the start (350,300) and the four goals. We inflated the map by
   0.8 m (4 cells, the robot radius of the preprint), which fits the inflated
   area of its Fig. 15 best.
3. **Independent check** (`docker/bench/reference.hpp`, own code without Ray* or
   CGAL): exact enumeration of the locally shortest paths over the tangent
   visibility graph, and homotopy words.
4. **Repeated paths.** The 19 extra paths of the README request have the same
   geometry as others: `... 36,36 47,47` and `... 36,36 38,38 47,47`, where the
   three points are on one line. Their `topology_path` differs only by the point
   in the middle. The goal lies on the border of the visibility regions of two
   tree nodes, and both accept it. If the goal is moved by 1e-6 cells, in any of
   four diagonal directions, Ray* itself returns 62 paths.
   A test patch (47 lines in `raystar_core_planning.cpp`, not in this image) skips
   a path if the same polyline was already found. With it the README request gives
   62 paths, and all 387 upstream tests still pass. A shorter rule, "skip a goal
   straight behind the last turning point", is not enough: it gave only 48 of the
   62 paths, because the earlier node does not always find the goal.
5. **Missing paths (found later, when we tested the patch).** If the start lies
   exactly in line with two obstacle corners, a path can be missing, also without
   the patch. Example with the planner core on the bundled map, in cells: from (7,38) to (20.5,20.5) with
   K = 1 the result is 31.46 cells long. With the start moved by 1e-6 cells it is
   22.22 cells, through the corner (9,34). The line from the start through (9,34)
   also touches (17,18), and the root visibility region lists these two points in
   the other order. In 300 random queries between integer points of this map, 3
   miss the shortest path. In 20000 random 12 x 12 maps with 2 or 3 single blocks,
   45 have fewer paths than with both moved starts (6 of 20000 if the start is the
   centre of a cell). The upstream helper `expectTopKMatchesPerturbedTwin`
   (`test_visibility_degenerate.cpp`) shows it too, with a 12 x 12 map, blocks at
   (3,10) and (4,3), start (2,10) and goal (4.5,7.5).
   Through the ROS action the three queries show the same when the test map has a
   resolution of 1.0 or 0.25 m, but not with its own 0.1 m, because rounding moves
   the start a little.
6. **ROS 1 version** (branch `main`, 2024): also built, but in our setup it did
   not finish on the 600 x 600 map (exception about intersecting constraints). We
   did not look for all the causes, because the ROS 2 version is a rewrite with
   new geometry code and works on the same map. It is not part of this image.

## Result

| Criterion | Result |
|---|---|
| A, README request | **not met**: goal 1, 81 paths, 62 expected (all 62 are found); goal 2, 19 of 19 (25 of 25 with self-crossing) |
| B, 600 x 600 map, 16 cases | **met**: 16/16 equal (ROS 1 version: not met, see step 6) |
| C, figures of the preprint | **not met**: 1 of 6 panels (another algorithm, see below) |
| D, time against our own grid search | **not met** (says nothing about the baseline of a paper, see below) |
| E, upstream tests | **met**: 387 tests, 0 failures, 2 skipped |

The upstream tests ran four times without changes: three runs had 0 failures. In
the other run, on a very busy computer,
`IntegrationTestFixture.CustomMapFramePropagatesToEveryReturnedPathPose` did not
find its service within 2 s.

Lengths of the four shortest paths (cells of 0.2 m), Ray* = enumeration:

| Goal | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| (445,428) | 304.136 | 330.991 | 357.972 | 384.827 |
| (320,463) | 293.414 | 322.018 | 409.088 | 412.229 |
| (467,299) | 359.585 | 386.440 | 395.051 | 405.999 |
| (111,206) | 358.424 | 400.142 | 402.921 | 424.650 |

Ray* needed 93 to 160 ms per case (i7-11700KF, 2 CPUs, busy computer), of which
72 to 84 ms are the map conversion.

- **C** compares with figures that the authors made with an earlier, different
  algorithm. For goal (320,463) the routes are the same, with small offsets.
- **D** compares with a grid search that we wrote ourselves. It is not the
  baseline of the authors, whose code we do not have, so the number has no
  meaning for the paper.

Extra random queries (our own, not part of the criteria), equal to the enumeration:

| | Ray* | with the test patch of step 4 |
|---|---|---|
| 600 x 600 map, K = 10 | 45/50 | 50/50 |
| Same, no self-crossing | 46/50 | 50/50 |
| Test map, integer points, K = 20 | 25/50 | 44/50 |
| Same, no self-crossing | 24/50 | 44/50 |
| Test map, cell centres, K = 20 | 44/50 | 50/50 |

None of these queries is one of the cases of step 5. Of the 66 queries that differ, 61 have repeated paths. The other 5 differ only by
about 1.5e-6 cells, because the planner moves a start in a special position
slightly, on purpose.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/ZJUTongYang__raystar.git
cd ZJUTongYang__raystar
docker build -t raystar:demo .
docker run --rm --cpus=2 raystar:demo                               # demo and checks
docker run --rm --cpus=2 raystar:demo bash docker/run_tests.sh      # upstream tests
```

Add `-e OUT_DIR=/out -v <folder>:/out` to keep the tables and the figure overlays.
The first version of the demo (on that branch) ends with `FAIL`, because of A, C
and D. The version in this folder prints each criterion with the same limits; its
exit code covers only the working parts (`-e STRICT=1` asks for all criteria).

## Limitations

- **Not compared:** every number of the ICRA paper (no full text, maps, queries
  or compared methods available to us).
- The enumeration and the inflation of the map are ours. The computer was shared,
  so times are only indicative.
- RViz and its panel were not opened; the plugin test is in the upstream suite.

## Reviewer note (2026-12-24)

- The README request was repeated with a separate client and the returned poses
  compared: 81 paths, 62 different geometries for the first goal, 19 of 19 for the
  second. The other results were read in the logs of the final runs.
- The criteria are our own. C and D say nothing against Ray*; the useful results
  are A, B and E.
