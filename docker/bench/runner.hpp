// Accuracy and timing runs. Exit code of run(): 0 all limits met, 3 only the time limit
// against our own grid search is not met, 1 wrong paths.
#pragma once

#include "reference.hpp"

#include <csignal>
#include <chrono>
#include <cstdio>
#include <functional>
#include <iostream>
#include <random>
#include <set>
#include <sstream>

#include <sys/wait.h>
#include <unistd.h>

namespace runner {

using reference::Path;
using reference::Pt;

struct Answer {
  bool ok = false;
  std::string message;
  std::vector<Path> paths;
  std::vector<double> costs;
  double ms = 0.0;      // map conversion + planning, as reported by Ray*
  double map_ms = 0.0;  // map conversion only
};
// (world, start, goal, k, allow self-crossing paths)
using Planner = std::function<Answer(const reference::World&, Pt, Pt, int, bool)>;

inline double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Run the planner in a child process, so that a crash or an endless loop of
// one query is reported and does not stop the others.
inline Answer isolated(const Planner& planner,
                       const reference::World& w,
                       Pt s,
                       Pt g,
                       int k,
                       bool crossing,
                       unsigned timeout_s) {
  int fd[2];
  if (pipe(fd) != 0)
    throw std::runtime_error("pipe failed");
  std::cout.flush();
  const pid_t pid = fork();
  if (pid < 0)
    throw std::runtime_error("fork failed");
  if (pid == 0) {
    close(fd[0]);
    std::signal(SIGALRM, SIG_DFL);
    alarm(timeout_s);
    Answer a;
    try {
      a = planner(w, s, g, k, crossing);
    } catch (const std::exception& e) {
      a = Answer();
      a.message = std::string("exception: ") + e.what();
    }
    std::ostringstream out;
    out.precision(17);
    out << a.ok << ' ' << a.ms << ' ' << a.map_ms << ' ' << a.paths.size() << '\n';
    for (size_t i = 0; i < a.paths.size(); ++i) {
      out << a.costs[i] << ' ' << a.paths[i].size();
      for (const Pt& p : a.paths[i]) out << ' ' << p.x << ' ' << p.y;
      out << '\n';
    }
    out << a.message << '\n';
    const std::string text = out.str();
    size_t done = 0;
    while (done < text.size()) {
      const ssize_t n = write(fd[1], text.data() + done, text.size() - done);
      if (n <= 0)
        _exit(3);
      done += size_t(n);
    }
    _exit(0);
  }
  close(fd[1]);
  std::string text;
  char buffer[4096];
  ssize_t n = 0;
  while ((n = read(fd[0], buffer, sizeof buffer)) > 0) text.append(buffer, size_t(n));
  close(fd[0]);
  int status = 0;
  waitpid(pid, &status, 0);
  Answer a;
  if (WIFSIGNALED(status)) {
    a.message =
      WTERMSIG(status) == SIGALRM ? "timeout" : "crash, signal " + std::to_string(WTERMSIG(status));
    return a;
  }
  std::istringstream in(text);
  size_t paths = 0;
  in >> a.ok >> a.ms >> a.map_ms >> paths;
  for (size_t i = 0; i < paths; ++i) {
    double cost = 0.0;
    size_t points = 0;
    in >> cost >> points;
    Path p(points);
    for (Pt& q : p) in >> q.x >> q.y;
    a.costs.push_back(cost);
    a.paths.push_back(p);
  }
  in >> std::ws;
  std::getline(in, a.message);
  return a;
}

// Empty string if the answer is right, otherwise what is wrong with it.
inline std::string compare(const Answer& a,
                           const std::vector<Path>& truth,
                           const reference::World& w,
                           const reference::Cuts& cuts) {
  std::ostringstream why;
  why.precision(10);
  if (a.paths.empty() && !truth.empty())
    return "no path returned: " + a.message;
  if (a.paths.size() != truth.size()) {
    why << a.paths.size() << " paths instead of " << truth.size() << "; ";
  }
  for (size_t i = 0; i < std::min(a.paths.size(), truth.size()); ++i) {
    const double expected = reference::length(truth[i]);
    if (std::abs(a.costs[i] - expected) > 1e-6) {
      why << "path " << i + 1 << ": " << a.costs[i] << " instead of " << expected << "; ";
      break;
    }
  }
  std::set<std::vector<int>> words;
  for (size_t i = 0; i < a.paths.size(); ++i) {
    const Path& p = a.paths[i];
    if (std::abs(reference::length(p) - a.costs[i]) > 1e-6)
      why << "path " << i + 1 << ": cost is not its length; ";
    for (size_t j = 1; j < p.size(); ++j) {
      if (!w.visible(p[j - 1], p[j])) {
        why << "path " << i + 1 << ": segment " << j << " enters an obstacle; ";
        break;
      }
    }
    if (!words.insert(reference::homotopyWord(cuts, p)).second)
      why << "path " << i + 1 << ": repeated homotopy class; ";
  }
  return why.str();
}

inline bool interior(const reference::World& w, Pt p) {
  return !w.blocked(p.x, p.y) && !w.blocked(p.x - 1, p.y) && !w.blocked(p.x, p.y - 1) &&
         !w.blocked(p.x - 1, p.y - 1);
}

struct Tally {
  int right = 0;
  int total = 0;
};

inline Tally randomQueries(const std::string& label,
                           const reference::World& w,
                           const Planner& planner,
                           bool crossing,
                           int k,
                           int count,
                           bool fixed_start,
                           unsigned seed,
                           bool odd_only = false) {
  const reference::Cuts cuts(w);
  std::mt19937 rng(seed);
  const auto draw = [&]() {
    while (true) {
      const Pt p{int(rng() % unsigned(w.w)), int(rng() % unsigned(w.h))};
      if (odd_only && (p.x % 2 == 0 || p.y % 2 == 0))
        continue;
      if (interior(w, p))
        return p;
    }
  };
  Tally tally;
  std::map<std::string, int> kinds;
  while (tally.total < count) {
    const Pt s = fixed_start ? Pt{350, 300} : draw();
    const Pt g = draw();
    if (s == g)
      continue;
    reference::TautOracle oracle(w, s, g);
    const std::vector<Path> truth = oracle.enumerate(size_t(k), crossing);
    if (truth.empty())
      continue;
    const Answer a = isolated(planner, w, s, g, k, crossing, 120);
    const std::string why = compare(a, truth, w, cuts);
    ++tally.total;
    if (why.empty()) {
      ++tally.right;
    } else {
      std::cout << "  " << label << " (" << s.x << "," << s.y << ")->(" << g.x << "," << g.y
                << ") K=" << k << ": " << why << "\n";
    }
  }
  std::cout << "[extra] " << label << " K=" << k
            << (crossing ? " all classes" : " non-self-crossing only") << ": " << tally.right << "/"
            << tally.total << " queries equal to the enumeration\n";
  return tally;
}

inline reference::World doubled(const reference::World& w) {
  reference::World d;
  d.w = 2 * w.w;
  d.h = 2 * w.h;
  d.occ.resize(size_t(d.w) * d.h);
  for (int y = 0; y < d.h; ++y) {
    for (int x = 0; x < d.w; ++x) d.occ[size_t(y) * d.w + x] = w.occ[size_t(y / 2) * w.w + x / 2];
  }
  d.finish();
  return d;
}

// argv: <inflated map.pgm> <testmap.pgm> <output folder> [timing repetitions] [random queries]
// `centres` plans on a map of doubled resolution given the original one, so that
// integer points of the doubled map can be the centres of cells; may be empty.
inline int run(const std::string& name,
               const Planner& planner,
               const std::function<Planner(const reference::World&)>& centres,
               int argc,
               char** argv) {
  if (argc < 4) {
    std::cerr << "usage: " << argv[0] << " <map.pgm> <testmap.pgm> <out> [repetitions] [queries]\n";
    return 2;
  }
  const std::string out = argv[3];
  const int repetitions = argc > 4 ? std::atoi(argv[4]) : 5;
  const int queries = argc > 5 ? std::atoi(argv[5]) : 50;
  const reference::World w = reference::loadPgm(argv[1], 128);
  const reference::Cuts cuts(w);
  const Pt start{350, 300};
  const std::vector<Pt> goals{{445, 428}, {320, 463}, {467, 299}, {111, 206}};
  std::cout << "== " << name << ": authors' map " << w.w << "x" << w.h << ", " << cuts.count
            << " obstacles, start (350,300)\n";

  bool accurate = true;
  std::ofstream paths(out + "/" + name + "_paths.csv");
  paths << "goal_x,goal_y,K,path,length_cells,points\n";
  for (const Pt g : goals) {
    if (!interior(w, g))
      throw std::runtime_error("goal inside an obstacle");
    reference::TautOracle oracle(w, start, g);
    for (int k = 1; k <= 4; ++k) {
      const std::vector<Path> truth = oracle.enumerate(size_t(k), true);
      const Answer a = isolated(planner, w, start, g, k, true, 120);
      const std::string why = compare(a, truth, w, cuts);
      accurate = accurate && why.empty();
      std::printf("[B] %s goal (%d,%d) K=%d: %s | Ray* [cells]:",
                  name.c_str(),
                  g.x,
                  g.y,
                  k,
                  why.empty() ? "equal" : why.c_str());
      for (double c : a.costs) std::printf(" %.6f", c);
      std::printf(" | enumeration:");
      for (const Path& p : truth) std::printf(" %.6f", reference::length(p));
      std::printf("\n");
      std::fflush(stdout);
      for (size_t i = 0; i < a.paths.size(); ++i) {
        paths << g.x << ',' << g.y << ',' << k << ',' << i + 1 << ',' << a.costs[i] << ',';
        for (const Pt& p : a.paths[i]) paths << p.x << ' ' << p.y << ' ';
        paths << '\n';
      }
    }
  }
  std::cout << "[B] " << name << ": " << (accurate ? "met" : "not met") << "\n";

  bool fast = true;
  if (!accurate)
    std::cout << "[D] " << name << ": not timed, because the paths are not right\n";
  std::ofstream times(out + "/" + name + "_times.csv");
  times << "goal_x,goal_y,K,repetition,raystar_ms,raystar_map_ms,baseline_ms,baseline_expanded\n";
  for (const Pt g : goals) {
    for (int k = 1; k <= 4 && accurate; ++k) {
      std::vector<double> mine;
      std::vector<double> conversion;
      std::vector<double> theirs;
      std::set<std::vector<int>> grid_words;
      std::set<std::vector<int>> ray_words;
      size_t expanded = 0;
      for (int r = 0; r < repetitions; ++r) {
        const Answer a = planner(w, start, g, k, true);
        mine.push_back(a.ms);
        conversion.push_back(a.map_ms);
        reference::World again = w;
        const auto t0 = std::chrono::steady_clock::now();
        again.finish();  // the baseline's own map preparation: components and cuts
        const reference::Cuts again_cuts(again);
        const reference::GridResult b =
          reference::gridBaseline(again, again_cuts, start, g, size_t(k));
        theirs.push_back(
          std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
        expanded = b.expanded;
        for (const auto& p : b.paths) grid_words.insert(p.word);
        for (const Path& p : a.paths) ray_words.insert(reference::homotopyWord(cuts, p));
        times << g.x << ',' << g.y << ',' << k << ',' << r + 1 << ',' << mine.back() << ','
              << a.map_ms << ',' << theirs.back() << ',' << expanded << '\n';
      }
      const double ratio = median(mine) / median(theirs);
      fast = fast && ratio <= 0.07;
      std::printf(
        "[D] %s goal (%d,%d) K=%d: Ray* %.2f ms (map %.2f), our own grid search %.1f ms (%zu "
        "states), ratio %.2f %%, "
        "same classes: %s\n",
        name.c_str(),
        g.x,
        g.y,
        k,
        median(mine),
        median(conversion),
        median(theirs),
        expanded,
        100.0 * ratio,
        grid_words == ray_words ? "yes" : "no");
      std::fflush(stdout);
    }
  }
  fast = fast && accurate;
  std::cout << "[D] " << name << ": " << (fast ? "met" : "not met") << "\n";

  if (queries > 0) {
    const reference::World t = reference::loadPgm(argv[2], 128);
    randomQueries(name + " authors' map, random goals", w, planner, true, 10, queries, true, 1);
    randomQueries(name + " testmap, random pairs", t, planner, true, 20, queries, false, 2);
    if (centres) {
      randomQueries(name + " authors' map, random goals", w, planner, false, 10, queries, true, 1);
      randomQueries(name + " testmap, random pairs", t, planner, false, 20, queries, false, 2);
      randomQueries(name + " testmap, random pairs of cell centres",
                    doubled(t),
                    centres(t),
                    true,
                    20,
                    queries,
                    false,
                    3,
                    true);
    }
  }
  if (!accurate)
    return 1;
  return fast ? 0 : 3;
}

}  // namespace runner
