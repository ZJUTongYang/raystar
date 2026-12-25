// Independent checks for k-shortest non-homotopic path planning on a grid.
// Nothing here uses Ray* or CGAL.
//
//  * World          binary grid, exact integer visibility tests
//  * TautOracle     exact k shortest locally shortest paths, enumerated over the
//                   tangent visibility graph (one taut path per homotopy class)
//  * homotopyWord   reduced word of the crossings with one ray per obstacle
//  * gridBaseline   A* over (cell, homotopy word), after Bhattacharya et al. 2012
//                   (own implementation, a stand-in for the authors' baseline)
//
// Coordinates: cell (x, y) covers [x, x+1] x [y, y+1]; y points up.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace reference {

struct Pt {
  int x = 0;
  int y = 0;
  bool operator==(const Pt& o) const {
    return x == o.x && y == o.y;
  }
};
using Path = std::vector<Pt>;

inline int64_t cross(Pt a, Pt b) {
  return static_cast<int64_t>(a.x) * b.y - static_cast<int64_t>(a.y) * b.x;
}
inline Pt sub(Pt a, Pt b) {
  return {a.x - b.x, a.y - b.y};
}
inline double dist(Pt a, Pt b) {
  return std::hypot(double(a.x - b.x), double(a.y - b.y));
}
inline int sgn(int64_t v) {
  return (v > 0) - (v < 0);
}

struct World {
  int w = 0;
  int h = 0;
  std::vector<uint8_t> occ;    // 1 = obstacle
  std::vector<int> component;  // obstacle component per cell, -1 = free

  bool blocked(int x, int y) const {
    return x < 0 || y < 0 || x >= w || y >= h || occ[size_t(y) * w + x] != 0;
  }

  // Can a path run along the open segment a-b, touching obstacles at most?
  bool visible(Pt a, Pt b) const {
    const Pt d = sub(b, a);
    if (d.x == 0 || d.y == 0)
      return visibleAxis(a, b);
    const int sx = d.x > 0 ? 1 : -1;
    const int sy = d.y > 0 ? 1 : -1;
    const int64_t nx = std::abs(d.x);
    const int64_t ny = std::abs(d.y);
    int x = sx > 0 ? a.x : a.x - 1;
    int y = sy > 0 ? a.y : a.y - 1;
    int64_t ix = 0;
    int64_t iy = 0;
    while (true) {
      if (blocked(x, y))
        return false;
      const int64_t tx = (ix + 1) * ny;  // next vertical line, scaled by nx * ny
      const int64_t ty = (iy + 1) * nx;
      if (tx >= nx * ny && ty >= nx * ny)
        return true;
      if (tx < ty) {
        x += sx;
        ++ix;
      } else if (ty < tx) {
        y += sy;
        ++iy;
      } else {  // through a lattice point: no passage between two diagonal obstacles
        if (blocked(x + sx, y) && blocked(x, y + sy))
          return false;
        x += sx;
        y += sy;
        ++ix;
        ++iy;
      }
    }
  }

  void finish() {
    component.assign(occ.size(), -1);
    int next = 0;
    std::vector<int> stack;
    for (size_t s = 0; s < occ.size(); ++s) {
      if (occ[s] == 0 || component[s] >= 0)
        continue;
      stack.push_back(int(s));
      component[s] = next;
      while (!stack.empty()) {
        const int c = stack.back();
        stack.pop_back();
        for (int dy = -1; dy <= 1; ++dy) {
          for (int dx = -1; dx <= 1; ++dx) {
            const int x = c % w + dx;
            const int y = c / w + dy;
            if (x < 0 || y < 0 || x >= w || y >= h)
              continue;
            const int n = y * w + x;
            if (occ[n] != 0 && component[n] < 0) {
              component[n] = next;
              stack.push_back(n);
            }
          }
        }
      }
      ++next;
    }
  }

private:
  bool visibleAxis(Pt a, Pt b) const {
    const bool horizontal = a.y == b.y;
    const int lo = horizontal ? std::min(a.x, b.x) : std::min(a.y, b.y);
    const int hi = horizontal ? std::max(a.x, b.x) : std::max(a.y, b.y);
    bool prev_up = false;
    bool prev_down = false;
    for (int t = lo; t < hi; ++t) {
      const bool up = horizontal ? !blocked(t, a.y) : !blocked(a.x, t);
      const bool down = horizontal ? !blocked(t, a.y - 1) : !blocked(a.x - 1, t);
      if (!up && !down)
        return false;
      if (t > lo && !((prev_up && up) || (prev_down && down)))
        return false;
      prev_up = up;
      prev_down = down;
    }
    return true;
  }
};

// 8-bit binary PGM; cells darker than `occupied_below` are obstacles. The first
// image row is the top of the map.
inline World loadPgm(const std::string& file, int occupied_below) {
  std::ifstream in(file, std::ios::binary);
  std::string magic;
  int w = 0;
  int h = 0;
  int maximum = 0;
  in >> magic >> w >> h >> maximum;
  in.get();
  if (!in || magic != "P5" || maximum != 255)
    throw std::runtime_error("not an 8-bit PGM: " + file);
  std::vector<char> raw(size_t(w) * h);
  in.read(raw.data(), std::streamsize(raw.size()));
  if (!in)
    throw std::runtime_error("truncated PGM: " + file);
  World world;
  world.w = w;
  world.h = h;
  world.occ.assign(raw.size(), 0);
  for (int row = 0; row < h; ++row) {
    for (int x = 0; x < w; ++x) {
      if (static_cast<unsigned char>(raw[size_t(row) * w + x]) >= occupied_below)
        continue;
      world.occ[size_t(h - 1 - row) * w + x] = 1;
    }
  }
  for (int x = 0; x < w; ++x) world.occ[x] = world.occ[size_t(h - 1) * w + x] = 1;
  for (int y = 0; y < h; ++y) world.occ[size_t(y) * w] = world.occ[size_t(y) * w + w - 1] = 1;
  world.finish();
  return world;
}

inline double length(const Path& p) {
  double sum = 0.0;
  for (size_t i = 1; i < p.size(); ++i) sum += dist(p[i - 1], p[i]);
  return sum;
}

inline bool onSegment(Pt a, Pt b, Pt p) {
  return cross(sub(b, a), sub(p, a)) == 0 && std::min(a.x, b.x) <= p.x &&
         p.x <= std::max(a.x, b.x) && std::min(a.y, b.y) <= p.y && p.y <= std::max(a.y, b.y);
}

inline bool segmentsMeet(Pt a, Pt b, Pt c, Pt d) {
  const int o1 = sgn(cross(sub(b, a), sub(c, a)));
  const int o2 = sgn(cross(sub(b, a), sub(d, a)));
  const int o3 = sgn(cross(sub(d, c), sub(a, c)));
  const int o4 = sgn(cross(sub(d, c), sub(b, c)));
  if (o1 * o2 < 0 && o3 * o4 < 0)
    return true;
  return onSegment(a, b, c) || onSegment(a, b, d) || onSegment(c, d, a) || onSegment(c, d, b);
}

// True if two non-consecutive segments of the polyline cross or touch.
inline bool selfMeets(const Path& p) {
  for (size_t i = 0; i + 1 < p.size(); ++i) {
    for (size_t j = i + 2; j + 1 < p.size(); ++j) {
      if (segmentsMeet(p[i], p[i + 1], p[j], p[j + 1]))
        return true;
    }
  }
  return false;
}

class TautOracle {
public:
  // start and goal are lattice points in the interior of the free space.
  TautOracle(const World& world, Pt start, Pt goal) : w_(world) {
    const std::vector<uint8_t> reach = flood(start);
    v_ = {start, goal};
    q_ = {{0, 0}, {0, 0}};
    for (int y = 1; y < w_.h; ++y) {
      for (int x = 1; x < w_.w; ++x) {
        int count = 0;
        Pt quadrant;
        bool reachable = false;
        for (int k = 0; k < 4; ++k) {
          const int cx = x - (k & 1);
          const int cy = y - (k >> 1);
          if (w_.blocked(cx, cy)) {
            ++count;
            quadrant = {(k & 1) ? -1 : 1, (k >> 1) ? -1 : 1};
          } else {
            reachable = reachable || reach[size_t(cy) * w_.w + cx];
          }
        }
        if (count == 1 && reachable) {
          v_.push_back({x, y});
          q_.push_back(quadrant);
        }
      }
    }
    out_.resize(v_.size());
    for (size_t i = 0; i < v_.size(); ++i) {
      for (size_t j = i + 1; j < v_.size(); ++j) {
        const Pt d = sub(v_[j], v_[i]);
        if (!tangent(i, d) || !tangent(j, d) || !w_.visible(v_[i], v_[j]))
          continue;
        out_[i].push_back(int(j));
        out_[j].push_back(int(i));
      }
    }
    // Lower bound to the goal: shortest distance without the taut condition.
    h_.assign(v_.size(), std::numeric_limits<double>::infinity());
    using Item = std::pair<double, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> queue;
    h_[1] = 0.0;
    queue.push({0.0, 1});
    while (!queue.empty()) {
      const Item item = queue.top();
      queue.pop();
      if (item.first > h_[item.second])
        continue;
      for (int n : out_[item.second]) {
        const double c = item.first + dist(v_[item.second], v_[n]);
        if (c < h_[n]) {
          h_[n] = c;
          queue.push({c, n});
        }
      }
    }
  }

  size_t vertices() const {
    return v_.size();
  }
  bool exhausted() const {
    return exhausted_;
  }

  // The k shortest taut paths, or all up to max_length, in order of length.
  std::vector<Path> enumerate(size_t k,
                              bool allow_self_crossing,
                              double max_length = std::numeric_limits<double>::infinity(),
                              size_t max_nodes = 20000000) {
    struct Node {
      int vertex;
      int parent;
      double g;
    };
    std::vector<Node> tree{{0, -1, 0.0}};
    using Item = std::pair<double, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> open;
    if (std::isfinite(h_[0]))
      open.push({h_[0], 0});
    std::vector<Path> result;
    exhausted_ = false;
    while (!open.empty() && result.size() < k) {
      const Item item = open.top();
      open.pop();
      if (item.first > max_length)
        break;
      const Node node = tree[item.second];
      if (node.vertex == 1) {
        Path p;
        for (int n = item.second; n >= 0; n = tree[n].parent) p.push_back(v_[tree[n].vertex]);
        std::reverse(p.begin(), p.end());
        result.push_back(p);
        continue;
      }
      if (tree.size() > max_nodes)
        throw std::runtime_error("oracle: too many nodes");
      for (int n : out_[node.vertex]) {
        if (n == 0)
          continue;
        if (node.parent >= 0 && !tautTurn(tree[node.parent].vertex, node.vertex, n))
          continue;
        if (!allow_self_crossing && meetsEarlier(tree, item.second, v_[n]))
          continue;
        const double g = node.g + dist(v_[node.vertex], v_[n]);
        if (g + h_[n] > max_length + 1e-9)
          continue;
        tree.push_back({n, item.second, g});
        open.push({g + h_[n], int(tree.size()) - 1});
      }
    }
    exhausted_ = result.size() < k;
    return result;
  }

private:
  std::vector<uint8_t> flood(Pt start) const {
    std::vector<uint8_t> reach(w_.occ.size(), 0);
    std::vector<Pt> stack{start};
    while (!stack.empty()) {
      const Pt c = stack.back();
      stack.pop_back();
      if (w_.blocked(c.x, c.y) || reach[size_t(c.y) * w_.w + c.x])
        continue;
      reach[size_t(c.y) * w_.w + c.x] = 1;
      stack.push_back({c.x + 1, c.y});
      stack.push_back({c.x - 1, c.y});
      stack.push_back({c.x, c.y + 1});
      stack.push_back({c.x, c.y - 1});
    }
    return reach;
  }

  // The line through vertex i with direction d leaves the obstacle on one side.
  bool tangent(size_t i, Pt d) const {
    const Pt q = q_[i];
    return q.x == 0 || int64_t(d.x) * q.x * d.y * q.y <= 0;
  }

  bool tautTurn(int a, int b, int c) const {
    const Pt d1 = sub(v_[b], v_[a]);
    const Pt d2 = sub(v_[c], v_[b]);
    const int side = sgn(cross(d1, q_[b]));
    return sgn(cross(d1, d2)) == side && sgn(cross(d2, q_[b])) == side;
  }

  template <class Tree>
  bool meetsEarlier(const Tree& tree, int leaf, Pt next) const {
    const Pt from = v_[tree[leaf].vertex];
    int b = tree[leaf].parent;
    while (b >= 0 && tree[b].parent >= 0) {
      const int a = tree[b].parent;
      if (segmentsMeet(v_[tree[a].vertex], v_[tree[b].vertex], from, next))
        return true;
      b = a;
    }
    return false;
  }

  const World& w_;
  std::vector<Pt> v_;
  std::vector<Pt> q_;  // direction of the obstacle quadrant, (0,0) for start and goal
  std::vector<std::vector<int>> out_;
  std::vector<double> h_;
  bool exhausted_ = false;
};

// One cut per obstacle component not connected to the border: the vertical ray
// going up from one of its cells, at x = column + 0.5 + a small distinct offset.
struct Cuts {
  struct Cut {
    double x;
    double y;
    int id;
  };
  std::vector<std::vector<Cut>> column;  // sorted by x inside each column
  int count = 0;

  explicit Cuts(const World& w) : column(size_t(w.w)) {
    const int border = w.component[0];
    std::vector<char> seen(size_t(*std::max_element(w.component.begin(), w.component.end())) + 1,
                           0);
    for (int y = 0; y < w.h; ++y) {
      for (int x = 0; x < w.w; ++x) {
        const int c = w.component[size_t(y) * w.w + x];
        if (c < 0 || c == border || seen[c])
          continue;
        seen[c] = 1;
        ++count;
        column[x].push_back({x + 0.5 + 1e-6 * count, y + 0.5, count});
      }
    }
    for (auto& cuts : column) {
      std::sort(cuts.begin(), cuts.end(), [](const Cut& a, const Cut& b) { return a.x < b.x; });
    }
  }
};

inline std::vector<int> homotopyWord(const Cuts& cuts,
                                     const std::vector<std::pair<double, double>>& p) {
  std::vector<int> word;
  const auto add = [&word](int letter) {
    if (!word.empty() && word.back() == -letter) {
      word.pop_back();
    } else {
      word.push_back(letter);
    }
  };
  for (size_t i = 1; i < p.size(); ++i) {
    const auto a = p[i - 1];
    const auto b = p[i];
    if (a.first == b.first)
      continue;
    const bool right = b.first > a.first;
    const double lo = std::min(a.first, b.first);
    const double hi = std::max(a.first, b.first);
    const int c0 = std::max(0, int(std::floor(lo)));
    const int c1 = std::min(int(cuts.column.size()) - 1, int(std::floor(hi)));
    const auto visit = [&](const Cuts::Cut& cut) {
      if (cut.x <= lo || cut.x >= hi)
        return;
      const double y = a.second + (b.second - a.second) * (cut.x - a.first) / (b.first - a.first);
      if (y > cut.y)
        add(right ? cut.id : -cut.id);
    };
    if (right) {
      for (int c = c0; c <= c1; ++c) {
        for (const auto& cut : cuts.column[c]) visit(cut);
      }
    } else {
      for (int c = c1; c >= c0; --c) {
        for (auto it = cuts.column[c].rbegin(); it != cuts.column[c].rend(); ++it) visit(*it);
      }
    }
  }
  return word;
}

inline std::vector<int> homotopyWord(const Cuts& cuts, const Path& p) {
  std::vector<std::pair<double, double>> q;
  for (const Pt& a : p) q.emplace_back(a.x, a.y);
  return homotopyWord(cuts, q);
}

struct GridPath {
  double cost = 0.0;
  std::vector<int> word;
};

struct GridResult {
  std::vector<GridPath> paths;
  size_t expanded = 0;
};

// k cheapest homotopy classes of 8-connected walks between two cells.
inline GridResult gridBaseline(
  const World& w, const Cuts& cuts, Pt start, Pt goal, size_t k, size_t max_expanded = 60000000) {
  struct Word {
    int parent;
    int letter;
  };
  std::vector<Word> words{{-1, 0}};
  std::unordered_map<uint64_t, int> child;
  const auto append = [&](int word, int letter) {
    if (words[word].letter == -letter)
      return words[word].parent;
    const uint64_t key = (uint64_t(uint32_t(word)) << 32) | uint32_t(letter + (1 << 20));
    const auto it = child.find(key);
    if (it != child.end())
      return it->second;
    words.push_back({word, letter});
    child.emplace(key, int(words.size()) - 1);
    return int(words.size()) - 1;
  };
  const double diagonal = std::sqrt(2.0);
  const auto heuristic = [&](int x, int y) {
    const int dx = std::abs(x - goal.x);
    const int dy = std::abs(y - goal.y);
    return std::max(dx, dy) + (diagonal - 1.0) * std::min(dx, dy);
  };
  struct Item {
    double f;
    double g;
    uint64_t state;
    bool operator<(const Item& o) const {
      return f > o.f;
    }
  };
  struct Record {
    double g;
    bool closed;
  };
  const uint64_t cells = uint64_t(w.w) * w.h;
  std::unordered_map<uint64_t, Record> best;
  std::priority_queue<Item> open;
  const uint64_t s = uint64_t(start.y) * w.w + start.x;
  best[s] = {0.0, false};
  open.push({heuristic(start.x, start.y), 0.0, s});
  GridResult result;
  while (!open.empty() && result.paths.size() < k) {
    const Item item = open.top();
    open.pop();
    Record& record = best[item.state];
    if (record.closed)
      continue;
    record.closed = true;
    if (++result.expanded > max_expanded)
      throw std::runtime_error("baseline: too many states");
    const int cell = int(item.state % cells);
    const int word = int(item.state / cells);
    const int x = cell % w.w;
    const int y = cell / w.w;
    if (x == goal.x && y == goal.y) {
      GridPath path;
      path.cost = item.g;
      for (int n = word; n > 0; n = words[n].parent) path.word.push_back(words[n].letter);
      std::reverse(path.word.begin(), path.word.end());
      result.paths.push_back(path);
    }
    for (int dy = -1; dy <= 1; ++dy) {
      for (int dx = -1; dx <= 1; ++dx) {
        if ((dx == 0 && dy == 0) || w.blocked(x + dx, y + dy))
          continue;
        if (dx != 0 && dy != 0 && w.blocked(x + dx, y) && w.blocked(x, y + dy))
          continue;
        int next = word;
        // Between the cell centres x+0.5 and x+1.5 only the cuts of column x are
        // met, just after x+0.5, so the height there is that of the left cell.
        if (dx > 0) {
          for (const auto& cut : cuts.column[x]) {
            if (y + 0.5 > cut.y)
              next = append(next, cut.id);
          }
        } else if (dx < 0) {
          const auto& column = cuts.column[x - 1];
          for (auto it = column.rbegin(); it != column.rend(); ++it) {
            if (y + dy + 0.5 > it->y)
              next = append(next, -it->id);
          }
        }
        const uint64_t state = uint64_t(next) * cells + uint64_t(y + dy) * w.w + (x + dx);
        const double g = item.g + (dx != 0 && dy != 0 ? diagonal : 1.0);
        const auto found = best.find(state);
        if (found != best.end() && found->second.g <= g)
          continue;
        best[state] = {g, false};
        open.push({g + heuristic(x + dx, y + dy), g, state});
      }
    }
  }
  return result;
}

}  // namespace reference
