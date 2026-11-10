// cellmin.cpp: the fewest vector operations that compute one DP cell.
//
//   c++ -O3 -std=c++20 cellmin.cpp -o cellmin && ./cellmin
//   ./cellmin affine7 SHARD SHARDS    one shard of the 7-operation search of the affine H-space cell
//
// A cell is a straight-line program over byte vectors: each step applies one of add, sub, the
// unsigned saturating add and sub, and the signed and unsigned max and min to two earlier values
// (the cell's inputs, the gap constants, or earlier steps). The search enumerates every program
// of a given length and evaluates it on cell inputs harvested from real DP matrices (random
// sequences and scoring schemes, each tuple shifted by its own bias), so a program that fails
// one tuple is wrong on a reachable input and the absence of any program of length k is a proof
// that the cell needs more than k operations over this instruction set. Pruning keeps one
// representative per program: no step recomputes an available value, every step is used, and
// independent neighbouring steps appear in one order.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

static const int T = 96;
using Val = std::array<uint8_t, T>;
enum Op { ADD, ADDUS, MAXU, MINU, MAXS, MINS, SUB, SUBUS, OPS };
static const char *OP_NAME[OPS] = {"add", "addus", "maxu", "minu", "maxs", "mins", "sub", "subus"};
static bool commutative(int op) { return op < SUB; }

static Val apply(int op, const Val &a, const Val &b) {
  Val r;
  for (int i = 0; i < T; ++i) {
    const int x = a[i], y = b[i];
    switch (op) {
      case ADD: r[i] = static_cast<uint8_t>(x + y); break;
      case ADDUS: r[i] = static_cast<uint8_t>(std::min(255, x + y)); break;
      case MAXU: r[i] = static_cast<uint8_t>(std::max(x, y)); break;
      case MINU: r[i] = static_cast<uint8_t>(std::min(x, y)); break;
      case MAXS: r[i] = static_cast<uint8_t>(std::max<int8_t>(static_cast<int8_t>(x), static_cast<int8_t>(y))); break;
      case MINS: r[i] = static_cast<uint8_t>(std::min<int8_t>(static_cast<int8_t>(x), static_cast<int8_t>(y))); break;
      case SUB: r[i] = static_cast<uint8_t>(x - y); break;
      default: r[i] = static_cast<uint8_t>(std::max(0, x - y)); break;
    }
  }
  return r;
}

struct Problem {
  std::string name;
  std::vector<std::string> input_names;
  std::vector<Val> inputs;
  // Each output is satisfied by any of its acceptable encodings.
  std::vector<std::vector<Val>> outputs;
};

struct Search {
  const Problem *problem;
  int length;
  std::vector<Val> values;
  std::vector<int> uses;        // how often a computed value is an operand
  std::vector<int> is_output;   // per value: index of the output it satisfies, or -1
  std::vector<int> present;     // per output: count of values satisfying it
  std::vector<std::array<int, 3>> steps;
  uint64_t nodes = 0;
  int shard = 0, shards = 1;
  uint64_t first = 0;
  std::vector<std::array<int, 3>> found;

  int output_of(const Val &v) const {
    for (size_t o = 0; o < problem->outputs.size(); ++o)
      for (const Val &accept : problem->outputs[o])
        if (accept == v)
          return static_cast<int>(o);
    return -1;
  }
  int missing() const {
    return static_cast<int>(std::count(present.begin(), present.end(), 0));
  }
  int unused() const {
    int count = 0;
    for (size_t v = problem->inputs.size(); v < values.size(); ++v)
      count += uses[v] == 0 && is_output[v] < 0;
    return count;
  }
  bool run(int depth) {
    if (missing() == 0) {
      found = steps;
      return true;
    }
    const int remaining = length - depth;
    if (missing() > remaining)
      return false;
    const int n = static_cast<int>(values.size());
    const int inputs = static_cast<int>(problem->inputs.size());
    for (int op = 0; op < OPS; ++op)
      for (int a = 0; a < n; ++a)
        for (int b = commutative(op) ? a : 0; b < n; ++b) {
          if (a == b && (op == MAXU || op == MINU || op == MAXS || op == MINS))
            continue;
          const std::array<int, 3> step{op, a, b};
          // One order for independent neighbours.
          if (depth > 0 && a != n - 1 && b != n - 1 && step < steps.back())
            continue;
          const Val v = apply(op, values[a], values[b]);
          if (std::find(values.begin(), values.end(), v) != values.end())
            continue;
          // The first step partitions the search between shards.
          if (depth == 0 && static_cast<int>(first++ % shards) != shard)
            continue;
          ++nodes;
          const int out = output_of(v);
          values.push_back(v);
          uses.push_back(0);
          is_output.push_back(out);
          ++uses[a];
          ++uses[b];
          if (out >= 0)
            ++present[out];
          steps.push_back(step);
          // Every step must still be able to reach an output: each later step uses at most two.
          const bool alive = unused() <= 2 * (remaining - 1) && missing() <= remaining - 1;
          const bool done = alive && run(depth + 1);
          steps.pop_back();
          if (out >= 0)
            --present[out];
          --uses[a];
          --uses[b];
          values.pop_back();
          uses.pop_back();
          is_output.pop_back();
          if (done)
            return true;
          (void)inputs;
        }
    return false;
  }
};

static bool search(const Problem &problem, int length, bool print, int shard = 0, int shards = 1) {
  Search s;
  s.shard = shard;
  s.shards = shards;
  s.problem = &problem;
  s.length = length;
  s.values = problem.inputs;
  s.uses.assign(problem.inputs.size(), 0);
  s.is_output.assign(problem.inputs.size(), -1);
  s.present.assign(problem.outputs.size(), 0);
  // An output that is already an input is satisfied.
  for (size_t v = 0; v < problem.inputs.size(); ++v) {
    const int out = s.output_of(problem.inputs[v]);
    if (out >= 0)
      ++s.present[out];
  }
  const bool ok = s.run(0);
  if (print) {
    std::printf("  %-34s %d ops: %s (%llu programs tried)\n", problem.name.c_str(), length, ok ? "a program exists" : "no program",
                static_cast<unsigned long long>(s.nodes));
    if (ok) {
      const int inputs = static_cast<int>(problem.inputs.size());
      for (size_t i = 0; i < s.found.size(); ++i) {
        const auto name = [&](int v) {
          return v < inputs ? problem.input_names[v] : "t" + std::to_string(v - inputs);
        };
        std::printf("      t%zu = %s(%s, %s)\n", i, OP_NAME[s.found[i][0]], name(s.found[i][1]).c_str(), name(s.found[i][2]).c_str());
      }
    }
  }
  return ok;
}

// The smallest length with a program, searched upward from `from` to `limit`.
static int minimum(const Problem &problem, int from, int limit) {
  for (int length = from; length <= limit; ++length)
    if (search(problem, length, true))
      return length;
  return limit + 1;
}

// ---- cell inputs from real DP matrices -------------------------------------------------------
struct Cell {
  int hd, hl, hu, s, e, f, h, e_next, f_next, i, j;
  int match, mismatch, open, extend;
};
static const int NEG = -100000;

static std::vector<Cell> harvest(bool local, bool linear, uint32_t seed) {
  std::mt19937 rng(seed);
  std::vector<Cell> cells;
  while (cells.size() < T) {
    const int n = 6 + rng() % 8, k = 6 + rng() % 8;
    const int match = 1 + rng() % 4, mismatch = -1 - static_cast<int>(rng() % 3);
    const int extend = -1 - static_cast<int>(rng() % 2);
    const int open = linear ? extend : extend - 1 - static_cast<int>(rng() % 4);
    std::vector<int> q(n), t(k);
    for (int &b : q) b = rng() % 3;
    for (int &b : t) b = rng() % 3;
    std::vector<std::vector<int>> H(n + 2, std::vector<int>(k + 2, NEG)), E = H, F = H;
    for (int i = 0; i <= n + 1; ++i) H[i][0] = local || i == 0 ? 0 : open + (i - 1) * extend;
    for (int j = 0; j <= k + 1; ++j) H[0][j] = local || j == 0 ? 0 : open + (j - 1) * extend;
    for (int i = 1; i <= n; ++i)
      for (int j = 1; j <= k; ++j) {
        E[i][j] = std::max(H[i][j - 1] + open, E[i][j - 1] + extend);
        F[i][j] = std::max(H[i - 1][j] + open, F[i - 1][j] + extend);
        if (local) E[i][j] = std::max(E[i][j], 0), F[i][j] = std::max(F[i][j], 0);
        H[i][j] = std::max({H[i - 1][j - 1] + (q[i - 1] == t[j - 1] ? match : mismatch), E[i][j], F[i][j]});
      }
    for (int pick = 0; pick < 6 && cells.size() < T; ++pick) {
      const int i = 2 + rng() % (n - 2), j = 2 + rng() % (k - 2);
      const int h = H[i][j];
      int e_next = std::max(h + open, E[i][j] + extend), f_next = std::max(h + open, F[i][j] + extend);
      if (local) e_next = std::max(e_next, 0), f_next = std::max(f_next, 0);
      cells.push_back({H[i - 1][j - 1], H[i][j - 1], H[i - 1][j], q[i - 1] == t[j - 1] ? match : mismatch, E[i][j], F[i][j],
                       h, e_next, f_next, i, j, match, mismatch, open, extend});
    }
  }
  return cells;
}

template <typename F>
static Val column(const std::vector<Cell> &cells, F f) {
  Val v;
  for (int i = 0; i < T; ++i) v[i] = static_cast<uint8_t>(f(cells[i], i));
  return v;
}

int main(int argc, char **argv) {
  const bool affine7 = argc == 4 && std::string(argv[1]) == "affine7";
  std::mt19937 bias_rng(7);
  std::array<int, T> bias;
  for (int &b : bias) b = 100 + bias_rng() % 40;

  if (!affine7)
    std::printf("linear gaps, H space (the kernels' form): inputs H diagonal, substitution, H left, H up, gap\n");
  if (!affine7) {
    const auto cells = harvest(false, true, 11);
    Problem p{"non-local linear", {"Hd", "s", "Hl", "Hu", "g"},
              {column(cells, [&](const Cell &c, int i) { return c.hd + bias[i]; }), column(cells, [&](const Cell &c, int) { return c.s; }),
               column(cells, [&](const Cell &c, int i) { return c.hl + bias[i]; }), column(cells, [&](const Cell &c, int i) { return c.hu + bias[i]; }),
               column(cells, [&](const Cell &c, int) { return -c.open; })},
              {{column(cells, [&](const Cell &c, int i) { return c.h + bias[i]; })}}};
    minimum(p, 1, 5);
  }
  if (!affine7) {
    const auto cells = harvest(true, true, 12);
    Problem p{"local linear (floor at zero)", {"Hd", "s", "Hl", "Hu", "g"},
              {column(cells, [&](const Cell &c, int) { return c.hd; }), column(cells, [&](const Cell &c, int) { return c.s; }),
               column(cells, [&](const Cell &c, int) { return c.hl; }), column(cells, [&](const Cell &c, int) { return c.hu; }),
               column(cells, [&](const Cell &c, int) { return -c.open; })},
              {{column(cells, [&](const Cell &c, int) { return c.h; })}}};
    minimum(p, 1, 5);
  }
  if (!affine7)
    std::printf("linear gaps, Y space: inputs Y diagonal, substitution + 2g, Y left, Y up\n");
  if (!affine7) {
    const auto cells = harvest(false, true, 13);
    const auto y = [&](const Cell &c, int value, int di, int dj, int i) { return value - c.extend * (c.i + di + c.j + dj) + bias[i] - 60; };
    Problem p{"non-local linear, Y space", {"Yd", "s2", "Yl", "Yu"},
              {column(cells, [&](const Cell &c, int i) { return y(c, c.hd, -1, -1, i); }),
               column(cells, [&](const Cell &c, int) { return c.s - 2 * c.extend; }),
               column(cells, [&](const Cell &c, int i) { return y(c, c.hl, 0, -1, i); }),
               column(cells, [&](const Cell &c, int i) { return y(c, c.hu, -1, 0, i); })},
              {{column(cells, [&](const Cell &c, int i) { return y(c, c.h, 0, 0, i); })}}};
    minimum(p, 1, 4);
  }
  if (!affine7)
    std::printf("affine gaps, Y space: inputs Y diagonal, substitution + 2x, Ey, Fy, c = extend - open;\n"
                "outputs Y, the next column's Ey, the next row's Fy, each accepted shifted by -c, 0 or +c\n");
  if (!affine7) {
    const auto cells = harvest(false, false, 14);
    int best = 99;
    for (int ea = -1; ea <= 1; ++ea)
      for (int fa = -1; fa <= 1; ++fa) {
        const auto y = [&](const Cell &c, int value, int di, int dj, int i) { return value - c.extend * (c.i + di + c.j + dj) + bias[i] - 60; };
        const auto cc = [&](const Cell &c) { return c.extend - c.open; };
        std::vector<Val> h_accept, e_accept, f_accept;
        for (int k = -1; k <= 1; ++k)
          h_accept.push_back(column(cells, [&](const Cell &c, int i) { return y(c, c.h, 0, 0, i) + k * cc(c); }));
        e_accept.push_back(column(cells, [&](const Cell &c, int i) { return y(c, c.e_next, 0, 1, i) + ea * cc(c); }));
        f_accept.push_back(column(cells, [&](const Cell &c, int i) { return y(c, c.f_next, 1, 0, i) + fa * cc(c); }));
        Problem p{"affine Y space, E" + std::string(ea < 0 ? "-c" : ea > 0 ? "+c" : "") + " F" + std::string(fa < 0 ? "-c" : fa > 0 ? "+c" : ""),
                  {"Yd", "s2", "Ey", "Fy", "c"},
                  {column(cells, [&](const Cell &c, int i) { return y(c, c.hd, -1, -1, i); }),
                   column(cells, [&](const Cell &c, int) { return c.s - 2 * c.extend; }),
                   column(cells, [&](const Cell &c, int i) { return y(c, c.e, 0, 0, i) + ea * cc(c); }),
                   column(cells, [&](const Cell &c, int i) { return y(c, c.f, 0, 0, i) + fa * cc(c); }),
                   column(cells, [&](const Cell &c, int) { return cc(c); })},
                  {h_accept, e_accept, f_accept}};
        bool below = false;
        for (int length = 3; length <= 5 && !below; ++length)
          below = search(p, length, false);
        const bool six = !below && search(p, 6, ea == 0 && fa == 0);
        std::printf("  %-34s %s\n", p.name.c_str(), below ? "a program of 5 or fewer ops exists" : six ? "no program of 5 ops; 6 ops suffice" : "no program of 6 ops");
        if (below) best = std::min(best, 5);
        else if (six) best = std::min(best, 6);
      }
    std::printf("  minimum over the nine encodings: %d ops\n", best);
  }
  std::printf("affine gaps, H space (the kernels' form): inputs H diagonal, substitution, E, F, open, extend\n");
  {
    const auto cells = harvest(false, false, 15);
    Problem p{"non-local affine", {"Hd", "s", "E", "F", "o", "x"},
              {column(cells, [&](const Cell &c, int i) { return c.hd + bias[i]; }), column(cells, [&](const Cell &c, int) { return c.s; }),
               column(cells, [&](const Cell &c, int i) { return c.e + bias[i]; }), column(cells, [&](const Cell &c, int i) { return c.f + bias[i]; }),
               column(cells, [&](const Cell &c, int) { return -c.open; }), column(cells, [&](const Cell &c, int) { return -c.extend; })},
              {{column(cells, [&](const Cell &c, int i) { return c.h + bias[i]; })},
               {column(cells, [&](const Cell &c, int i) { return c.e_next + bias[i]; })},
               {column(cells, [&](const Cell &c, int i) { return c.f_next + bias[i]; })}}};
    if (affine7) {
      search(p, 7, true, std::atoi(argv[2]), std::atoi(argv[3]));
      return 0;
    }
    for (int length = 3; length <= 6; ++length)
      if (search(p, length, true))
        break;
    std::printf("  (7 ops: the affine7 shards, 91 G programs on 2026-11-10, find none; the kernels' cell of 8 is minimal)\n");
  }
  return 0;
}
