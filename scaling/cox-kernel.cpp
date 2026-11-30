#include <Rcpp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <limits>
#include <utility>
#include <vector>

using namespace Rcpp;

namespace coxscaling {
struct State {
  double z;
  int v;
};

struct Piece {
  State start;
  std::vector<double> flips;
};

struct Channel {
  std::vector<Piece> cells;
  std::vector<std::vector<double>> observations;
  double slope, log_intercept;
  State terminal;
};

struct Work {
  double proposed = 0, accepted = 0, moved = 0, rate_terms = 0;
};

void require(bool condition, const char* message) {
  if (!condition) stop(message);
}

State advance(State state, double time) {
  state.z += state.v * time;
  return state;
}

State follow(const Piece& piece, double a, double b) {
  State state = piece.start;
  double last = a;
  for (double event : piece.flips) {
    if (event >= b) break;
    state = advance(state, event - last);
    state.v = -state.v;
    last = event;
  }
  return advance(state, b - last);
}

Piece concatenate(const Channel& channel, size_t first, size_t last) {
  Piece out{channel.cells[first].start, channel.cells[first].flips};
  if (last - first == 2) {
    const auto& additional = channel.cells[first + 1].flips;
    out.flips.insert(out.flips.end(), additional.begin(), additional.end());
  }
  return out;
}

bool same_piece(const Piece& lhs, const Piece& rhs) {
  return lhs.start.z == rhs.start.z && lhs.start.v == rhs.start.v && lhs.flips == rhs.flips;
}

Piece reference_free(State start, double h, double q, bool reverse) {
  if (reverse) start.v = -start.v;
  Piece path{start, {}};
  for (double t = R::rexp(1 / q); t < h; t += R::rexp(1 / q)) path.flips.push_back(t);
  if (reverse) {
    path.start = follow(path, 0, h);
    path.start.v = -path.start.v;
    std::reverse(path.flips.begin(), path.flips.end());
    for (double& t : path.flips) t = h - t;
  }
  return path;
}

Piece reference_bridge(State start, State end, double h, double q) {
  const double forward = (h + start.v * (end.z - start.z)) / 2;
  const double backward = h - forward;
  const double tolerance = 128 * std::numeric_limits<double>::epsilon() *
    (1 + h + std::abs(start.z) + std::abs(end.z));
  require(forward >= -tolerance && backward >= -tolerance,
          "Unreachable telegraph bridge endpoint.");
  if (std::abs(backward) <= tolerance && end.v == start.v) return Piece{start, {}};
  require(forward > 0 && backward > 0, "Incompatible ballistic bridge endpoint.");

  // Conditional Poisson-pair rejection, preserving the benchmark's RNG sequence.
  const int shift = start.v == end.v ? 1 : 0;
  const double mean = q * std::sqrt(forward * backward);
  const int mode = std::max(shift, int(std::floor(mean)));
  const double envelope = R::dpois(mode, mean, true);
  int count = 0;
  bool accepted = false;
  for (int attempt = 0; attempt < 1000000; ++attempt) {
    count = static_cast<int>(R::rpois(mean));
    if (std::log(R::runif(0, 1)) <= R::dpois(count + shift, mean, true) - envelope) {
      accepted = true;
      break;
    }
  }
  require(accepted, "Telegraph bridge count sampler failed.");

  // Independently partition the time spent in the start and opposite directions.
  const int n_forward = count + 1 + shift, n_backward = count + 1;
  std::vector<double> dt_forward(n_forward), dt_backward(n_backward);
  double total_forward = 0, total_backward = 0;
  for (double& t : dt_forward) { t = R::rexp(1); total_forward += t; }
  for (double& t : dt_backward) { t = R::rexp(1); total_backward += t; }
  for (double& t : dt_forward) t *= forward / total_forward;
  for (double& t : dt_backward) t *= backward / total_backward;
  Piece path{start, {}};
  double time = 0;
  for (int i = 0; i < n_forward + n_backward - 1; ++i) {
    time += i % 2 == 0 ? dt_forward[i / 2] : dt_backward[i / 2];
    path.flips.push_back(time);
  }
  return path;
}

Piece proposal(const Channel& channel, const Piece& current, const std::vector<double>& grid,
               size_t first, size_t last, double q, bool free_left, bool free_right) {
  const double a = grid[first], h = grid[last] - a;
  Piece out;
  if (free_left) {
    out = reference_free(channel.cells[last].start, h, q, true);
  } else if (free_right) {
    out = reference_free(current.start, h, q, false);
  } else {
    if (current.flips.empty()) return current;
    const State end = last == channel.cells.size() ? channel.terminal : channel.cells[last].start;
    out = reference_bridge(current.start, end, h, q);
    require(!out.flips.empty(), "Unexpected ballistic result for a nonballistic bridge.");
  }
  for (double& event : out.flips) event += a;
  return out;
}

void replace(Channel& channel, Piece candidate, const std::vector<double>& grid,
             size_t first, size_t last, bool free_right) {
  if (free_right) channel.terminal = follow(candidate, grid[first], grid[last]);
  if (last - first == 1) {
    channel.cells[first] = std::move(candidate);
    return;
  }
  const double midpoint = grid[first + 1];
  const State middle = follow(candidate, grid[first], midpoint);
  const auto split = std::lower_bound(candidate.flips.begin(), candidate.flips.end(), midpoint);
  require(split == candidate.flips.end() || *split != midpoint, "Switch on a fixed mesh boundary.");
  channel.cells[first + 1] = Piece{middle, std::vector<double>(split, candidate.flips.end())};
  candidate.flips.erase(split, candidate.flips.end());
  channel.cells[first] = std::move(candidate);
}

// Integral of the positive part of a linear function with endpoint values a and b.
double positive_area(double a, double b, double h) {
  if (a >= 0 && b >= 0) return .5 * h * (a + b);
  if (a <= 0 && b <= 0) return 0;
  const double top = std::max(a, b);
  return .5 * h * top * (top / std::abs(b - a));
}

double cox_integral(State start, double duration, const Channel& channel) {
  if (duration == 0) return 0;
  const double a = channel.log_intercept + channel.slope * start.z;
  const double b = channel.slope * start.v * duration;
  if (std::abs(b) < 1e-8) return std::exp(a) * duration * (1 + b / 2 + b * b / 6);
  // Use the larger endpoint to avoid overflow in expm1(b).
  return b > 0 ? std::exp(a + b) * duration * (-std::expm1(-b)) / b
               : std::exp(a) * duration * std::expm1(b) / b;
}

double observation_score(const Piece& piece, const Channel& channel, const std::vector<double>& grid,
                         size_t first, size_t last) {
  const double a = grid[first], b = grid[last];
  State state = piece.start;
  double time = a, score = 0;
  size_t next = 0;
  for (size_t cell = first; cell < last; ++cell) {
    for (double event : channel.observations[cell]) {
      while (next < piece.flips.size() && piece.flips[next] <= event) {
        const double elapsed = piece.flips[next++] - time;
        score -= cox_integral(state, elapsed, channel);
        state = advance(state, elapsed);
        state.v = -state.v;
        time += elapsed;
      }
      score += channel.slope * advance(state, event - time).z;
    }
  }
  while (next < piece.flips.size()) {
    const double elapsed = piece.flips[next++] - time;
    score -= cox_integral(state, elapsed, channel);
    state = advance(state, elapsed);
    state.v = -state.v;
    time += elapsed;
  }
  return score - cox_integral(state, b - time, channel);
}

double diagonal_score(const std::vector<Piece>& pieces, double a, double b,
                      double gamma, double log_q, bool free_left, Work& work) {
  double score = 0;
  for (const auto& piece : pieces) {
    State state = piece.start;
    double time = a;
    if (free_left) score -= .5 * state.z * state.z;
    for (double event : piece.flips) {
      const double h = event - time, start = state.v * state.z;
      const double end = start + h;
      score += std::log(gamma + std::max(0.0, end)) - log_q - positive_area(start, end, h);
      state = advance(state, h);
      state.v = -state.v;
      time = event;
    }
    const double h = b - time, start = state.v * state.z;
    score -= positive_area(start, start + h, h);
    work.rate_terms += piece.flips.size() + 1;
  }
  return score;
}

double dense_score(const std::vector<Piece>& pieces, const NumericMatrix& Q, double a, double b,
                   double gamma, double log_q, bool free_left, Work& work) {
  const size_t p = pieces.size();
  std::vector<int> signs(p);
  std::vector<std::pair<double, size_t>> events;
  for (size_t d = 0; d < p; ++d) {
    signs[d] = pieces[d].start.v;
    for (double event : pieces[d].flips) events.emplace_back(event, d);
  }
  std::sort(events.begin(), events.end());
  std::vector<double> g(p, 0), slope(p, 0);
  for (size_t k = 0; k < p; ++k) {
    const double* column = &Q(0, k);
    for (size_t d = 0; d < p; ++d) {
      g[d] += column[d] * pieces[k].start.z;
      slope[d] += column[d] * signs[k];
    }
  }
  double time = a, score = 0;
  if (free_left) for (size_t d = 0; d < p; ++d) score -= .5 * pieces[d].start.z * g[d];
  auto advance_all = [&](double right) {
    const double h = right - time;
    for (size_t d = 0; d < p; ++d) {
      const double next = g[d] + h * slope[d];
      score -= positive_area(signs[d] * g[d], signs[d] * next, h);
      g[d] = next;
    }
    time = right;
  };
  for (const auto& event : events) {
    const size_t mark = event.second;
    advance_all(event.first);
    score += std::log(gamma + std::max(0.0, signs[mark] * g[mark])) - log_q;
    const double change = -2 * signs[mark];
    const double* column = &Q(0, mark);
    for (size_t d = 0; d < p; ++d) slope[d] += change * column[d];
    signs[mark] = -signs[mark];
  }
  advance_all(b);
  work.rate_terms += p * (events.size() + 1);
  return score;
}

void update(std::vector<Channel>& channels, const NumericMatrix& Q, const std::vector<double>& grid,
            size_t first, size_t last, double gamma, double q, bool diagonal,
            bool free_left, bool free_right, Work& work) {
  const double a = grid[first], b = grid[last], log_q = std::log(q);
  std::vector<Piece> old, candidate;
  old.reserve(channels.size());
  candidate.reserve(channels.size());
  bool different = false;
  double likelihood_ratio = 0;
  for (const Channel& channel : channels) {
    old.push_back(concatenate(channel, first, last));
    candidate.push_back(proposal(channel, old.back(), grid, first, last, q, free_left, free_right));
    different = different || !same_piece(candidate.back(), old.back());
    likelihood_ratio += observation_score(candidate.back(), channel, grid, first, last) -
      observation_score(old.back(), channel, grid, first, last);
  }
  const auto score = [&](const std::vector<Piece>& pieces) {
    return diagonal ? diagonal_score(pieces, a, b, gamma, log_q, free_left, work) :
      dense_score(pieces, Q, a, b, gamma, log_q, free_left, work);
  };
  const double after = score(candidate), before = score(old);
  const double ratio = likelihood_ratio + after - before;
  ++work.proposed;
  if (std::log(R::runif(0, 1)) < ratio) {
    ++work.accepted;
    if (different) {
      ++work.moved;
      for (size_t d = 0; d < channels.size(); ++d) {
        replace(channels[d], std::move(candidate[d]), grid, first, last, free_right);
      }
    }
  }
}

void update_coordinate(std::vector<Channel>& channels, size_t coordinate,
                       const NumericMatrix& Q, const std::vector<double>& grid,
                       size_t first, size_t last, double gamma, double q,
                       bool free_left, bool free_right, Work& work) {
  auto& channel = channels[coordinate];
  Piece current = concatenate(channel, first, last);
  Piece candidate = proposal(channel, current, grid, first, last, q, free_left, free_right);
  const double log_u = std::log(R::runif(0, 1));
  ++work.proposed;
  if (same_piece(current, candidate)) {
    ++work.accepted;
    return;
  }

  double log_ratio = observation_score(candidate, channel, grid, first, last) -
    observation_score(current, channel, grid, first, last);
  std::vector<Piece> pieces;
  pieces.reserve(channels.size());
  for (size_t j = 0; j < channels.size(); ++j) {
    pieces.push_back(j == coordinate ? std::move(current) : concatenate(channels[j], first, last));
  }

  // The dense prior couples the changed coordinate to every switching rate.
  const double a = grid[first], b = grid[last], log_q = std::log(q);
  const double before = dense_score(pieces, Q, a, b, gamma, log_q, free_left, work);
  pieces[coordinate] = std::move(candidate);
  const double after = dense_score(pieces, Q, a, b, gamma, log_q, free_left, work);
  log_ratio += after - before;
  if (log_u < log_ratio) {
    replace(channel, std::move(pieces[coordinate]), grid, first, last, free_right);
    ++work.accepted;
    ++work.moved;
  }
}

} // namespace coxscaling

// [[Rcpp::export]]
List cox_timed_sweeps(NumericMatrix initial, List switches, List observations, NumericMatrix Q,
                      NumericVector log_alpha, double beta, double gamma, double T,
                      double block_duration, int sweeps, int warmup = 2,
                      bool coordinate_updates = false) {
  using namespace coxscaling;
  const size_t p = initial.nrow();
  require(p >= 1 && initial.ncol() == 2 && switches.size() == static_cast<R_xlen_t>(p) &&
            observations.size() == static_cast<R_xlen_t>(p) && Q.nrow() == initial.nrow() &&
            Q.ncol() == initial.nrow() && log_alpha.size() == static_cast<R_xlen_t>(p),
          "Inconsistent model dimension.");
  require(T > 0 && std::isfinite(T) && block_duration > 0 && std::isfinite(block_duration) &&
            gamma > 0 && std::isfinite(gamma) && std::isfinite(beta) && sweeps > 0 && warmup >= 0,
          "Invalid experiment settings.");
  const double cells = 2 * T / block_duration;
  const size_t n = std::round(cells);
  require(n >= 2 && std::abs(cells - n) < 1e-8, "T must be a multiple of the elementary cell duration.");
  const double q = gamma + 1 / std::sqrt(2 * 3.14159265358979323846);
  bool diagonal = true;
  for (size_t k = 0; k < p; ++k) {
    require(std::abs(Q(k, k) - 1) < 1e-12, "The benchmark expects unit precision diagonal.");
    for (size_t d = k + 1; d < p; ++d) {
      require(std::isfinite(Q(k, d)) && Q(k, d) == Q(d, k), "The precision must be finite and symmetric.");
      diagonal = diagonal && Q(k, d) == 0;
    }
  }
  std::vector<double> grid(n + 1);
  for (size_t j = 0; j <= n; ++j) grid[j] = T * j / n;
  std::vector<Channel> channel(p);
  double initial_switches = 0, observation_count = 0;
  for (size_t d = 0; d < p; ++d) {
    const auto flips = as<std::vector<double>>(switches[d]);
    const auto obs = as<std::vector<double>>(observations[d]);
    require(std::isfinite(initial(d, 0)) && (initial(d, 1) == 1 || initial(d, 1) == -1) &&
              std::isfinite(log_alpha[d]), "Invalid initial position, velocity, or Cox intercept.");
    State state{initial(d, 0), static_cast<int>(initial(d, 1))};
    channel[d].slope = beta;
    channel[d].log_intercept = log_alpha[d];
    channel[d].cells.reserve(n);
    channel[d].observations.resize(n);
    size_t k = 0, l = 0;
    for (size_t j = 0; j < n; ++j) {
      const double a = grid[j], b = grid[j + 1];
      Piece piece{state, {}};
      while (k < flips.size() && flips[k] < b) {
        require(flips[k] > (piece.flips.empty() ? a : piece.flips.back()),
                "Latent switches must be strictly ordered inside mesh cells.");
        piece.flips.push_back(flips[k++]);
      }
      while (l < obs.size() && obs[l] < b) {
        require(obs[l] >= a && (l == 0 || obs[l] > obs[l - 1]), "Cox observation times must be sorted.");
        channel[d].observations[j].push_back(obs[l++]);
      }
      state = follow(piece, a, b);
      channel[d].cells.push_back(std::move(piece));
    }
    require(k == flips.size() && l == obs.size(), "Events must lie inside the observation horizon.");
    channel[d].terminal = state;
    initial_switches += k;
    observation_count += l;
  }

  // Cross-check the dense scoring formula against the independent scalar calculation.
  if (diagonal) {
    std::vector<Piece> pieces;
    for (const auto& path : channel) pieces.push_back(concatenate(path, 0, 2));
    Work check;
    const double a = diagonal_score(pieces, 0, grid[2], gamma, std::log(q), true, check);
    const double b = dense_score(pieces, Q, 0, grid[2], gamma, std::log(q), true, check);
    require(std::abs(a - b) <= 1e-10 * (1 + std::abs(a)), "Dense and diagonal scores disagree on diagonal precision.");
  }
  const auto scan_blocks = [&](int coordinate, Work& work) {
    const auto step = [&](size_t first, size_t last, bool free_left, bool free_right) {
      if (coordinate < 0) {
        update(channel, Q, grid, first, last, gamma, q, diagonal, free_left, free_right, work);
      } else {
        update_coordinate(channel, coordinate, Q, grid, first, last, gamma, q, free_left, free_right, work);
      }
    };
    for (size_t parity = 0; parity < 2; ++parity) {
      std::vector<size_t> blocks;
      for (size_t j = parity; j + 2 <= n; j += 2) blocks.push_back(j);
      for (size_t j = blocks.size(); j > 1; --j) {
        const size_t k = static_cast<size_t>(R::runif(0, j));
        std::swap(blocks[j - 1], blocks[k]);
      }
      for (size_t j : blocks) step(j, j + 2, false, false);
    }
    step(n - 1, n, false, true);
    step(0, 1, true, false);
  };
  const auto sweep = [&](Work& work) {
    if (coordinate_updates) {
      for (size_t d = 0; d < p; ++d) scan_blocks(d, work);
    } else {
      scan_blocks(-1, work);
    }
  };
  Work untimed, timed;
  for (int i = 0; i < warmup; ++i) sweep(untimed);
  const std::clock_t cpu_start = std::clock();
  const auto wall_start = std::chrono::steady_clock::now();
  for (int i = 0; i < sweeps; ++i) sweep(timed);
  const double elapsed = static_cast<double>(std::clock() - cpu_start) / CLOCKS_PER_SEC;
  const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - wall_start).count();
  double endpoint_error = 0, final_switches = 0;
  for (const Channel& path : channel) {
    for (size_t j = 0; j < n; ++j) {
      const State right = follow(path.cells[j], grid[j], grid[j + 1]);
      const State expected = j + 1 == n ? path.terminal : path.cells[j + 1].start;
      require(right.v == expected.v, "Accepted path has a velocity discontinuity at a mesh boundary.");
      endpoint_error = std::max(endpoint_error, std::abs(right.z - expected.z));
      final_switches += path.cells[j].flips.size();
    }
  }
  require(endpoint_error < 1e-8, "Accepted path has a position discontinuity at a mesh boundary.");
  return List::create(_["elapsed_seconds"] = elapsed, _["wall_seconds"] = wall, _["timed_sweeps"] = sweeps,
    _["proposed"] = timed.proposed, _["accepted"] = timed.accepted, _["moved"] = timed.moved,
    _["rate_terms"] = timed.rate_terms, _["switches_initial"] = initial_switches,
    _["switches_final"] = final_switches, _["observations"] = observation_count,
    _["endpoint_error"] = endpoint_error, _["diagonal"] = diagonal,
    _["coordinate_updates"] = coordinate_updates);
}
