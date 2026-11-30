// The unchanged exact diffusion implementation supplies Brownian layers,
// certified containment coins, physical-X parameter updates and OU helpers.
#include "diffusion_core.h"

// [[Rcpp::plugins(cpp11)]]
namespace ddcp_mh {
using namespace ddcp;
struct AugSegment {
  Segment s;
  int layer_index;
  double inner_L, inner_U;
  std::vector<double> pt;
};
using Cell = std::vector<AugSegment>;
struct State {
  std::vector<double> tau, ax, eventx;
  std::vector<Cell> cells;
};
struct Proposal {
  int left, right;
  std::vector<Cell> cells;
  std::vector<std::pair<int, double>> anchors, events;
};
struct MHCounter {
  long long updates = 0, accepted = 0, zero_weights = 0;
  long long endpoint_updates = 0, endpoint_accepted = 0;
  long long interior_updates = 0, interior_accepted = 0;
  long long initialization_proposals = 0, initialization_retries = 0;
  long long remainder_trials = 0, remainder_coins = 0;
};

// On a unit-Poisson reference measure the augmented target contributes
// exp(-h*upper) product(upper-phi). The candidate uses PP(rate=upper-lower),
// so its target/proposal weight is exp(-h*lower) product((upper-phi)/rate).
// The tiny positive rate floor is an exact choice of proposal rate: the
// exponent below uses upper-rate, not the unfloored lower bound.
double segment_weight(const AugSegment& z, const Param& p, double xmin) {
  const auto& s = z.s;
  auto bound = phi_bounds(s.L, s.U, p, true, xmin);
  double rate = std::max(1e-12, bound.hi - bound.lo);
  double ans = -(s.t1 - s.t0) * (bound.hi - rate);
  for (double x : s.xp) {
    double value = bound.hi - phi(x, p, true);
    if (!(value > 0) || !std::isfinite(value)) return R_NegInf;
    ans += std::log(value) - std::log(rate);
  }
  return ans;
}
double cells_weight(const std::vector<Cell>& cells, int left, int right,
                    const Param& p, double xmin) {
  double ans = 0;
  for (int c = left; c <= right; ++c)
    for (const auto& s : cells[c]) {
      double w = segment_weight(s, p, xmin);
      if (!std::isfinite(w)) return R_NegInf;
      ans += w;
    }
  return ans;
}

// The residual event likelihood is retained in MH when the Gaussian tilt is
// reduced. This proposal choice never truncates a target density or path.
double event_tilt_fraction(double t0, double t1, const std::vector<double>& ev,
                           const Param& p) {
  auto lo = std::upper_bound(ev.begin(), ev.end(), t0),
       hi = std::lower_bound(ev.begin(), ev.end(), t1);
  double h = t1 - t0, max_cov = 0;
  for (auto t = lo; t != hi; ++t) {
    double sum = 0;
    for (auto e = lo; e != hi; ++e)
      sum += (std::min(*t, *e) - t0) - (*t - t0) * (*e - t0) / h;
    max_cov = std::max(max_cov, sum);
  }
  double shift = slope(p) * slope(p) * max_cov;
  return shift > 2. ? 2. / shift : 1.;
}
double residual_events(const std::vector<double>& values, int first, int last,
                       const Param& p, double fraction) {
  double sum = 0;
  for (int j = first; j < last; ++j) sum += values[j];
  return (1. - fraction) * slope(p) * sum;
}
Proposal propose(const State& st, int left, int right, bool first, bool last,
                 const std::vector<double>& ev, const Param& p, double dl,
                 double xmin, Counter& count) {
  Proposal out;
  out.left = left;
  out.right = right;
  out.cells.resize(right - left + 1);
  double t0 = st.tau[left], t1 = st.tau[right + 1], h = t1 - t0;
  double x0 = first ? endpoint(st.ax[right + 1], h, p, true) : st.ax[left];
  double x1 = last ? endpoint(x0, h, p, false) : st.ax[right + 1];
  if (first) out.anchors.push_back({left, x0});
  if (last) out.anchors.push_back({right + 1, x1});
  std::vector<Query> knot_queries;
  auto elo = std::upper_bound(ev.begin(), ev.end(), t0);
  auto ehi = std::lower_bound(ev.begin(), ev.end(), t1);
  for (auto it = elo; it != ehi; ++it)
    knot_queries.push_back({*it, 0, int(it - ev.begin())});
  if ((first || last) && elo != ehi)
    stop("MH endpoint cell must contain no events");
  for (int a = left + 1; a <= right; ++a)
    knot_queries.push_back({st.tau[a], 1, a});
  std::sort(knot_queries.begin(), knot_queries.end(), query_less);
  std::vector<double> qt;
  for (auto q : knot_queries) qt.push_back(q.t);
  auto qx = bb(qt, t0, x0, t1, x1);
  double fraction = event_tilt_fraction(t0, t1, ev, p);
  // Joint exponential tilt by observed-event values. Midpoint anchors are
  // queried too, but only observed events enter the covariance shift.
  for (size_t k = 0; k < qt.size(); ++k) {
    double shift = 0;
    for (auto it = elo; it != ehi; ++it)
      shift += (std::min(qt[k], *it) - t0) - (qt[k] - t0) * (*it - t0) / h;
    qx[k] += fraction * slope(p) * shift;
    if (knot_queries[k].kind == 0)
      out.events.push_back({knot_queries[k].index, qx[k]});
    else
      out.anchors.push_back({knot_queries[k].index, qx[k]});
  }
  std::vector<double> kt{t0}, kx{x0};
  kt.insert(kt.end(), qt.begin(), qt.end());
  kx.insert(kx.end(), qx.begin(), qx.end());
  kt.push_back(t1);
  kx.push_back(x1);
  int cell = left;
  for (size_t j = 1; j < kt.size(); ++j) {
    while (cell < right && kt[j - 1] >= st.tau[cell + 1]) ++cell;
    double dt = kt[j] - kt[j - 1];
    if (!(dt > 0)) stop("Coincident MH anchor/event times");
    double step = dl * std::sqrt(dt);
    double a = std::max((2 * std::sqrt(dt) - std::abs(kx[j] - kx[j - 1])) / 2,
                        .1 * std::sqrt(dt));
    int I = layer(dt, kx[j - 1], kx[j], a, step, count);
    double w = a + (I - 1) * step, previous = I == 1 ? 0 : w - step;
    AugSegment z;
    z.s = {kt[j - 1],
           kt[j],
           kx[j - 1],
           kx[j],
           std::min(kx[j - 1], kx[j]) - w,
           std::max(kx[j - 1], kx[j]) + w,
           {}};
    z.layer_index = I;
    z.inner_L = std::min(kx[j - 1], kx[j]) - previous;
    z.inner_U = std::max(kx[j - 1], kx[j]) + previous;
    auto bounds = phi_bounds(z.s.L, z.s.U, p, true, xmin);
    double rate = std::max(1e-12, bounds.hi - bounds.lo), mean = rate * dt;
    if (!std::isfinite(mean) || mean > 1e7)
      stop("Excessive exact MH Poisson rate; reduce bridge width");
    int np = R::rpois(mean);
    count.poisson += np;
    for (int k = 0; k < np; ++k) z.pt.push_back(z.s.t0 + unif() * dt);
    std::sort(z.pt.begin(), z.pt.end());
    z.s.xp = xlayer(z.s.t0, z.s.x0, z.s.t1, z.s.x1, I, a, step, z.pt, count);
    out.cells[cell - left].push_back(std::move(z));
  }
  return out;
}
void install(State& st, Proposal&& proposal) {
  for (auto x : proposal.anchors) st.ax[x.first] = x.second;
  for (auto x : proposal.events) st.eventx[x.first] = x.second;
  for (int c = proposal.left; c <= proposal.right; ++c)
    st.cells[c] = std::move(proposal.cells[c - proposal.left]);
}
void update(State& st, int left, int right, bool first, bool last,
            const std::vector<double>& ev, const Param& p, double dl,
            double xmin, Counter& count, MHCounter& mc) {
  ++mc.updates;
  ++count.proposals;
  bool edge = first || last;
  if (edge)
    ++mc.endpoint_updates;
  else
    ++mc.interior_updates;
  double old_weight = cells_weight(st.cells, left, right, p, xmin);
  if (!std::isfinite(old_weight))
    stop("Current MH augmented path has nonfinite weight");
  double fraction = event_tilt_fraction(st.tau[left], st.tau[right + 1], ev, p);
  auto elo = std::upper_bound(ev.begin(), ev.end(), st.tau[left]);
  auto ehi = std::lower_bound(ev.begin(), ev.end(), st.tau[right + 1]);
  old_weight += residual_events(st.eventx, int(elo - ev.begin()),
                                int(ehi - ev.begin()), p, fraction);
  auto proposal = propose(st, left, right, first, last, ev, p, dl, xmin, count);
  double new_weight = cells_weight(proposal.cells, 0, right - left, p, xmin);
  for (auto e : proposal.events)
    new_weight += (1. - fraction) * slope(p) * e.second;
  if (!std::isfinite(new_weight)) ++mc.zero_weights;
  bool accept = std::isfinite(new_weight) &&
                std::log(unif()) < std::min(0., new_weight - old_weight);
  if (accept) {
    ++mc.accepted;
    if (edge)
      ++mc.endpoint_accepted;
    else
      ++mc.interior_accepted;
    install(st, std::move(proposal));
  }
  // Rejection leaves anchors, events, layers and Poisson auxiliaries intact.
}
Sweep parameter_state(const State& st) {
  Sweep s;
  s.x0 = st.ax.front();
  s.xT = st.ax.back();
  s.eventx = st.eventx;
  for (const auto& cell : st.cells)
    for (const auto& z : cell) s.segments.push_back(z.s);
  return s;
}

// The layer-conditioned conditional bridge kernel is defined inside this
// namespace.
#include "conditional_bridge.h"
std::vector<double> reveal_grid(const State& st,
                                const std::vector<double>& grid,
                                MHCounter& mc) {
  std::vector<double> out(grid.size());
  size_t gi = 0;
  for (const auto& cell : st.cells)
    for (const auto& z : cell) {
      std::vector<double> query;
      std::vector<size_t> ids;
      while (gi < grid.size() && grid[gi] <= z.s.t1) {
        if (grid[gi] < z.s.t0) stop("Grid point fell outside MH segment");
        if (grid[gi] == z.s.t0)
          out[gi] = z.s.x0;
        else if (grid[gi] == z.s.t1)
          out[gi] = z.s.x1;
        else {
          query.push_back(grid[gi]);
          ids.push_back(gi);
        }
        ++gi;
      }
      auto xx = reveal(z, query, mc);
      for (size_t k = 0; k < ids.size(); ++k) out[ids[k]] = xx[k];
    }
  if (gi != grid.size()) stop("Incomplete MH output grid");
  return out;
}
}  // namespace ddcp_mh

// Complete augmented state serialization is deliberately explicit: an RDS
// checkpoint is sufficient to resume without reconstructing or reinitializing
// any Poisson auxiliary, Brownian layer, fixed anchor, or adaptive covariance.
namespace ddcp_mh {
List encode_state(const State& s) {
  List cells(s.cells.size());
  for (size_t c = 0; c < s.cells.size(); ++c) {
    List segments(s.cells[c].size());
    for (size_t j = 0; j < s.cells[c].size(); ++j) {
      const auto& z = s.cells[c][j];
      segments[j] = List::create(
          _["t0"] = z.s.t0, _["t1"] = z.s.t1, _["x0"] = z.s.x0,
          _["x1"] = z.s.x1, _["L"] = z.s.L, _["U"] = z.s.U, _["xp"] = z.s.xp,
          _["pt"] = z.pt, _["layer_index"] = z.layer_index,
          _["inner_L"] = z.inner_L, _["inner_U"] = z.inner_U);
    }
    cells[c] = segments;
  }
  return List::create(_["tau"] = s.tau, _["ax"] = s.ax, _["eventx"] = s.eventx,
                      _["cells"] = cells);
}
State decode_state(const List& v) {
  State s;
  s.tau = as<std::vector<double>>(v["tau"]);
  s.ax = as<std::vector<double>>(v["ax"]);
  s.eventx = as<std::vector<double>>(v["eventx"]);
  List cells = v["cells"];
  s.cells.resize(cells.size());
  for (int c = 0; c < cells.size(); ++c) {
    List segments = cells[c];
    for (int j = 0; j < segments.size(); ++j) {
      List x = segments[j];
      AugSegment z;
      z.s = {as<double>(x["t0"]),
             as<double>(x["t1"]),
             as<double>(x["x0"]),
             as<double>(x["x1"]),
             as<double>(x["L"]),
             as<double>(x["U"]),
             as<std::vector<double>>(x["xp"])};
      z.pt = as<std::vector<double>>(x["pt"]);
      z.layer_index = as<int>(x["layer_index"]);
      z.inner_L = as<double>(x["inner_L"]);
      z.inner_U = as<double>(x["inner_U"]);
      if (z.pt.size() != z.s.xp.size())
        stop("Corrupted diffusion checkpoint: auxiliary dimensions");
      s.cells[c].push_back(std::move(z));
    }
  }
  if (s.tau.size() != s.ax.size() || s.cells.size() + 1 != s.tau.size())
    stop("Corrupted diffusion checkpoint: anchor dimensions");
  return s;
}
List encode_counter(const Counter& c, const MHCounter& m) {
  return List::create(
      _["proposals"] = double(c.proposals), _["layers"] = double(c.layers),
      _["skeletons"] = double(c.skeletons), _["poisson"] = double(c.poisson),
      _["updates"] = double(m.updates), _["accepted"] = double(m.accepted),
      _["zero_weights"] = double(m.zero_weights),
      _["endpoint_updates"] = double(m.endpoint_updates),
      _["endpoint_accepted"] = double(m.endpoint_accepted),
      _["interior_updates"] = double(m.interior_updates),
      _["interior_accepted"] = double(m.interior_accepted),
      _["initialization_proposals"] = double(m.initialization_proposals),
      _["initialization_retries"] = double(m.initialization_retries),
      _["remainder_trials"] = double(m.remainder_trials),
      _["remainder_coins"] = double(m.remainder_coins));
}
void decode_counter(const List& v, Counter& c, MHCounter& m) {
  c.proposals = as<double>(v["proposals"]);
  c.layers = as<double>(v["layers"]);
  c.skeletons = as<double>(v["skeletons"]);
  c.poisson = as<double>(v["poisson"]);
  m.updates = as<double>(v["updates"]);
  m.accepted = as<double>(v["accepted"]);
  m.zero_weights = as<double>(v["zero_weights"]);
  m.endpoint_updates = as<double>(v["endpoint_updates"]);
  m.endpoint_accepted = as<double>(v["endpoint_accepted"]);
  m.interior_updates = as<double>(v["interior_updates"]);
  m.interior_accepted = as<double>(v["interior_accepted"]);
  m.initialization_proposals = as<double>(v["initialization_proposals"]);
  m.initialization_retries = as<double>(v["initialization_retries"]);
  m.remainder_trials = as<double>(v["remainder_trials"]);
  m.remainder_coins = as<double>(v["remainder_coins"]);
}
// The R caller initializes two separate L'Ecuyer streams. On every saved draw,
// swap only around conditional output revelation; output RNG state lives in
// the checkpoint. Even a different output grid cannot alter future MH draws.
// An exception restores the sampling stream before unwinding to the R runner.
class OutputRNG {
  Environment global;
  IntegerVector sampling;
  RObject& output;
  bool switched;

 public:
  explicit OutputRNG(RObject& out)
      : global(Environment::global_env()),
        output(out),
        switched(!Rf_isNull(out)) {
    if (switched) {
      PutRNGstate();
      sampling = clone(as<IntegerVector>(global[".Random.seed"]));
      global[".Random.seed"] = clone(as<IntegerVector>(output));
      GetRNGstate();
    }
  }
  ~OutputRNG() {
    if (switched) {
      PutRNGstate();
      output = clone(as<IntegerVector>(global[".Random.seed"]));
      global[".Random.seed"] = sampling;
      GetRNGstate();
    }
  }
};
}  // namespace ddcp_mh

// [[Rcpp::export]]
Rcpp::List SampleCoxDiffusion(
    std::string model, double T, Rcpp::NumericVector events,
    Rcpp::NumericVector grid, Rcpp::NumericVector theta, int n_steps,
    int mesh_blocks, Rcpp::Nullable<Rcpp::List> checkpoint = R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> output_rng_state = R_NilValue,
    bool fixed_parameters = false, int intensity_interval = 5) {
  const int warmup = fixed_parameters ? 2000 : 10000, thin = 5, param_every = 5;
  const int parameter_adapt_until = fixed_parameters ? 0 : warmup;
  const double block_size = model == "ou" ? 1 : .5, layer_step = .4, sigma = .2;
  Rcpp::NumericVector rho_bounds =
      Rcpp::NumericVector::create(.002, std::sqrt(.5));
  Rcpp::NumericVector proposal_sd =
      model == "ou" ? Rcpp::NumericVector::create(.4, .025)
                    : Rcpp::NumericVector::create(.08, .035);
  using namespace ddcp;
  using namespace ddcp_mh;
  RNGScope scope;
  auto start = std::chrono::steady_clock::now();
  if (model != "ou" && model != "cauchy") stop("Unknown diffusion model");
  if (!(T > 0 && block_size > 0 && layer_step > 0 && thin > 0 && intensity_interval > 0 &&
        param_every > 0 && warmup >= 0 && parameter_adapt_until >= 0 &&
        parameter_adapt_until <= warmup && n_steps >= 0 && mesh_blocks >= 4 &&
        mesh_blocks <= 1000000))
    stop("Invalid MH chunk settings");
  if (theta.size() != 2 || proposal_sd.size() != 2 || rho_bounds.size() != 2)
    stop("Invalid parameter dimensions");
  Param p{model == "ou" ? 0 : 1, theta[0], theta[1], sigma};
  auto ev = as<std::vector<double>>(events), gg = as<std::vector<double>>(grid);
  if (!(proposal_sd[0] > 0 && proposal_sd[1] > 0 && p.b > 0))
    stop("Invalid starting parameters or proposal scales");
  if (p.model == 0 && !(p.b > rho_bounds[0] && p.b < rho_bounds[1]))
    stop("Initial rho outside prior");
  if (p.model == 1 && !valid_cauchy_parameters(p.a, p.b))
    stop("Initial Cauchy parameters outside prior");
  for (size_t j = 0; j < ev.size(); ++j)
    if (!(ev[j] > 0 && ev[j] < T && (j == 0 || ev[j] > ev[j - 1])))
      stop("Event times must be strictly ordered and interior");
  for (size_t j = 0; j < gg.size(); ++j)
    if (!(gg[j] >= 0 && gg[j] <= T && (j == 0 || gg[j] > gg[j - 1])))
      stop("Invalid output grid");
  List settings = List::create(
      _["model"] = model, _["T"] = T, _["events"] = events, _["grid"] = grid,
      _["warmup"] = warmup, _["thin"] = thin, _["param_every"] = param_every,
      _["proposal_sd"] = proposal_sd, _["block_size"] = block_size,
      _["layer_step"] = layer_step, _["sigma"] = sigma,
      _["rho_bounds"] = rho_bounds, _["adapt"] = true);
  settings["parameter_adapt_until"] = parameter_adapt_until;
  settings["save_warmup"] = false;
  settings["parameter_target"] = .44;
  settings["event_tilt_log_shift_cap"] = 2.;
  settings["mesh_blocks"] = mesh_blocks;
  if (p.model == 1) {
    settings["gamma_bounds"] = NumericVector::create(-3., 0.);
    settings["sigma_bounds"] = NumericVector::create(.1, 1.);
  }
  State state;
  Counter count;
  MHCounter mc;
  long long iteration = 0, trials = 0, accepted = 0, sampling_trials = 0,
            adaptation_trials = 0;
  long long by_parameter[2] = {0, 0}, sampling_accepted[2] = {0, 0},
            sampling_updates = 0, sampling_path_accepted = 0;
  double logsd[2] = {std::log(proposal_sd[0]), std::log(proposal_sd[1])};
  double cov00 = proposal_sd[0] * proposal_sd[0], cov01 = 0,
         cov11 = proposal_sd[1] * proposal_sd[1];
  double em0 = 0, em1 = 0, ss00 = 0, ss01 = 0, ss11 = 0, logscale = 0;
  NumericVector warmup_sd = clone(proposal_sd);
  RObject output_seed(R_NilValue);
  if (output_rng_state.isNotNull())
    output_seed = clone(as<IntegerVector>(output_rng_state));
  if (checkpoint.isNotNull()) {
    List cp(checkpoint);
    if (as<int>(cp["version"]) != 1)
      stop("Unsupported diffusion checkpoint version");
    Function identical("identical");
    List previous_settings = clone(as<List>(cp["settings"]));
    int previous_mesh = previous_settings.containsElementNamed("mesh_blocks")
                            ? as<int>(previous_settings["mesh_blocks"])
                            : 0;
    previous_settings["mesh_blocks"] = mesh_blocks;
    if (!as<bool>(identical(previous_settings, settings)))
      stop("Diffusion settings/data changed since checkpoint");
    state = decode_state(as<List>(cp["state"]));
    decode_counter(as<List>(cp["counter"]), count, mc);
    iteration = as<double>(cp["iteration"]);
    NumericVector pars = cp["theta"];
    p.a = pars[0];
    p.b = pars[1];
    if (previous_mesh != mesh_blocks &&
        !(iteration < warmup && iteration + n_steps <= warmup))
      stop("Diffusion mesh changes require a chunk wholly inside warmup");
    if (p.model == 1 && !valid_cauchy_parameters(p.a, p.b))
      stop("Checkpoint Cauchy parameters outside prior");
    List a = cp["adaptation"];
    trials = as<double>(a["trials"]);
    accepted = as<double>(a["accepted"]);
    adaptation_trials = as<double>(a["adaptation_trials"]);
    sampling_trials = as<double>(a["sampling_trials"]);
    NumericVector ba = a["by_parameter"], sa = a["sampling_accepted"];
    NumericVector ls = a["logsd"];
    for (int j = 0; j < 2; ++j) {
      by_parameter[j] = ba[j];
      sampling_accepted[j] = sa[j];
      logsd[j] = ls[j];
    }
    NumericVector cv = a["covariance"], mom = a["moments"];
    cov00 = cv[0];
    cov01 = cv[1];
    cov11 = cv[2];
    em0 = mom[0];
    em1 = mom[1];
    ss00 = mom[2];
    ss01 = mom[3];
    ss11 = mom[4];
    logscale = mom[5];
    warmup_sd = clone(as<NumericVector>(a["warmup_sd"]));
    sampling_updates = as<double>(a["sampling_updates"]);
    sampling_path_accepted = as<double>(a["sampling_path_accepted"]);
    output_seed = cp["output_rng_state"];
    if (state.eventx.size() != ev.size())
      stop("Corrupt diffusion checkpoint: observed event dimensions");
  } else {
    state.tau = partition(T, ev, block_size / 2);
    state.ax.assign(state.tau.size(),
                    p.model == 0 ? mean_x(p) : cauchy_center(p));
    state.cells.resize(state.tau.size() - 1);
    state.eventx.resize(ev.size());
    if (state.cells.size() < 2)
      stop("MH checkerboard needs at least two anchor cells");
    double xmin = p.model == 0 ? ou_min(p, true) : 0;
    // A positive-weight starting state is enough; this is not a stationary
    // draw.
    for (int c = 0; c < int(state.cells.size()); ++c) {
      bool installed = false;
      for (int attempt = 0; attempt < 1000000; ++attempt) {
        ++mc.initialization_proposals;
        auto proposal =
            propose(state, c, c, c == 0, c + 1 == int(state.cells.size()), ev,
                    p, layer_step, xmin, count);
        if (std::isfinite(cells_weight(proposal.cells, 0, 0, p, xmin))) {
          install(state, std::move(proposal));
          installed = true;
          break;
        }
        ++mc.initialization_retries;
      }
      if (!installed)
        stop("Could not initialize a positive-weight exact MH state");
    }
  }
  if (mesh_blocks > 0 &&
      2LL * mesh_blocks > static_cast<long long>(state.cells.size()))
    stop("mesh_blocks requires 2*M no larger than the fixed base-cell count");
  long long end = iteration + n_steps;
  auto saved_before = [&](long long it, int interval) {
    return (it > warmup ? (it - warmup) / interval : 0);
  };
  int saved = int(saved_before(end, thin) - saved_before(iteration, thin));
  int ncurves = int(saved_before(end, intensity_interval) - saved_before(iteration, intensity_interval));
  int row = 0, curve = 0;
  NumericMatrix draws(saved, 2), intensity(ncurves, gg.size()),
      latent(ncurves, gg.size());
  NumericVector saved_iterations(saved), intensity_iterations(ncurves);
  LogicalVector saved_is_warmup(saved);
  for (long long iter = iteration + 1; iter <= end; ++iter) {
    if (iter % 100 == 0) checkUserInterrupt();
    double xmin = p.model == 0 ? ou_min(p, true) : 0;
    long long previous_updates = mc.updates, previous_accepted = mc.accepted;
    // The reported adaptive checkerboard schedule. Base cells persist.
    int cells = state.cells.size(), nodes = 2 * mesh_blocks;
    int first_center = iter % 2 ? 1 : 2;
    for (int j = first_center; j < nodes; j += 2) {
      int left = static_cast<long long>(j - 1) * cells / nodes;
      int right = static_cast<long long>(j + 1) * cells / nodes;
      update(state, left, right - 1, false, false, ev, p, layer_step, xmin,
             count, mc);
    }
    update(state, 0, 0, true, false, ev, p, layer_step, xmin, count, mc);
    int last = state.cells.size() - 1;
    update(state, last, last, false, true, ev, p, layer_step, xmin, count, mc);
    if (iter > warmup) {
      sampling_updates += mc.updates - previous_updates;
      sampling_path_accepted += mc.accepted - previous_accepted;
    }
    if (!fixed_parameters && iter % param_every == 0) {
      ++trials;
      if (iter > warmup) ++sampling_trials;
      if (iter <= parameter_adapt_until) ++adaptation_trials;
      auto conditional = parameter_state(state);
      double ld = log_parameter(conditional, p);
      if (!std::isfinite(ld))
        stop("Current augmented parameter density is nonfinite");
      if (p.model == 0) {
        for (int coordinate = 0; coordinate < 2; ++coordinate) {
          double current = coordinate == 0 ? p.a : p.b;
          auto move = ou_scalar_move(
              conditional, p, coordinate,
              current + R::rnorm(0, std::exp(logsd[coordinate])),
              std::log(unif()), rho_bounds[0], rho_bounds[1], ld);
          by_parameter[coordinate] += move.accepted;
          accepted += move.accepted;
          if (iter > warmup) sampling_accepted[coordinate] += move.accepted;
          if (iter <= parameter_adapt_until)
            logsd[coordinate] += std::min(.05, 1 / std::sqrt(double(trials))) *
                                 (double(move.accepted) - .44);
        }
        cov00 = std::exp(2 * logsd[0]);
        cov11 = std::exp(2 * logsd[1]);
        cov01 = 0;
      } else {
        // Source-style joint gamma/sigma proposal at fixed shifted
        // Z=X+gamma/sigma. The parameter density evaluates physical
        // X=Z-gamma/sigma internally.
        Param candidate = p;
        double z0 = R::rnorm(0, 1), z1 = R::rnorm(0, 1), c0 = std::sqrt(cov00);
        candidate.a += c0 * z0;
        candidate.b +=
            cov01 / c0 * z0 +
            std::sqrt(std::max(1e-16, cov11 - cov01 * cov01 / cov00)) * z1;
        bool valid = valid_cauchy_parameters(candidate.a, candidate.b);
        bool moved = valid && std::log(unif()) <
                                  log_parameter(conditional, candidate) - ld;
        if (moved) {
          p = candidate;
          ++accepted;
          ++by_parameter[0];
          ++by_parameter[1];
          if (iter > warmup) {
            ++sampling_accepted[0];
            ++sampling_accepted[1];
          }
        }
        if (iter <= parameter_adapt_until) {
          double d0 = p.a - em0, d1 = p.b - em1;
          em0 += d0 / trials;
          em1 += d1 / trials;
          ss00 += d0 * (p.a - em0);
          ss01 += d0 * (p.b - em1);
          ss11 += d1 * (p.b - em1);
          logscale += std::min(.01, 1 / std::sqrt(double(trials))) *
                      (double(moved) - .44);
          if (trials >= 100 && trials % 50 == 0) {
            double fac = std::exp(logscale) * 2.38 * 2.38 / 2;
            cov00 = fac * (.95 * ss00 / (trials - 1) +
                           .05 * proposal_sd[0] * proposal_sd[0]);
            cov01 = fac * .95 * ss01 / (trials - 1);
            cov11 = fac * (.95 * ss11 / (trials - 1) +
                           .05 * proposal_sd[1] * proposal_sd[1]);
          }
        }
      }
    }
    if (iter == parameter_adapt_until) {
      warmup_sd[0] = std::sqrt(cov00);
      warmup_sd[1] = std::sqrt(cov11);
    }
    if (iter > warmup && (iter - warmup) % thin == 0) {
      draws(row, 0) = p.a;
      draws(row, 1) = p.b;
      saved_iterations[row] = double(iter);
      saved_is_warmup[row] = false;
      ++row;
    }
    if (iter > warmup && (iter - warmup) % intensity_interval == 0) {
      std::vector<double> gx;
      {
        OutputRNG separate(output_seed);
        gx = reveal_grid(state, gg, mc);
      }
      for (size_t j = 0; j < gg.size(); ++j) {
        latent(curve, j) = gx[j] - (p.model == 1 ? cauchy_center(p) : 0.);
        intensity(curve, j) = link(gx[j], p);
      }
      intensity_iterations[curve++] = double(iter);
    }
  }
  CharacterVector names = p.model == 0
                              ? CharacterVector::create("mu", "rho")
                              : CharacterVector::create("gamma", "sigma");
  colnames(draws) = names;
  NumericVector final_sd =
                    NumericVector::create(std::sqrt(cov00), std::sqrt(cov11)),
                acc(2), sampling_acc(2);
  NumericMatrix covariance(2, 2);
  covariance(0, 0) = cov00;
  covariance(0, 1) = covariance(1, 0) = cov01;
  covariance(1, 1) = cov11;
  for (int j = 0; j < 2; ++j) {
    acc[j] = trials ? double(by_parameter[j]) / trials : NA_REAL;
    sampling_acc[j] = sampling_trials
                          ? double(sampling_accepted[j]) / sampling_trials
                          : NA_REAL;
  }
  final_sd.names() = warmup_sd.names() = acc.names() = sampling_acc.names() =
      names;
  List adaptation = List::create(
      _["trials"] = double(trials), _["accepted"] = double(accepted),
      _["sampling_trials"] = double(sampling_trials),
      _["by_parameter"] = NumericVector::create(double(by_parameter[0]),
                                                double(by_parameter[1])),
      _["sampling_accepted"] = NumericVector::create(
          double(sampling_accepted[0]), double(sampling_accepted[1])),
      _["logsd"] = NumericVector::create(logsd[0], logsd[1]),
      _["covariance"] = NumericVector::create(cov00, cov01, cov11),
      _["moments"] =
          NumericVector::create(em0, em1, ss00, ss01, ss11, logscale),
      _["warmup_sd"] = warmup_sd,
      _["sampling_updates"] = double(sampling_updates),
      _["sampling_path_accepted"] = double(sampling_path_accepted));
  adaptation["adaptation_trials"] = double(adaptation_trials);
  List cp = List::create(
      _["version"] = 1, _["iteration"] = double(end), _["settings"] = settings,
      _["theta"] = NumericVector::create(p.a, p.b),
      _["state"] = encode_state(state),
      _["counter"] = encode_counter(count, mc), _["adaptation"] = adaptation,
      _["output_rng_state"] = output_seed);
  cp["parameter_adapt_until"] = parameter_adapt_until;
  cp["save_warmup"] = false;
  cp["mesh_blocks"] = mesh_blocks;
  List diagnostics = List::create(
      _["bridge_proposals"] = double(count.proposals),
      _["layer_trials"] = double(count.layers),
      _["skeleton_proposals"] = double(count.skeletons),
      _["poisson_points"] = double(count.poisson),
      _["block_updates"] = double(mc.updates),
      _["block_accepted"] = double(mc.accepted),
      _["path_acceptance"] =
          mc.updates ? double(mc.accepted) / mc.updates : NA_REAL,
      _["sampling_path_acceptance"] =
          sampling_updates ? double(sampling_path_accepted) / sampling_updates
                           : NA_REAL,
      _["endpoint_updates"] = double(mc.endpoint_updates),
      _["endpoint_accepted"] = double(mc.endpoint_accepted),
      _["interior_updates"] = double(mc.interior_updates),
      _["interior_accepted"] = double(mc.interior_accepted),
      _["zero_weight_candidates"] = double(mc.zero_weights),
      _["initialization_proposals"] = double(mc.initialization_proposals),
      _["initialization_retries"] = double(mc.initialization_retries),
      _["remainder_trials"] = double(mc.remainder_trials),
      _["remainder_coins"] = double(mc.remainder_coins));
  diagnostics["parameter_attempts"] = double(trials);
  diagnostics["parameter_accepted"] = double(accepted);
  diagnostics["parameter_warmup_attempts"] = double(trials - sampling_trials);
  diagnostics["parameter_sampling_attempts"] = double(sampling_trials);
  diagnostics["parameter_accepted_by_parameter"] = wrap(
      std::vector<double>{double(by_parameter[0]), double(by_parameter[1])});
  diagnostics["parameter_warmup_accepted_by_parameter"] =
      NumericVector::create(double(by_parameter[0] - sampling_accepted[0]),
                            double(by_parameter[1] - sampling_accepted[1]));
  diagnostics["parameter_sampling_accepted_by_parameter"] =
      NumericVector::create(double(sampling_accepted[0]),
                            double(sampling_accepted[1]));
  diagnostics["parameter_adaptation_trials"] = double(adaptation_trials);
  diagnostics["parameter_adapt_until"] = parameter_adapt_until;
  diagnostics["parameter_target"] = .44;
  diagnostics["mesh_blocks"] = mesh_blocks;
  diagnostics["base_cells"] = double(state.cells.size());
  diagnostics["nominal_base_block_size"] = block_size;
  diagnostics["nominal_interior_block_size"] = T / mesh_blocks;
  return List::create(
      _["draws"] = draws, _["intensity_draws"] = intensity,
      _["latent_draws"] = latent, _["saved_iterations"] = saved_iterations,
      _["intensity_iterations"] = intensity_iterations,
      _["saved_is_warmup"] = saved_is_warmup, _["checkpoint"] = cp,
      _["elapsed"] = std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - start)
                         .count(),
      _["proposal_covariance"] = covariance, _["parameter_target"] = .44,
      _["proposal_correlation"] = cov01 / std::sqrt(cov00 * cov11),
      _["acceptance"] =
          trials ? double(accepted) / (trials * (p.model == 0 ? 2 : 1))
                 : NA_REAL,
      _["acceptance_by_parameter"] = acc,
      _["sampling_acceptance_by_parameter"] = sampling_acc,
      _["parameter_trials"] = double(trials), _["proposal_sd"] = final_sd,
      _["proposal_sd_at_warmup"] = warmup_sd,
      _["parameter_update"] =
          p.model == 0 ? "scalar_mu_then_scalar_rho_given_augmented_physical_X"
                       : "joint_gamma_sigma_given_shifted_Z",
      _["path_update"] = "one_independence_MH_candidate_per_visited_block",
      _["path_schedule"] =
          "virtual_integer_mesh_on_fixed_base_cells_plus_single_cell_free_"
          "endpoints",
      _["mesh_blocks"] = mesh_blocks, _["anchor_times"] = wrap(state.tau),
      _["diagnostics"] = diagnostics);
}
