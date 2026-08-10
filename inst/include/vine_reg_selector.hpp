#pragma once
#include <RcppThread.h>
#include <RcppEigen.h>
#include <algorithm>
#include <vinecopulib/misc/tools_stl.hpp>
#include <vinecopulib/bicop/class.hpp>
#include <vinecopulib/vinecop/class.hpp>
#include <vinecopulib/vinecop/tools_select.hpp>

namespace vinecopulib {
  class Bicop;
  class Vinecop;

  namespace tools_stl {
    template<typename T>
    std::vector<T> rank(const std::vector<T>& x)
    {
      std::vector<size_t> r(x.size());
      auto order = tools_stl::get_order(x);
      for (auto i : order)
        r[order[i]] = static_cast<double>(i + 1);
      return r;
    }
  }
}

namespace mvinereg {
using namespace vinecopulib;

struct DVineFitTemporaries
{
  std::vector<Eigen::VectorXd> hfunc1;
  std::vector<Eigen::VectorXd> hfunc2;
  std::vector<Eigen::VectorXd> hfunc1_sub;
  std::vector<Eigen::VectorXd> hfunc2_sub;
  std::vector<Bicop> pcs;
};

struct CVineFitTemporaries
{
  std::vector<Eigen::VectorXd> hfunc2;
  std::vector<Eigen::VectorXd> hfunc2_sub;
  std::vector<Bicop> pcs;
};

struct VineFitTemporaries
{
  DVineFitTemporaries dfit;
  CVineFitTemporaries cfit;
  std::vector<size_t> remaining_vars;
  std::vector<size_t> selected_vars;
  double crit;
};

struct SelectionTraceRow
{
  size_t step;
  size_t candidate;
  double baseline_score;
  double candidate_score;
  bool chosen;
};

class CDVineRegSelector
{
public:
  CDVineRegSelector(const Eigen::MatrixXd& data,
                    const std::vector<std::string>& var_types,
                    const FitControlsBicop& controls,
                    const FitControlsVinecop& vine_controls,
                    const size_t& d_,
                    const std::string& selection_method);

  void select_model();
  std::vector<size_t> get_selected_vars() const { return fit_.selected_vars; }
  std::vector<std::vector<Bicop>> get_pcs() const { return pcs_; }
  Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> get_vine_matrix() const {return vinecop_.get_matrix();}
  TriangularArray<size_t> get_vine_array() const {return vinecop_.get_struct_array(false);}
  std::vector<size_t> get_vine_order() const {return vinecop_.get_order();}
  double get_selection_score() const { return selection_score_; }
  std::vector<SelectionTraceRow> get_selection_trace() const { return selection_trace_; }

private:
  void extend_fit(VineFitTemporaries& fit,
                  size_t var) const;
  void initialize_var(VineFitTemporaries& fit,
                      size_t var) const;
  std::vector<std::string> get_edge_types(const VineFitTemporaries& fit,
                                          size_t t) const;
  std::vector<std::string> get_edge_types(const VineFitTemporaries& fit,
                                          size_t t, size_t r) const;
  Eigen::MatrixXd get_edge_data(const VineFitTemporaries& fit, size_t t) const;
  Eigen::MatrixXd get_edge_data(const VineFitTemporaries& fit, size_t t, 
                                size_t r) const;
  void fit_pair_copula(VineFitTemporaries& fit,
                       size_t t,
                       const Eigen::MatrixXd& u_e) const;
  void fit_pair_copula(VineFitTemporaries& fit,
                       size_t t, size_t r,
                       const Eigen::MatrixXd& u_e) const;
  void update_hfunc1(VineFitTemporaries& fit,
                     size_t t,
                     const Eigen::MatrixXd& u_e) const;
  void update_hfunc1(VineFitTemporaries& fit,
                     size_t t, size_t r,
                     const Eigen::MatrixXd& u_e) const;
  void update_hfunc2(VineFitTemporaries& fit,
                     size_t t,
                     const Eigen::MatrixXd& u_e) const;
  void update_hfunc2(VineFitTemporaries& fit,
                     size_t t, size_t r,
                     const Eigen::MatrixXd& u_e) const;
  void update_hfuncs(VineFitTemporaries& fit,
                     size_t t,
                     const Eigen::MatrixXd& u_e) const;
  void update_hfuncs(VineFitTemporaries& fit,
                     size_t t, size_t r,
                     const Eigen::MatrixXd& u_e) const;
  void shift_hfunc2s(VineFitTemporaries& fit) const;
  void update_selcrit(VineFitTemporaries& fit1) const;
  void update_vars(VineFitTemporaries& fit,
                   size_t var) const;
  void update_status(VineFitTemporaries& fit,
                     size_t var) const;
  Eigen::MatrixXd get_response_data(const VineFitTemporaries& fit) const;
  Vinecop fit_response_vine(const VineFitTemporaries& fit,
                            bool single_thread = false) const;
  double score_response_vine(const Vinecop& vine) const;

  size_t d_;
  size_t p_;
  Eigen::MatrixXd data_;
  std::vector<std::string> var_types_;
  FitControlsBicop controls_;
  FitControlsVinecop vine_controls_;
  std::string selection_method_;
  VineFitTemporaries fit_;
  std::vector<std::vector<Bicop>> pcs_; // Becomes list of fitted pair copulas
  Vinecop vinecop_;
  double selection_score_;
  std::vector<SelectionTraceRow> selection_trace_;
};

inline CDVineRegSelector::CDVineRegSelector(
    const Eigen::MatrixXd& data,
    const std::vector<std::string>& var_types,
    const FitControlsBicop& controls,
    const FitControlsVinecop& vine_controls,
    const size_t& d,
    const std::string& selection_method)
  : d_(d)
  , p_(var_types.size() - d_)
  , data_(data)
  , var_types_(var_types)
  , controls_(controls)
  , vine_controls_(vine_controls)
  , selection_method_(selection_method)
  , vinecop_(RVineStructure(d_, 0))
  , selection_score_(0.0)
{
  fit_.remaining_vars = tools_stl::seq_int(d_, p_);
  fit_.selected_vars.reserve(p_);
  
  fit_.dfit.hfunc1.resize(p_); // -1?
  fit_.dfit.hfunc2.resize(p_ - 1);
  fit_.dfit.hfunc1_sub.resize(p_);
  fit_.dfit.hfunc2_sub.resize(p_ - 1);
  fit_.dfit.pcs.resize(p_ - 1);
  
  fit_.cfit.hfunc2.resize(d_);
  fit_.cfit.hfunc2_sub.resize(d_);
  fit_.cfit.pcs.resize(d_);
  
  for (size_t r = 0; r < d_; r++) {
    fit_.cfit.hfunc2[r] = data_.col(r);
  }
  
  fit_.crit = 0.0;
}


inline void CDVineRegSelector::select_model()
{
  auto num_threads = controls_.get_num_threads();
  RcppThread::ThreadPool pool(num_threads > 1 ? num_threads : 0);
  controls_.set_num_threads(0);
  if (selection_method_ == "full_vine") {
    vinecop_ = this->fit_response_vine(fit_, true);
    selection_score_ = this->score_response_vine(vinecop_);
  }
  while (fit_.selected_vars.size() < p_) {
    auto old_fit = fit_;
    std::vector<VineFitTemporaries> candidates(
      old_fit.remaining_vars.size(), old_fit
    );
    std::vector<size_t> candidate_ids(old_fit.remaining_vars.size());
    std::vector<Vinecop> candidate_vines(
      old_fit.remaining_vars.size(), Vinecop(RVineStructure(d_, 0))
    );
    std::vector<double> candidate_scores(old_fit.remaining_vars.size());
    for (size_t i = 0; i < candidate_ids.size(); ++i)
      candidate_ids[i] = i;
    auto fit_candidate = [&](size_t i) {
      try {
        this->extend_fit(candidates[i], old_fit.remaining_vars[i]);
        candidate_scores[i] = candidates[i].crit;
        if (selection_method_ == "full_vine") {
          candidate_vines[i] = this->fit_response_vine(candidates[i], true);
          candidate_scores[i] += this->score_response_vine(candidate_vines[i]);
        }
      } catch (const std::exception& e) {
        throw std::runtime_error(
          "selection step " + std::to_string(old_fit.selected_vars.size() + 1) +
          ", candidate " + std::to_string(old_fit.remaining_vars[i] + 1) +
          ": " + e.what()
        );
      }
    };
    pool.map(fit_candidate, candidate_ids);
    pool.wait();

    // Select serially so exact ties are resolved by predictor order rather
    // than by thread completion order.
    const double baseline = selection_method_ == "full_vine" ?
      selection_score_ : fit_.crit;
    double best_score = baseline;
    size_t best = candidates.size();
    for (size_t i = 0; i < candidates.size(); ++i) {
      if (candidate_scores[i] > best_score) {
        best_score = candidate_scores[i];
        best = i;
      }
    }
    for (size_t i = 0; i < candidates.size(); ++i) {
      selection_trace_.push_back(SelectionTraceRow{
        old_fit.selected_vars.size() + 1,
        old_fit.remaining_vars[i] + 1,
        baseline,
        candidate_scores[i],
        i == best
      });
    }
    if (best < candidates.size()) {
      fit_ = std::move(candidates[best]);
      selection_score_ = best_score;
      if (selection_method_ == "full_vine")
        vinecop_ = std::move(candidate_vines[best]);
    }

    if (fit_.selected_vars == old_fit.selected_vars)
      break;  // could not improve the selection criterion
    // model improved; store pair copulas for new variable
    auto p_sel = fit_.selected_vars.size();
    // new tree with responses
    pcs_.push_back(std::vector<Bicop>{ fit_.cfit.pcs });

    // add pair copulas to existing trees
    for (size_t t = 0; t < p_sel - 1; t++)
      pcs_[t].push_back(fit_.dfit.pcs[t]);
  }
  pool.join();
  controls_.set_num_threads(num_threads);
  
  if (selection_method_ == "response_edges") {
    vinecop_ = this->fit_response_vine(fit_);
    selection_score_ = fit_.crit;
  }
  std::vector<std::vector<Bicop>> vine_pcs_;
  vine_pcs_ = vinecop_.get_all_pair_copulas();
  std::vector<size_t> order_ = vinecop_.get_order();
  
  // Reorder pcs_ according to order of vine copula
  for (auto& vec : pcs_) {
    if (vec.size() < order_.size()) {
      throw std::runtime_error("order_ is larger than pcs_[i]");
    }
    
    // Apply permutation only to the first order.size() elements
    std::vector<Bicop> reordered(order_.size());
    for (size_t i = 0; i < order_.size(); i++) {
      reordered[i] = vec[order_[i] - 1];
    }
    
    // Keep the tail elements as they are
    reordered.insert(reordered.end(), vec.begin() + order_.size(), vec.end());
    
    // Replace the old vector
    vec = std::move(reordered);
  }
  
  // Append pair copulas from vine copula to pcs_
  pcs_.insert(pcs_.end(),
              vine_pcs_.begin(),
              vine_pcs_.end());
}

inline Eigen::MatrixXd CDVineRegSelector::get_response_data(
    const VineFitTemporaries& fit) const
{
  Eigen::MatrixXd pseudo_dat(data_.rows(), d_);
  for (size_t r = 0; r < d_; r++)
    pseudo_dat.col(r) = fit.cfit.hfunc2[r];
  return pseudo_dat;
}

inline Vinecop CDVineRegSelector::fit_response_vine(
    const VineFitTemporaries& fit, bool single_thread) const
{
  Vinecop vine(RVineStructure(d_, 0));
  vine.set_var_types(std::vector<std::string>(d_, "c"));
  auto controls = vine_controls_;
  if (single_thread)
    controls.set_num_threads(0);
  vine.select(this->get_response_data(fit), controls);
  return vine;
}

inline double CDVineRegSelector::score_response_vine(const Vinecop& vine) const
{
  double score = 0.0;
  for (const auto& tree : vine.get_all_pair_copulas()) {
    for (const auto& pc : tree) {
      if (controls_.get_selection_criterion() == "loglik")
        score += pc.get_loglik();
      if (controls_.get_selection_criterion() == "aic")
        score -= pc.get_aic();
      if (controls_.get_selection_criterion() == "bic")
        score -= pc.get_bic();
    }
  }
  return score;
}

inline void CDVineRegSelector::extend_fit(VineFitTemporaries& fit,
                                          size_t var) const
{
  this->initialize_var(fit, var);
  for (size_t t = 0; t < fit.selected_vars.size() + 1; t++) {
    if (!(t == fit.selected_vars.size())) { // Pair copulas between covariates
      auto u_e = this->get_edge_data(fit, t);
      this->fit_pair_copula(fit, t, u_e);
      this->update_hfuncs(fit, t, u_e);
    } else { // Pair copula between responses and new covariate
      for (size_t r = 0; r < d_; r++) {
        auto u_e = this->get_edge_data(fit, t, r);
        this->fit_pair_copula(fit, t, r, u_e);
        this->update_hfuncs(fit, t, r, u_e);
      }
      this->shift_hfunc2s(fit);
    }
  }
  this->update_status(fit, var);
}

inline void CDVineRegSelector::initialize_var(VineFitTemporaries& fit,
                                              size_t var) const
{
  fit.dfit.hfunc1[0] = data_.col(var);
  fit.dfit.hfunc1_sub[0] =
    (var_types_[var] == "d") ? data_.col(d_ + p_ + var) : Eigen::VectorXd();
}

// obtain variable types for the new edge in tree t
inline std::vector<std::string> CDVineRegSelector::get_edge_types(
    const VineFitTemporaries& fit, size_t t) const
{
  // the variable type can be inferred from the existence of _sub data
  std::vector<std::string> var_types(2);
  var_types[0] = fit.dfit.hfunc2_sub[t].size() ? "d" : "c";
  var_types[1] = fit.dfit.hfunc1_sub[t].size() ? "d" : "c";
  return var_types;
}

inline std::vector<std::string> CDVineRegSelector::get_edge_types(
    const VineFitTemporaries& fit, size_t t, size_t r) const
{
  // the variable type can be inferred from the existence of _sub data
  std::vector<std::string> var_types(2);
  var_types[0] = fit.cfit.hfunc2_sub[r].size() ? "d" : "c";
  var_types[1] = fit.dfit.hfunc1_sub[t].size() ? "d" : "c";
  return var_types;
}

// obtain data for the new edge in tree t
inline Eigen::MatrixXd CDVineRegSelector::get_edge_data(
    const VineFitTemporaries& fit, size_t t) const
{
  // (hfunc2 has been computed in previous fit, hfunc1 in previous tree)
  Eigen::MatrixXd u_e(data_.rows(), 2);
  u_e.col(0) = fit.dfit.hfunc2[t];
  u_e.col(1) = fit.dfit.hfunc1[t];

  if (fit.dfit.hfunc2_sub[t].size() | fit.dfit.hfunc1_sub[t].size()) {
    u_e.conservativeResize(u_e.rows(), 4);
    // use dummys for _sub data if variable is not discrete
    u_e.col(2) =
      fit.dfit.hfunc2_sub[t].size() ? fit.dfit.hfunc2_sub[t] : fit.dfit.hfunc2[t];
    u_e.col(3) =
      fit.dfit.hfunc1_sub[t].size() ? fit.dfit.hfunc1_sub[t] : fit.dfit.hfunc1[t];
  }

  return u_e;
}

inline Eigen::MatrixXd CDVineRegSelector::get_edge_data(
    const VineFitTemporaries& fit, size_t t, size_t r) const
{
  // (hfunc2 has been computed in previous fit, hfunc1 in previous tree)
  Eigen::MatrixXd u_e(data_.rows(), 2);
  u_e.col(0) = fit.cfit.hfunc2[r];
  u_e.col(1) = fit.dfit.hfunc1[t];

  if (fit.cfit.hfunc2_sub[r].size() | fit.dfit.hfunc1_sub[t].size()) {
    u_e.conservativeResize(u_e.rows(), 4);
    // use dummys for _sub data if variable is not discrete
    u_e.col(2) =
      fit.cfit.hfunc2_sub[r].size() ? fit.cfit.hfunc2_sub[r] : fit.cfit.hfunc2[r];
    u_e.col(3) =
      fit.dfit.hfunc1_sub[t].size() ? fit.dfit.hfunc1_sub[t] : fit.dfit.hfunc1[t];
  }

  return u_e;
}

inline void CDVineRegSelector::fit_pair_copula(VineFitTemporaries& fit,
                                               size_t t,
                                               const Eigen::MatrixXd& u_e) const
{
  auto var_types = this->get_edge_types(fit, t);
  fit.dfit.pcs[t].set_var_types(var_types);
  fit.dfit.pcs[t].select(u_e, controls_);
}

inline void CDVineRegSelector::fit_pair_copula(VineFitTemporaries& fit,
                                               size_t t, size_t r,
                                               const Eigen::MatrixXd& u_e) const
{
  auto var_types = this->get_edge_types(fit, t, r);
  fit.cfit.pcs[r].set_var_types(var_types);
  fit.cfit.pcs[r].select(u_e, controls_);
}

inline void CDVineRegSelector::update_hfunc1(VineFitTemporaries& fit,
                                             size_t t,
                                             const Eigen::MatrixXd& u_e) const
{
  if (p_ == t + 1) { // selection is complete
    return;
  } else {
    fit.dfit.hfunc1[t + 1] = fit.dfit.pcs[t].hfunc1(u_e);
    if (fit.dfit.hfunc1_sub[t].size()) { // second variable is discrete
      auto u_e_sub = u_e;
      u_e_sub.col(1) = u_e.col(3);
      fit.dfit.hfunc1_sub[t + 1] = fit.dfit.pcs[t].hfunc1(u_e_sub);
    } else {
      fit.dfit.hfunc1_sub[t + 1] = Eigen::VectorXd();
    }
  }
}

inline void CDVineRegSelector::update_hfunc2(VineFitTemporaries& fit,
                                             size_t t,
                                             const Eigen::MatrixXd& u_e) const
{
  // use unneeded space to store hfunc2 (required when we add the next var);
  // will be shifted one up at the end
  fit.dfit.hfunc2[t] = fit.dfit.pcs[t].hfunc2(u_e);
  if (u_e.cols() > 2) {
    if (fit.dfit.hfunc2_sub[t].size()) { // first variable is discrete
      auto u_e_sub = u_e;
      u_e_sub.col(0) = u_e.col(2);
      fit.dfit.hfunc2_sub[t] = fit.dfit.pcs[t].hfunc2(u_e_sub);
    } else {
      fit.dfit.hfunc2_sub[t] = Eigen::VectorXd();
    }
  }
}

inline void CDVineRegSelector::update_hfunc2(VineFitTemporaries& fit,
                                             size_t t, size_t r,
                                             const Eigen::MatrixXd& u_e) const
{
  fit.cfit.hfunc2[r] = fit.cfit.pcs[r].hfunc2(u_e);
  if (u_e.cols() > 2) {
    if (fit.cfit.hfunc2_sub[r].size()) { // first variable is discrete
      auto u_e_sub = u_e;
      u_e_sub.col(0) = u_e.col(2);
      fit.cfit.hfunc2_sub[r] = fit.cfit.pcs[r].hfunc2(u_e_sub);
    } else {
      fit.cfit.hfunc2_sub[r] = Eigen::VectorXd();
    }
  }
}

void CDVineRegSelector::update_hfuncs(VineFitTemporaries& fit,
                                      size_t t,
                                      const Eigen::MatrixXd& u_e) const
{
  this->update_hfunc1(fit, t, u_e);
  this->update_hfunc2(fit, t, u_e);
}

void CDVineRegSelector::update_hfuncs(VineFitTemporaries& fit,
                                      size_t t, size_t r,
                                      const Eigen::MatrixXd& u_e) const
{
  this->update_hfunc2(fit, t, r, u_e);
}

void CDVineRegSelector::shift_hfunc2s(VineFitTemporaries& fit) const
{
  if (fit.dfit.hfunc2.empty())
    return;
  // all trees have been fit
  // shift hfunc2 entries into correct tree level
  std::rotate(
    fit.dfit.hfunc2.begin(), fit.dfit.hfunc2.end() - 1, fit.dfit.hfunc2.end());
  std::rotate(
    fit.dfit.hfunc2_sub.begin(), fit.dfit.hfunc2_sub.end() - 1, fit.dfit.hfunc2_sub.end());
  
  // fill first tree with actual observations
  fit.dfit.hfunc2[0] = fit.dfit.hfunc1[0];
  if (fit.dfit.hfunc1_sub[0].size()) {
    fit.dfit.hfunc2_sub[0] = fit.dfit.hfunc1_sub[0];
  } else {
    fit.dfit.hfunc2_sub[0] = Eigen::VectorXd();
  }
}

// update value of the criterion used for variable and family selection
inline void CDVineRegSelector::update_selcrit(VineFitTemporaries& fit) const
{
  for (size_t r = 0; r < d_; r++) {
    if (controls_.get_selection_criterion() == "loglik") {
      fit.crit += fit.cfit.pcs[r].get_loglik();
    }
    if (controls_.get_selection_criterion() == "aic") {
      fit.crit -= fit.cfit.pcs[r].get_aic();
    }
    if (controls_.get_selection_criterion() == "bic") {
      fit.crit -= fit.cfit.pcs[r].get_bic();
    }
  }
}

// remove var from remaining variables; add to selected variables
inline void CDVineRegSelector::update_vars(VineFitTemporaries& fit,
                                           size_t var)
  const
{
  fit.remaining_vars.erase(
    std::remove(fit.remaining_vars.begin(), fit.remaining_vars.end(), var));
  fit.selected_vars.push_back(var);
}

inline void CDVineRegSelector::update_status(VineFitTemporaries& fit,
                                             size_t var)
  const
{
  this->update_selcrit(fit);
  this->update_vars(fit, var);
}
}
