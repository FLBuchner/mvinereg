#ifndef BOOST_NO_AUTO_PTR
#define BOOST_NO_AUTO_PTR
#endif

#ifndef BOOST_MATH_PROMOTE_DOUBLE_POLICY
#define BOOST_MATH_PROMOTE_DOUBLE_POLICY false
#else
#undef BOOST_MATH_PROMOTE_DOUBLE_POLICY
#define BOOST_MATH_PROMOTE_DOUBLE_POLICY false
#endif

#ifndef BOOST_ALLOW_DEPRECATED_HEADERS
#define BOOST_ALLOW_DEPRECATED_HEADERS
#endif

#include "vine_reg_selector.hpp"
#include <RcppThread.h>
#include <kde1d-wrappers.hpp>
#include <vinecopulib-wrappers.hpp>
#include <vinecopulib/bicop/fit_controls.hpp>
#include <vinecopulib/misc/triangular_array.hpp>
#include <vinecopulib/vinecop/fit_controls.hpp>
#include <unistd.h>

using namespace vinecopulib;

// [[Rcpp::export]]
std::vector<Rcpp::List>
fit_margins_cpp(const Eigen::MatrixXd& data,
                const Eigen::VectorXi& nlevels,
                const Eigen::VectorXd& mult,
                const Eigen::VectorXd& xmin,
                const Eigen::VectorXd& xmax,
                const Eigen::VectorXd& bw,
                const Eigen::VectorXi& deg,
                const Eigen::VectorXd& weights,
                size_t num_threads)
{
  size_t d = data.cols();
  std::vector<kde1d::Kde1d> fits_cpp(d);
  num_threads = (num_threads > 1) ? num_threads : 0;
  RcppThread::parallelFor(
    0,
    d,
    [&](const size_t& k) {
      fits_cpp[k] = kde1d::Kde1d(data.col(k),
                                 nlevels(k),
                                 bw(k),
                                 mult(k),
                                 xmin(k),
                                 xmax(k),
                                 deg(k),
                                 weights);
    },
    num_threads);
  
  // we can't do the following in parallel because it calls R API
  std::vector<Rcpp::List> fits_r(d);
  for (size_t k = 0; k < d; ++k) {
    fits_r[k] = kde1d::kde1d_wrap(fits_cpp[k]);
  }
  return fits_r;
}

// [[Rcpp::export]]
Rcpp::List
select_cdvine_cpp(const Eigen::MatrixXd& data,
                  std::vector<std::string> family_set,
                  std::string par_method,
                  std::string nonpar_method,
                  double mult,
                  std::string selcrit,
                  const Eigen::VectorXd& weights,
                  double psi0,
                  bool preselect_families,
                  size_t cores,
                  const std::vector<std::string>& var_types,
                  size_t d,
                  std::string selection_method)
{
  if (d < 2)
    throw std::runtime_error("at least two response variables are required.");
  if (var_types.size() <= d)
    throw std::runtime_error("at least one predictor variable is required.");
  if ((static_cast<size_t>(data.cols()) != var_types.size()) &&
      (static_cast<size_t>(data.cols()) != 2 * var_types.size()))
    throw std::runtime_error("data and variable type dimensions are incompatible.");
  if (selection_method != "response_edges" && selection_method != "full_vine")
    throw std::runtime_error("unknown selection method.");

  // set up the cpp fit controls from all the arguments ------
  std::vector<BicopFamily> fam_set(family_set.size());
  for (unsigned int fam = 0; fam < fam_set.size(); ++fam) {
    fam_set[fam] = to_cpp_family(family_set[fam]);
  }
  FitControlsBicop controls(fam_set,
                            par_method,
                            nonpar_method,
                            mult,
                            selcrit,
                            weights,
                            psi0,
                            preselect_families,
                            cores);
  
  FitControlsVinecop vine_controls(controls,
                                   std::numeric_limits<size_t>::max(),
                                   "tau",
                                   0.0,
                                   false,
                                   false,
                                   true,
                                   false);
  
  // select the model -----------------------------------------
  mvinereg::CDVineRegSelector selector(
    data, var_types, controls, vine_controls, d, selection_method
  );
  selector.select_model();
  auto selected_vars = selector.get_selected_vars();
  auto pcs = selector.get_pcs();

  // make results R-compatible -------------------------------
  Rcpp::List vinecop_r;
  auto response_vars = selector.get_vine_order();
  auto order = tools_stl::cat(response_vars, selected_vars);
  
  auto rank_order = tools_stl::rank(order);

  std::vector<std::vector<size_t>> rows;

  for (size_t t = 0; t < order.size() - d; t++) {
    std::vector<size_t> row(d - 1, rank_order[t + d]);
    row.insert(row.end(), rank_order.begin() + d + t, rank_order.end());
    rows.push_back(row);
  }

  auto vine_arr = selector.get_vine_array();
  
  for (size_t r = 0; r < vine_arr.get_trunc_lvl(); r++) {
    std::vector<size_t> row;
    for (size_t t = 0; t < vine_arr.get_dim() - 1 - r; t++) {
      row.push_back(vine_arr(r, t));
    }
    rows.push_back(row);
  }
  
  TriangularArray<size_t> t_array(rows);

  auto new_struct = RVineStructure(rank_order, t_array, false, true);
  
  auto sv = selected_vars;
  std::sort(sv.begin(), sv.end());
  auto vt = std::vector<std::string>();
  for (size_t r = 0; r < d; r++) {
    vt.push_back(var_types[r]);
  }
  for (auto v : sv)
    vt.push_back(var_types[v]);
  vinecop_r = Rcpp::List::create(
    Rcpp::Named("pair_copulas") = pair_copulas_wrap(pcs, order.size(), true),
    Rcpp::Named("structure") = rvine_structure_wrap(new_struct),
    Rcpp::Named("var_types") = vt,
    Rcpp::Named("npars") = Vinecop(new_struct, pcs).get_npars(),
    Rcpp::Named("nobs") = data.rows(),
    Rcpp::Named("loglik") = NAN,
    Rcpp::Named("threshold") = 0);
  vinecop_r.attr("class") =
    Rcpp::CharacterVector{ "vinecop", "vinecop_dist" };
  for (auto& v : selected_vars) // R indexing starts at 1
    v++;

  auto trace_cpp = selector.get_selection_trace();
  Rcpp::IntegerVector trace_step(trace_cpp.size());
  Rcpp::IntegerVector trace_candidate(trace_cpp.size());
  Rcpp::NumericVector trace_baseline(trace_cpp.size());
  Rcpp::NumericVector trace_score(trace_cpp.size());
  Rcpp::LogicalVector trace_chosen(trace_cpp.size());
  for (size_t i = 0; i < trace_cpp.size(); ++i) {
    trace_step[i] = trace_cpp[i].step;
    trace_candidate[i] = trace_cpp[i].candidate;
    trace_baseline[i] = trace_cpp[i].baseline_score;
    trace_score[i] = trace_cpp[i].candidate_score;
    trace_chosen[i] = trace_cpp[i].chosen;
  }
  auto trace = Rcpp::DataFrame::create(
    Rcpp::Named("step") = trace_step,
    Rcpp::Named("candidate_index") = trace_candidate,
    Rcpp::Named("baseline_score") = trace_baseline,
    Rcpp::Named("candidate_score") = trace_score,
    Rcpp::Named("chosen") = trace_chosen
  );

  return Rcpp::List::create(
    Rcpp::Named("vine") = vinecop_r,
    Rcpp::Named("selected_vars") = selected_vars,
    Rcpp::Named("selection_score") = selector.get_selection_score(),
    Rcpp::Named("selection_trace") = trace
  );
}

// [[Rcpp::export]]
Eigen::VectorXd
m_cond_dens_cpp(const Eigen::MatrixXd& u,
                const Rcpp::List& vinecop_r,
                const size_t n_responses,
                size_t num_threads)
{
  tools_eigen::check_if_in_unit_cube(u);
  auto vinecop_cpp = vinecop_wrap(vinecop_r);
  auto rvine_structure_ = vinecop_cpp.get_rvine_structure();
  auto d_ = rvine_structure_.get_dim();
  auto var_types_ = vinecop_cpp.get_var_types();
  auto pair_copulas_ = vinecop_cpp.get_all_pair_copulas();
  if ((static_cast<size_t>(u.cols()) != d_) &&
      (static_cast<size_t>(u.cols()) != 2 * d_))
    throw std::runtime_error("data dimension is incompatible with model.");
  
  int n_discrete = 0;
  for (auto t : var_types_) {
    n_discrete += (t == "d");
  }
  
  // info about the vine structure (reverse rows (!) for more natural
  // indexing)
  size_t trunc_lvl = rvine_structure_.get_trunc_lvl();
  auto order = rvine_structure_.get_order();
  
  // initial value must be 1.0 for multiplication
  Eigen::VectorXd pdf = Eigen::VectorXd::Constant(u.rows(), 1.0);
  
  auto do_batch = [&](const tools_batch::Batch& b) {
    // temporary storage objects (all data must be in (0, 1))
    Eigen::MatrixXd hfunc1, hfunc2, u_e, hfunc1_sub, hfunc2_sub, u_e_sub;
    hfunc1 = Eigen::MatrixXd::Zero(b.size, d_);
    hfunc2 = Eigen::MatrixXd::Zero(b.size, d_);
    if (n_discrete > 0) {
      hfunc1_sub = hfunc1;
      hfunc2_sub = hfunc2;
    }
    
    // fill first row of hfunc2 matrix with evaluation points;
    // points have to be reordered to correspond to natural order
    for (size_t j = 0; j < d_; ++j) {
      hfunc2.col(j) = u.block(b.begin, order[j] - 1, b.size, 1);
      if (var_types_[order[j] - 1] == "d") {
        hfunc2_sub.col(j) =
          u.block(b.begin, d_ + order[j] - 1, b.size, 1);
      }
    }
    
    for (size_t tree = 0; tree < trunc_lvl; ++tree) {
      tools_interface::check_user_interrupt(
        static_cast<double>(u.rows()) * static_cast<double>(d_) > 1e5);
      for (size_t edge = 0; edge < d_ - tree - 1; ++edge) {
        tools_interface::check_user_interrupt(edge % 100 == 0);
        // extract evaluation point from hfunction matrices (have been
        // computed in previous tree level)
        Bicop* edge_copula = &pair_copulas_[tree][edge];
        auto var_types = edge_copula->get_var_types();
        size_t m = rvine_structure_.min_array(tree, edge);
        
        u_e = Eigen::MatrixXd(b.size, 2);
        u_e.col(0) = hfunc2.col(edge);
        if (m == rvine_structure_.struct_array(tree, edge, true)) {
          u_e.col(1) = hfunc2.col(m - 1);
        } else {
          u_e.col(1) = hfunc1.col(m - 1);
        }
        
        if ((var_types[0] == "d") || (var_types[1] == "d")) {
          u_e.conservativeResize(b.size, 4);
          u_e.col(2) = hfunc2_sub.col(edge);
          if (m == rvine_structure_.struct_array(tree, edge, true)) {
            u_e.col(3) = hfunc2_sub.col(m - 1);
          } else {
            u_e.col(3) = hfunc1_sub.col(m - 1);
          }
        }
        
        // pdf contribution only from edges that include response
        if (edge < n_responses) {
          pdf.segment(b.begin, b.size) =
            pdf.segment(b.begin, b.size)
               .cwiseProduct(edge_copula->pdf(u_e));
        }
        
        // h-functions are only evaluated if needed in next step
        if (rvine_structure_.needed_hfunc1(tree, edge)) {
          hfunc1.col(edge) = edge_copula->hfunc1(u_e);
          if (var_types[1] == "d") {
            u_e_sub = u_e;
            u_e_sub.col(1) = u_e.col(3);
            hfunc1_sub.col(edge) = edge_copula->hfunc1(u_e_sub);
          }
        }
        
        if (rvine_structure_.needed_hfunc2(tree, edge)) {
          hfunc2.col(edge) = edge_copula->hfunc2(u_e);
          if (var_types[0] == "d") {
            u_e_sub = u_e;
            u_e_sub.col(0) = u_e.col(2);
            hfunc2_sub.col(edge) = edge_copula->hfunc2(u_e_sub);
          }
        }
      }
    }
  };
  
  if (trunc_lvl > 0) {
    tools_thread::ThreadPool pool((num_threads == 1) ? 0 : num_threads);
    pool.map(do_batch, tools_batch::create_batches(u.rows(), num_threads));
    pool.join();
  }
  
  return pdf;
}
