#include "RcppArmadillo.h"
#include "MLDM.h"
using namespace arma;
using namespace Rcpp;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]

arma::cube p_signal_marginal_full_create(int reference_region,
                                         arma::cube beta,
                                         arma::cube gamma,
                                         arma::mat v,
                                         arma::cube delta,
                                         arma::mat x){
//p_signal_full
int c = beta.n_rows;
int d = beta.n_cols + 1;
int mcmc_samples = beta.n_slices;

int p_g = x.n_cols;
int N = x.n_rows;

if(reference_region < 1 || reference_region > d || N == 0 || p_g == 0 ||
   delta.n_rows != c*p_g || delta.n_cols != beta.n_cols ||
   delta.n_slices != beta.n_slices){
   Rcpp::stop("Invalid reference region or beta, delta, x dimensions.");
   }

int ref = reference_region - 1;

arma::uvec nonref(d-1);
int idx = 0;
for(int k = 0; k < d; ++k){
   if(k != ref){
     
     nonref(idx) = k;
     idx++;
   
     }
   }

if(v.n_rows != d || gamma.n_rows != v.n_cols ||
   gamma.n_cols != c*(1+p_g) || gamma.n_slices != beta.n_slices){
   Rcpp::stop("Invalid gamma or v dimensions.");
   }

arma::mat v_contrast(d-1, v.n_cols);
for(int k = 0; k < (d-1); ++k){
   v_contrast.row(k) = v.row(nonref(k)) -
                       v.row(ref);
   }

arma::cube p_signal_full(c, d, mcmc_samples); p_signal_full.fill(0.00);
for(int j = 0; j < mcmc_samples; ++j){

   arma::mat gamma_beta = gamma.slice(j).cols(0, c - 1);   
   arma::mat correction  = v_contrast*gamma_beta;                  
   arma::mat beta_full  = beta.slice(j) - correction.t();

   arma::mat gamma_delta = gamma.slice(j).cols(c, c*(1+p_g)-1);
   arma::mat delta_full = delta.slice(j) - (v_contrast*gamma_delta).t();  

   for(int i = 0; i < c; ++i){
      // Same pooled covariate profiles for every disease group.
      arma::mat delta_i = delta_full.rows(i*p_g, (i+1)*p_g-1);
      arma::mat eta(N, d, arma::fill::zeros);
      arma::mat eta_nonref = x*delta_i;
      eta_nonref.each_row() += beta_full.row(i);
      eta.cols(nonref) = eta_nonref;

      // Stable softmax, followed by averaging over individuals.
      eta.each_col() -= arma::max(eta, 1);
      arma::mat prob = arma::exp(eta);
      arma::vec denom = arma::sum(prob, 1);
      prob.each_col() /= denom;
      p_signal_full.slice(j).row(i) = arma::mean(prob, 0);
      }
   }

return(p_signal_full);

}



