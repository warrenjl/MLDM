#include "RcppArmadillo.h"
#include "MLDM.h"
using namespace arma;
using namespace Rcpp;
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
Rcpp::List rho_update(arma::uvec nonref,
                      int c,
                      int d,
                      int p_g,
                      arma::mat R,
                      arma::mat theta,
                      arma::mat Sigma_inv,
                      double rho_old,
                      arma::mat Q,
                      arma::mat H,
                      double log_deter_H,
                      arma::mat theta_prior_mean_mat,
                      double metrop_sd_rho_trans,
                      int acctot_rho_trans){

arma::mat Q_old = Q;
arma::mat H_old = H;
double log_deter_H_old = log_deter_H;
double rho_trans_old = log(rho_old/(1.00 - rho_old));
arma::mat B = theta - theta_prior_mean_mat;

double denom = c*(1 + p_g)*0.50*log_deter_H_old +
               -0.50*arma::trace(Sigma_inv*B*H_old*B.t()) +
               -rho_trans_old +
               -2.00*log(1.00 + exp(-rho_trans_old));

double rho_trans = R::rnorm(rho_trans_old,
                            metrop_sd_rho_trans);
double rho = 1.00/(1.00 + exp(-rho_trans));
arma::mat Q_piece = arma::diagmat(arma::sum(R, 1)) +
                    -R;
Q = rho*Q_piece +
    (1.00 - rho)*eye(d, d);
H = Q.submat(nonref, nonref) +
    -((1.00 - rho)/d)*arma::ones(d-1, d-1);
    
double sign_H = 0.00;
log_det(log_deter_H,
        sign_H,
        H);

double numer = c*(1 + p_g)*0.50*log_deter_H +
               -0.50*arma::trace(Sigma_inv*B*H*B.t()) +
               -rho_trans +
               -2.00*log(1.00 + exp(-rho_trans));

double ratio = exp(numer - denom);
double acc = 1;
if(ratio < R::runif(0.00, 1.00)){

  Q = Q_old;
  H = H_old;
  log_deter_H = log_deter_H_old;
  rho = rho_old;
  acc = 0;

  }

acctot_rho_trans = acctot_rho_trans +
                   acc;

return Rcpp::List::create(Rcpp::Named("rho") = rho,
                          Rcpp::Named("acctot_rho_trans") = acctot_rho_trans,
                          Rcpp::Named("Q") = Q,
                          Rcpp::Named("H") = H,
                          Rcpp::Named("log_deter_H") = log_deter_H);

}