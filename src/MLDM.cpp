#include "RcppArmadillo.h"
#include "MLDM.h"
using namespace arma;
using namespace Rcpp;

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]

Rcpp::List MLDM(int mcmc_samples,
                arma::mat z,
                arma::vec n,
                arma::vec m,
                arma::mat v,
                arma::mat R,
                arma::mat x,
                int reference_region,
                double metrop_sd_rho_trans,
                Rcpp::Nullable<int> alpha_keep = R_NilValue,  //0: no; 1: yes
                Rcpp::Nullable<int> alpha_burnin = R_NilValue, 
                Rcpp::Nullable<int> alpha_thin = R_NilValue,  
                Rcpp::Nullable<double> sigma2_gamma_prior = R_NilValue,
                Rcpp::Nullable<double> a_sigma2_prior = R_NilValue,
                Rcpp::Nullable<double> b_sigma2_prior = R_NilValue,
                Rcpp::Nullable<arma::mat> Sigma_inv_scale_prior = R_NilValue,
                Rcpp::Nullable<double> Sigma_inv_df_prior = R_NilValue,
                Rcpp::Nullable<arma::mat> theta_init = R_NilValue,
                Rcpp::Nullable<arma::mat> gamma_init = R_NilValue,
                Rcpp::Nullable<arma::mat> alpha_init = R_NilValue,
                Rcpp::Nullable<arma::vec> sigma2_init = R_NilValue,
                Rcpp::Nullable<arma::mat> Sigma_inv_init = R_NilValue,
                Rcpp::Nullable<double> rho_init = R_NilValue){
 
//Defining Parameters and Quantities of Interest
arma::mat g = x;
int d = z.n_cols;
int c = n.size();
int p_v = v.n_cols;
int sum_n = sum(n);
int p_g = g.n_cols;

//Reference region
int ref = reference_region - 1;
arma::uvec nonref(d-1);
int idx = 0;
for(int j = 0; j < d; ++j){
   if(j != ref){
     
     nonref(idx) = j;
     idx++;
   
     }
   }

//kappa
arma::mat M = arma::repmat(m, 1, (d-1));
arma::mat kappa = z.cols(nonref) +
                  -0.50*M;
       
//X           
arma::mat X(sum_n, c); X.fill(0.00);
int counter = 0;
for(int j = 0; j < c; ++j){
  
   int start = counter;
   int end = counter +
             n[j] +
             -1;
   X(arma::span(start, end), j).ones();
   counter = counter +
             n[j];
  
   }
  
//G
arma::mat G(sum_n, (c*p_g), arma::fill::zeros);
if(p_g > 0){

  counter = 0;
  for(int j = 0; j < c; ++j){
  
     int start = counter;
     int end = counter + 
               n[j] + 
               -1;
     G(arma::span(start, end), arma::span(j*p_g, (j+1)*p_g - 1)) = g.rows(start, end);
     counter = counter + 
               n[j];
   
     }
  
  }
  
//X_star
arma::mat X_star = arma::join_rows(X, G);

//v_design
Rcpp::List v_design_list(d-1);
int total_rows = (d-1)*c*(1 + p_g);
arma::mat v_design(total_rows, 
                   (p_v*c*(1 + p_g)), 
                   arma::fill::zeros);
if(p_v > 0){
  
  for(int j = 0; j < (d-1); ++j){
  
     int k = nonref(j);
    
     arma::mat block(c*(1 + p_g), 
                     (p_v*c*(1 + p_g)), 
                     arma::fill::zeros);
     arma::rowvec vrow = v.row(k) - v.row(ref);  
  
     for(int l = 0; l < c*(1 + p_g); ++l){
        block.submat(l, 
                     (l*p_v), 
                     l, 
                     (l*p_v + p_v - 1)) = vrow;
        }
     v_design_list[j] = block;

     }

  for(int j = 0; j < (d-1); ++j){
  
     arma::mat block = Rcpp::as<arma::mat>(v_design_list[j]);
     v_design.rows((j*c*(1 + p_g)), 
                   ((j + 1)*c*(1 + p_g) - 1)) = block;

     }
  
  }

if(p_v == 0){
  for(int j = 0; j < (d-1); ++j){
    
     arma::mat block(c*(1 + p_g), (p_v*c*(1 + p_g)), arma::fill::zeros);
     v_design_list[j] = block;
    
     }
  }

//Parameters
arma::cube theta((c*(1 + p_g)), (d-1), mcmc_samples); theta.fill(0.00);
arma::cube beta(c, (d-1), mcmc_samples); beta.fill(0.00);
arma::cube delta((c*p_g), (d-1), mcmc_samples); delta.fill(0.00);
arma::cube gamma(p_v, (c*(1 + p_g)), mcmc_samples); gamma.fill(0.00);
arma::vec gamma_long(p_v*c*(1 + p_g)); gamma_long.fill(0.00);
arma::mat alpha(sum_n, (d-1)); alpha.fill(0.00);
arma::mat sigma2(c, mcmc_samples); sigma2.fill(0.00);
arma::cube Sigma_inv((c*(1 + p_g)), (c*(1 + p_g)), mcmc_samples); Sigma_inv.fill(0.00);
arma::vec rho(mcmc_samples); rho.fill(0.00);
arma::mat omega(sum_n, (d-1)); omega.fill(0.00);

int alpha_keep_ind = 0;
if(alpha_keep.isNotNull()){
  alpha_keep_ind = Rcpp::as<int>(alpha_keep);
  }
int alpha_burnin_ind = 0;
if(alpha_burnin.isNotNull()){
  alpha_burnin_ind = Rcpp::as<int>(alpha_burnin);
  }
int alpha_thin_ind = 1;
if(alpha_thin.isNotNull()){
  alpha_thin_ind = Rcpp::as<int>(alpha_thin);
  }
arma::cube alpha_samples;
int alpha_counter = 0;
if(alpha_keep_ind == 1){
   
  int alpha_n_samples = 1 +
                        (mcmc_samples - alpha_burnin_ind - 1)/alpha_thin_ind;

  alpha_samples.set_size(sum_n, 
                         (d-1), 
                         alpha_n_samples);
  
  }

//Prior Information
double sigma2_gamma = 10000.00;
if(sigma2_gamma_prior.isNotNull()){
  sigma2_gamma = Rcpp::as<double>(sigma2_gamma_prior);
  }
arma::mat gamma_prior_cov_inv = arma::eye((c*(1 + p_g)*p_v), (c*(1 + p_g)*p_v))/sigma2_gamma;

double a_sigma2 = 0.01;
if(a_sigma2_prior.isNotNull()){
  a_sigma2 = Rcpp::as<double>(a_sigma2_prior);
  }
arma::vec shape_update = n*(d-1)/2.00 +
                         a_sigma2;
  
double b_sigma2 = 0.01;
if(b_sigma2_prior.isNotNull()){
  b_sigma2 = Rcpp::as<double>(b_sigma2_prior);
  }

arma::mat Sigma_inv_scale((c*(1 + p_g)), (c*(1 + p_g))); Sigma_inv_scale.eye();
if(Sigma_inv_scale_prior.isNotNull()){
  Sigma_inv_scale = Rcpp::as<arma::mat>(Sigma_inv_scale_prior);
  }
arma::mat Sigma_inv_scale_inv = inv_sympd(Sigma_inv_scale);

double Sigma_inv_df = c*(1 + p_g) +
                      1.00;
if(Sigma_inv_df_prior.isNotNull()){
  Sigma_inv_df = Rcpp::as<double>(Sigma_inv_df_prior);
  }

//Initial Values
theta.slice(0).zeros();
if(theta_init.isNotNull()){
  theta.slice(0) = Rcpp::as<arma::mat>(theta_init);
  }

gamma.slice(0).fill(0.00);
if(gamma_init.isNotNull()){
  gamma.slice(0) = Rcpp::as<arma::mat>(gamma_init);
  }
gamma_long = arma::vectorise(gamma.slice(0));
arma::vec prod = v_design*gamma_long;
arma::mat theta_prior_mean = arma::reshape(prod, 
                                           (c*(1 + p_g)), 
                                           (d-1));

if(alpha_init.isNotNull()){
  alpha = Rcpp::as<arma::mat>(alpha_init);
  }
if(alpha_keep_ind == 1 && alpha_burnin_ind == 0){
  
  alpha_samples.slice(alpha_counter) = alpha;
  alpha_counter++;
  
  }

arma::mat temp_mat(sum_n, d); temp_mat.fill(0.00);
for(int j = 0; j < (d-1); ++j){
  temp_mat.col(nonref(j)) = X_star*theta.slice(0).col(j) +
                            alpha.col(j);
  }

sigma2.col(0).fill(1.00);
if(sigma2_init.isNotNull()){
  sigma2.col(0) = Rcpp::as<arma::vec>(sigma2_init);
  }
arma::colvec sigma2_col = sigma2.col(0);  
arma::vec diag_vals;                     
for(int j = 0; j < c; ++j){
  
   arma::vec rep_block(n(j), arma::fill::value(1.00/sigma2_col(j)));
   diag_vals = arma::join_cols(diag_vals, rep_block);

   }
arma::mat alpha_prior_cov_inv = ((d - 1.00)/d)*arma::diagmat(diag_vals);

Sigma_inv.slice(0) = arma::eye((c*(1 + p_g)), (c*(1 + p_g)));
if(Sigma_inv_init.isNotNull()){
  Sigma_inv.slice(0) = Rcpp::as<arma::mat>(Sigma_inv_init);
  }

rho(0) = 0.50;
if(rho_init.isNotNull()){
  rho(0) = Rcpp::as<double>(rho_init);
  }
arma::mat Q_piece = arma::diagmat(arma::sum(R, 1)) +
                    -R;
arma::mat Q = rho(0)*Q_piece +
              (1.00 - rho(0))*eye(d, d);

//H matrix
arma::mat H = Q.submat(nonref, nonref) +
              -((1.00 - rho(0))/d)*arma::ones(d-1, d-1);
              
double log_deter_H = 0.00; 
double sign_H = 0.00;     
log_det(log_deter_H, sign_H, H);

//Metropolis Settings
int acctot_rho_trans = 1;

//Main Sampling Loop
for(int j = 1; j < mcmc_samples; ++j){
    
   theta.slice(j) = theta.slice(j-1);
   for(int k = 0; k < (d-1); ++k){
     
      int region_k = nonref(k);
     
      //log_sum_exp
      arma::mat temp_mat_reduced = temp_mat;
      temp_mat_reduced.shed_col(region_k);
     
      arma::vec log_sum_exp(temp_mat_reduced.n_rows);
      for(arma::uword l = 0; l < temp_mat_reduced.n_rows; ++l){
        
         arma::rowvec row = temp_mat_reduced.row(l);
         double max_val = row.max();
         log_sum_exp(l) = max_val + 
                          log(sum(exp(row - max_val)));
     
         }
     
      //omega
      omega.col(k) = omega_update(X_star,
                                  m,
                                  theta.slice(j).col(k),
                                  alpha.col(k),
                                  log_sum_exp);
      
      //theta
      theta.slice(j).col(k) = theta_update(k,
                                           X_star,
                                           H.row(k).t(),
                                           c,
                                           p_g,
                                           n,
                                           kappa.col(k),
                                           omega.col(k),
                                           theta.slice(j),
                                           alpha.col(k),
                                           Sigma_inv.slice(j-1),
                                           log_sum_exp,
                                           theta_prior_mean,
                                           theta_prior_mean.col(k));
      
      //alpha
      arma::vec alpha_prior_mean = (arma::sum(alpha, 1) - alpha.col(k))/(d - 1.00);
      alpha.col(k) = alpha_update(X_star,
                                  sum_n,
                                  kappa.col(k),
                                  omega.col(k),
                                  theta.slice(j).col(k),
                                  log_sum_exp,
                                  alpha_prior_mean,
                                  alpha_prior_cov_inv);
      temp_mat.col(nonref(k)) = X_star*theta.slice(j).col(k) +
                                alpha.col(k);

      }

   //Store alpha
   if(alpha_keep_ind == 1){
     if(j >= alpha_burnin_ind &&(j - alpha_burnin_ind) % alpha_thin_ind == 0){

       alpha_samples.slice(alpha_counter) = alpha;
       alpha_counter++;

       }
     }
   
   //gamma
   Rcpp::List gamma_output = gamma_update(v_design_list,
                                          c,
                                          d,
                                          p_v,
                                          p_g,
                                          theta.slice(j),
                                          Sigma_inv.slice(j-1),
                                          H,
                                          gamma_prior_cov_inv);
   gamma.slice(j) = Rcpp::as<arma::mat>(gamma_output[0]);
   gamma_long = Rcpp::as<arma::vec>(gamma_output[1]);
   arma::vec prod = v_design*gamma_long;
   theta_prior_mean = arma::reshape(prod,  
                                    c*(1 + p_g), 
                                    (d-1));
   
   //sigma2
   int counter = 0;
   for(int k = 0; k < c; ++k){
     
      sigma2(k,j) = sigma2_update(k,
                                  counter,
                                  n(k),
                                  d,
                                  alpha,
                                  shape_update(k),
                                  b_sigma2);
      counter = counter +
                n(k);
     
      }
   arma::colvec sigma2_col = sigma2.col(j);  
   arma::vec diag_vals;                     
   for(int k = 0; k < c; ++k){
     
      arma::vec rep_block(n(k), arma::fill::value(1.00/sigma2_col(k)));
      diag_vals = arma::join_cols(diag_vals, rep_block);
     
      }
   alpha_prior_cov_inv = ((d - 1.00)/d)*arma::diagmat(diag_vals);
   
   //Sigma_inv
   Sigma_inv.slice(j) = Sigma_inv_update(c,
                                         d,
                                         p_g,
                                         v_design_list,
                                         theta.slice(j),
                                         gamma_long,
                                         H,
                                         Sigma_inv_scale_inv,
                                         Sigma_inv_df);
   
   //rho
   Rcpp::List rho_output = rho_update(nonref,
                                      c,
                                      d,
                                      p_g,
                                      R,
                                      theta.slice(j),
                                      Sigma_inv.slice(j),
                                      rho(j-1),
                                      Q,
                                      H,
                                      log_deter_H,
                                      theta_prior_mean,
                                      metrop_sd_rho_trans,
                                      acctot_rho_trans);
   rho(j) = Rcpp::as<double>(rho_output[0]);
   acctot_rho_trans = Rcpp::as<int>(rho_output[1]);
   Q = Rcpp::as<arma::mat>(rho_output[2]);
   H = Rcpp::as<arma::mat>(rho_output[3]);
   log_deter_H = Rcpp::as<double>(rho_output[4]);
   
   //beta
   beta.slice(j) = theta.slice(j).rows(0, (c - 1));
   
   //delta
   if(p_g > 0){
     delta.slice(j) = theta.slice(j).rows(c, (c*(1 + p_g) - 1));
     }
   
   //Progress
   if((j + 1) % 10 == 0){ 
     Rcpp::checkUserInterrupt();
     }
    
   if(((j + 1) % int(round(mcmc_samples*0.10)) == 0)){
      
      double completion = round(100*((j + 1)/(double)mcmc_samples));
      Rcpp::Rcout << "Progress: " << completion << "%" << std::endl;
      
      double accrate_rho_trans = round(100*(acctot_rho_trans/(double)j));
      Rcpp::Rcout << "rho Acceptance: " << accrate_rho_trans << "%" << std::endl;
      
      Rcpp::Rcout << "*******************" << std::endl;
      
      }
    
     }
  
   Rcpp::List results = Rcpp::List::create(Rcpp::Named("beta") = beta,
                                           Rcpp::Named("gamma") = gamma,
                                           Rcpp::Named("delta") = delta,
                                           Rcpp::Named("sigma2") = sigma2,
                                           Rcpp::Named("Sigma_inv") = Sigma_inv,
                                           Rcpp::Named("rho") = rho,
                                           Rcpp::Named("reference_region") = reference_region,
                                           Rcpp::Named("nonref") = nonref + 1,
                                           Rcpp::Named("acctot_rho_trans") = acctot_rho_trans);

   if(alpha_keep_ind == 1){
     results["alpha"] = alpha_samples;
     }

   return(results);
  
   }


