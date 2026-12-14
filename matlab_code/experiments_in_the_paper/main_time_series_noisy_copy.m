function main_time_series_noisy_copy(T)

% T: length of the time series (number of time instances)

%%% This function is a modified version of the function main_time_series. Its only goal is to show divergence of causal strength for
%%% the noisy copy operation.

%%% generate time series using arsim

% dim: number of interacting time series
dim=2;





for m=1:10

  epsilon=1/2^m;

  pot(m)=m;

  B=[0,sqrt(1-epsilon^2);sqrt(1-epsilon^2),0];
  [d l]=size(B);
  q=l/d;
  % offset
  w=zeros(1,dim);
  % noise covariance
  Sigma_E=1*eye(dim)*epsilon^2;
  % create time series data
  Y=arsim(w,B,Sigma_E,T)';

  % fit AR-model using arfit
  qmax=5;
  [w,B_est,C_est,sbc,fbe,th]=arfit(Y',1,qmax);
  % B_est is estimated matrix of AR-coefficients


  % compute strength of edge specified by "pair" and estimate it (for comparison)
  pair=[1,2];
  % specify correlation length (required for generating i.i.d-like data) 
  cl=10;   
  Sigma_Y=Cov_time_series(B,Sigma_E);
  Sigma_Y_data=est_Cov_time_series(Y,q,cl)
  c_th(m)=compute_strength_in_time_series(Sigma_Y,B,pair);
  c_est(m)=strength_in_time_series(Y,B,pair,cl);
  c_est
  c_th
end

plot(pot,c_est,'*',pot,c_th,'+');

end

