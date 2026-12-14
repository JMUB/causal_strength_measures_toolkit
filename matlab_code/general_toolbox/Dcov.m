function distance=Dcov(Sigma,Sigma_S)

%%% input:
%%%    1) Sigma: d x d matrix, covariance between d variables
%%%    2) Sigma_S: d x d matrix, covariance of the same variables w.r.t. a different distribution

%%% output: 
%%%    distance: non-negative number describing the relative entropy distance under Gaussianity assumption     

[num_variables num_variables_add]=size(Sigma);

distance=0.5*(trace(inv(Sigma_S)*Sigma) - reallog(det(Sigma)/det(Sigma_S))-num_variables);

end


