function main_comparison_two_variables(sample_size)

%%% This function computes the causal strength for the causal structure X_1 --> X_2 with X_2= a*X_1+E for different values of a.
%%% This produces Figure 8 (left: use sample_size=500, right: use sample_size=2000) in the paper.

n_gen=2;
n=2;
%%% specify variances of the noise
s_E=ones(n_gen,1);
%%% corresponding covariance matrix
Sigma_E=diag(s_E);


Id=eye(n);

for j=1:10
   struct_coeff(j)=0.1*j;
   A=[0,0;struct_coeff(j),0];
   E=normrnd(zeros(n_gen,sample_size),s_E*ones(1,sample_size),n_gen,sample_size);
   X=generate_X_from_noise(A,E);
   Sigma_X=inv(Id-A)*Sigma_E*inv(Id-A)'; 
   c_est(j)=strength_set_of_arrows(X,A,[1,2]);     
    c_th(j)=compute_strength_set_of_arrows(Sigma_X,A,[1,2]);
end 



plot(struct_coeff,c_est,'*',struct_coeff,c_th,'+');

end


