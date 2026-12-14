function main_random_strengths(dim)

sample_size=1000;

num_runs=100;


C_est_vec=[];
C_th_vec=[];
for l=1:num_runs
  A=zeros(dim,dim);   
  for i=1:dim
    for j=1:i-1
      A(i,j)=normrnd(0,1);   
    end
  end
  
   
  
 
%A=[0,0;2,0];
%A=[0,0,0;1,0,0;2,1,0];
%A=[0,0;1,0];
%A=[0,0,0,0;1,0,0,0;1,1,0,0;1,1,1,0];
%  lower diagonal structure matrix


%%% generate noise vector with appropriate dimension
[n_gen n]=size(A);
E=normrnd(0,1,n_gen,sample_size);
Sigma_E=eye(n_gen);

%%%% generate data from a linear model, given the noise vector above

X=generate_X_from_noise(A,E);


%%%% estimate and compute strength when structure matrix A is given

Id=eye(n);
Sigma_X=inv(Id-A)*Sigma_E*inv(Id-A)'; 

C_est=zeros(n_gen,n);
C_th=zeros(n_gen,n);
for j=1:n_gen
  for i=1:j-1
    C_est(j,i)=strength_set_of_arrows(X,A,[i,j]);     
    C_th(j,i)=compute_strength_set_of_arrows(Sigma_X,A,[i,j]);
    C_th_vec=[C_th_vec,C_th(j,i)]; 
    C_est_vec=[C_est_vec,C_est(j,i)];   
  end 
end

C_est

C_th

l

end

scatter(C_th_vec,C_est_vec,'*');

end

