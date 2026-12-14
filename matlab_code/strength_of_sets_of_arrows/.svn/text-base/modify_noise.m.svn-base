function E_S=modify_noise(E,X,A_S)

%%% generates modified noise corresponding to the modified structure equations


%%%% input:
%%%%   1) E: matrix with format n_gen x sample_size, noise vector E_{given+1},...,E_n correponding to the observed variables X_{given+1},...,X_n
%%%%   2) X: matrix with format n x sample_size, sample_size  many observations of X_1,...,X_n       
%%%%   3) A_S: matrix with format n_gen x n where n_gen=n-n_given, contains only the entries of teh structure matrix A that correspond to the edges 
%%%%           whose strength is computed


%%%% output: 
%%%%     E_S: matrix with format n_gen x sample_size defining the values of the modified noise variables

[num_variables sample_size]=size(X);

for j=1:num_variables
 p=randperm(sample_size);
 Xp(j,:)=X(j,p);
end

% generate permuted X-values

E_S=E+ A_S*Xp;

end



