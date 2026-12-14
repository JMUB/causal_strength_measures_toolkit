function X=generate_X_from_noise(A,E,varargin);

%%% input:
%%%    1) A: structure matrix with format n_gen x n. Consists of two parts A=[A_1,A_2], where A_1 has format n_gen x (n-n_gen) and A_2 has format
%%%          n_gen x n_gen and is lower triangular with zero diagonal. Describes the recursive generation of n_gen many variables from n_given=n-n_gen
%%%          variables   
%%%    2) E: matrix with format n_gen x sample_size. Describes sample_size many values of the noise variables E_{n_given+1},...,E_n
%%%    3) varargin: matrix X_given with format n_given x sample_size. Desribes sample_size many values of the variables X_1,...,X_{n_given}. If
%%%                 this input is skipped, one implicitly assumes n_given=0 and A must be a square matrix       

%%%  output: 
%%%     X: matrix with format n x sample_size, describes sample_size many observations of X_1,...,X_n

[n_gen n]=size(A);
n_given=n-n_gen;
Id=eye(n_gen);
A_1=A(:,1:n_given);
A_2=A(:,n_given+1:n);


[eins some_X_are_given]=size(varargin)

if some_X_are_given==1
 X_given=varargin{1};
 X_gen=inv(Id-A_2)*E+A_1*X_given;
 X=[X_given;X_gen]; 
else 
 X=inv(Id-A)*E; 
end

end 
