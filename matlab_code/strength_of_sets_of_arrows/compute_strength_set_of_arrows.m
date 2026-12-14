function c=compute_strength_set_of_arrows(Sigma_X,A,varargin);

% A computes n_gen variables X_gen from n_given variables X_given
% Sigma_X is the covariance matrix of the n=n_given+n_gen variables X=(X_given,X_gen)
% varargin specifies the set S of edges whose srength is computed

[eins num_edges]=size(varargin);
[n_gen n]=size(A);
n_given=n-n_gen;

% compute the structure matrix A_S that contains only those entries that
% correspond to the edges S

A_S=zeros(n_gen, n);
for l=1:num_edges
   i=varargin{l}(1,1);
   j=varargin{l}(1,2);
   A_S(j-n_given,i)=A(j-n_given,i);
end

% compute the sructure marix A_CS containing only those entries 
% that correspond to the complement of S
A_CS=A-A_S;


% compute the variance of the noise corresponding to X_gen
Id=eye(n_gen);
P=[zeros(n_gen,n_given),Id]; 
Sigma_E=(P-A)*Sigma_X*(P-A)';

%create independent variables X for the additional noise 
Sigma_X_D=diag(diag(Sigma_X));

Sigma_X_D

Sigma_E_S=Sigma_E+A_S*Sigma_X_D*A_S';

A_1=zeros(n_gen,n_given);
A_1=A_CS(:,1:n_given);

A_2=zeros(n_gen,n_gen);
A_2=A_CS(:,n_given+1:n);
% new structure equation 
% X= (X_given \oplus E_S)  + A_ext*X,
% where A_ext is the extension of A_CS to a square matrix.
% hence X=(Id-A_ext)^{-1} * (X_given \oplus E_S) 
% Let E_ext=X_given \oplus E_S

A_ext=[zeros(n_given,n);A_CS];
A_ext

Sigma_E_ext=[Sigma_X_D(1:n_given,1:n_given),zeros(n_given,n_gen);zeros(n_gen,n_given),Sigma_E_S];

Id=eye(n);
Sigma_X_S=inv(Id-A_ext)*Sigma_E_ext*inv(Id-A_ext)';

c=Dcov(Sigma_X,Sigma_X_S);

end

