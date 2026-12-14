function c=strength_sets_of_arrows(X,A,varargin);

%%% input:
%%%    1) X: matrix with format n x sample_size. Sample_size many samples of n-tuples (x_1,...,x_n) i.i.d drawn from some 
%%%          joint distribution P(X_1,...,X_n)
%%%    2) A: structure matrix with format n_gen x n. The algorithm then assumes the following generating model:
%%%          first one splits X into X=[X_given;X_gen] , where X_gen consists of the last n_given variables and X_given of the first 
%%%          n_given=n-n_gen variables.    
%%%          X_gen= A X +E where E is the noise and A=[A1,A2] where A_1 is an arbitrary matrix with format n_gen x n_given and
%%%          A2 is a lower triangular matrix with format n_gen x _gen
%%%    3) varargin: set S of edges whose strength should be computed. Format [i_1,j_1],...,[i_r,j_r]. Note that all target nodes j_l 
%%%          need to be larger than n_given 



%%%  output: c: strength of the set of edges     


[n sample_size]=size(X);

[eins number_edges]=size(varargin);
for j=1:number_edges
  a(j)=varargin{j}(1,1);
  b(j)=varargin{j}(1,2);  
end

first_target_node=min(b)
last_target_node=max(b)

[n_gen n2]=size(A);

if n2 ~= n
   lprint('number of columns of A differ from the number of rows of X')
end

%n_given=first_target_node-1
% this is the number of v/is/ei/janzing/nonlinngam/drafts/Causal_Strength/Code_for_putting_onlineariables that are unaffected by the deletion of arrows


%n=last_target_node;
%this is the number of relevant variables


n_given=n-n_gen
% this is the number of variables whose values need *not* be generated in modified structural equations.



%restrict data matrix to the relevant rows (variables):
%X=X(1:n,:);


A
n
first_target_node


% restrict structure matrix to an interval of relevant rows and columns (input and output variables):  
%A=A(first_target_node-n_given:n-n_given,1:n);

% consider the part of the variables with number between first_target_node and last_target_node:
X_gen=X(n_given+1:n,:);

% compute the noise:

n_gen

size(X_gen)

size(A)

size(X)

E=X_gen-A*X;

% compute the marix A_S containing only those entries of A that correspond to the set S of edges
A_S=zeros(n_gen, n);
for l=1:number_edges
   i=varargin{l}(1,1);
   j=varargin{l}(1,2);
   A_S(j-n_given,i)=A(j-n_given,i);
end


% compute the matrix A_CS containing only those entries that correspond to the complement of S
A
A_S
A_CS=A-A_S;


% split data columns into X_A and X_B 
% Note: as opposed to the splittig into two groups of variables X_given and X_gen, this groups the *instances*, X_B is the data set that is used for
% generating the modified distribution after destroying the edges, X_A is not modfied and kept as reference for computing the relative entropy 
% distance


sample_size_A=fix(sample_size/2);
sample_size_B=sample_size-sample_size_A;

X_A=X(:,1:sample_size_A);
X_B=X(:,sample_size_A+1:sample_size);
E_B=E(:,sample_size_A+1:sample_size);


% use X_B to generate data from the modified structure equation

E_S=modify_noise(E_B,X_B,A_S);

fprintf('Aufruf')
size(A_CS)
size(E_S)
size(X_A)

%X_S=generate_X_from_noise(A_CS,E_S,X_A(1:n_given,:));
X_S=generate_X_from_noise(A_CS,E_S,X_B(1:n_given,:));

% estimate distance between distribution of X_A and X_mod

c=D(X_A,X_S);

end
