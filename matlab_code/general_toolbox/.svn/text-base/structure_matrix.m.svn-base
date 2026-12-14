%function A=structure_matrix(X,n_gen)
function A=structure_matrix(X)


[n sample_size]=size(X);
%n_given=n-n_gen

%A=zeros(n_gen,n);
A=zeros(n,n);
%for j=1:n_gen
for j=1:n
%  A(j,1:j-1+n_given)=ridge(X(j+n_given,:)',X(1:j-1+n_given,:)',0.1); 
  A(j,1:j-1)=ridge(X(j,:)',X(1:j-1,:)',0.1); 
end

A

end

