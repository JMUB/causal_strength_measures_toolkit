function d_S=euclid_dist_S(X,X_S)

%%% estimates the euclidian distance of m points in R^dim to k points in R^dim

[dim m]=size(X);
[dim_S k]=size(X_S);

if dim~=dim_S
 print('dimensions do not coincide');
end


for i=1:m
  for j=1:k
     d_S(i,j)=sqrt((X(:,i)-X_S(:,j))'*(X(:,i)-X_S(:,j)));
  end
end


end





