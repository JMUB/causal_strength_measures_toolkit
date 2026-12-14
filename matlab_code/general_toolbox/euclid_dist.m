function d=euclid_dist(X)

%%% estimates the euclidian distance of m points in R^dim

[dim m]=size(X);

Q=X'*X;
        
for i=1:m
  for j=1:m
     d(i,j)=sqrt(Q(j,j)-2*Q(i,j)+Q(i,i));
  end
end


end





