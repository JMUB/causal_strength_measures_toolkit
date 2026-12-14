function distance=D(X,X_S)

k=5;   % kth neighbor for density estimation

%%% estimates the relative entropy distance between two distributions in R^n from two matrices of observations

[num_variables sample_size]=size(X);
[num_variables_S sample_size_S]=size(X);
if num_variables ~= num_variables_S
   print('number of variables do not coincide')
end

d=euclid_dist(X);

d_S=euclid_dist_S(X,X_S);

d_sort=sort(d')';
d_S_sort=sort(d_S')';

%d_sort(1,:)
%d_S_sort(1,:)


%for i=1:sample_size
%  r(i)=min([min(d(i,1:(i-1))),min(d(i,(i+1):sample_size))]);
%end  

k=fix(sqrt(sample_size));


r=d_sort(:,k+1)';  % note that the smallest entry is zero
s=d_S_sort(:,k)';


%for i=1:sample_size
%  s(i)=min(d_S(i,:));
%end

%plot(r,'*');
%hold all;
%plot(s,'+');



distance= (num_variables/sample_size)*sum(reallog(s./r));

distance = distance + reallog(sample_size_S/(sample_size-1));



end





