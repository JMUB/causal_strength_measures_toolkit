function c_est=strength_in_time_series(Y,B,pair,cl)

%%% input:
%%%    1) Y: matrix of format d x T observations of T time instances from a multivariate time series of dimension d.
%%%    2) B=[B1,...,Bq] matrix of format d x q
%%         (check!!!), specifies the AR-coeffients of order q
%%%    3) pair=[k,l] with k,l between 1 and d defines which influence is estimated: influence from k to l 
%%%    4) cl: upper bound on correlation length, used to generate i.i.d.-like data from the time series, values with distance cl and more are     treated as independent


[d T]=size(Y);
[d_test l]=size(B);

q=fix(l/d);

q

sample_size=floor(T/cl);

% stack the vectors corresponding to different time points to larger vectors


X=zeros(d*(q+1),sample_size);
for i=1:sample_size
    index=i*(cl-1)+1; 
    X(:,i)=reshape(Y(:,index:index+q),d*(q+1),1);
end

X


% reshape the AR-coefficients to a structure matrix


for j=1:q*d
    ident(j)=j;
end
ident

p=zeros(1,q*d);
for j=1:q
        i=q-j+1;
        p((j-1)*d+1:j*d)=ident((i-1)*d+1:i*d);
end

A=[B(:,p),zeros(d,d)];


%%% the pair [k,l] defines q edges, namely the one sfrom Y^k_{t+m} to Y^l_{t+q} for all m=1:q

edges=cell(1,q);

cause=pair(1,1);
effect=pair(1,2);
for j=1:q
  edges{j}(1,2)=effect+q*d;
  edges{j}(1,1)=cause+(j-1)*d;
end 

edges{:}


fprintf('test')

size(X)
size(A)


%%% this function call reduces the estimation of the influence from component k on component l of a multivariate time series 
%%% to the estimation of the strength of a set of arrows in i.i.d data 
c_est=strength_set_of_arrows(X,A,edges{:});

end
   
      





