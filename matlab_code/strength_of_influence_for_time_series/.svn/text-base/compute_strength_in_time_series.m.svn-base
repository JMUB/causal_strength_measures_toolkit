function c=compute_strength_in_time_series(Sigma_Y,B,pair)

%%% inputs
%%%   1) Sigma_Y: covariance matrix of the d*(q+1) variables Y^1_t,...,Y^d_t,Y^1_{t+1},...,Y^d_{t+1},...,Y^1_{t+q},...,Y^d_{t+q}
%%%   2) B=[B1,...,Bq]: matrix of AR-coefficients
%%%   3) pair: [i,j] ordered pair with i,j \in {1,...,d}, specifies which influence should be computed (influence of i on j)

[d l]=size(B);

%%% compute order from the format 
q=l/d;


for j=1:q*d
    ident(j)=j;
end
ident

%%% if the d*(q+1) variables Y_t+j^i above are denoted by X_k with (k\in {1,...,d*(q=1)}) -- which corresponds to ignoring the time structure,
%%% B defines a structure matrix A that is now computed 
   
p=zeros(1,q*d);
for j=1:q
        i=q-j+1;
        p((j-1)*d+1:j*d)=ident((i-1)*d+1:i*d);
end
A=[B(:,p),zeros(d,d)];


%%%  computing the strength of pair=[i,j] corresponds to computing the strength of a set of q edges between different X_k (those from 
%%%  Y^i_{t-l}  to Y^j_t for l=1:q

edges=cell(1,q);

cause=pair(1,1);
effect=pair(1,2);
for j=1:q
  edges{j}(1,2)=effect+q*d;
  edges{j}(1,1)=cause+(j-1)*d;
end 

%%%% this function call reduces the problem of estimating causal strength in time series to the problem of estimating strength of a set of arrows in i.i.d data
c=compute_strength_set_of_arrows(Sigma_Y,A,edges{:});

end
