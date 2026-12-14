function Sigma_Y=est_Cov_time_series(Y,q,cl)

%%% input:
%%%    1) Y: matrix of format d x T, multivariate time series data d is the dimension and T the number of time instances
%%%    2) q: is the order of the underlying stochastic process 
%%%    3) cl: upper bound on correlation length. Used for generating i.i.d.-like data from the time series

%%% output:
%%%    matrix of format d*(q+1) x d*(q+1), describes covariance between the variables Y^1_t,...,Y^d_t,Y^1_{t+1},...,Y^d_{t+1},...,Y^1_{t+q},...,Y^d_{t+q}

[d T]=size(Y);
sample_size=floor(T/cl);
  
X=zeros(d*(q+1),sample_size);
for i=1:sample_size
    index=(i-1)*cl+1; 
    X(:,i)=reshape(Y(:,index:index+q),d*(q+1),1);
end

Sigma_Y=cov(X');

end
