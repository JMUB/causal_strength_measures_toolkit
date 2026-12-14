function Sigma_X=Cov_time_series(B,Sigma_E)

%%% input 
%%%   1) B=[B1,...,Bq]: matrix of AR-coefficients of a d-dimensional process of order q, format of B is d x (q+1)  
%%%   2) Sigma_E: covariance matrix of the noise for one time instance

%%% output: 
%%%    covariance matrix of Y^1_t,...,Y^d_t,Y^1_{t+1},...,Y^d_{t+1},...,Y^1_{t+q},...,Y^d_{t+q}
%%%    whenever B and Sigma_E admit a stationary AR-process


%%% idea: 
%%%     1) the variables Y above are stacked to variables X_k with k from 1 to d*(q+1) 
%%%     2) B and Sigma_E define an interation X_new = F*X +E where X_new corresponds to all Y one time step further 
%%%     3) the covariance matrix of X_new is thus computed from the covariance matrix of X via Sigma_X_new= F*Sigma_X*F' +Sigma_E
%%%     4) Setting Sigma_X_new=Sigma_X yields Sigma_X - F*Sigma_X*F' =Sigma_E
%%%     5) thus, Sigma_X = (Id-F_Ad)^{-1} (Sigma_E) where Id denotes the identity operator on the set of matrices and F_Ad the operator  M \mapsto F*M*F'    
%%%     to this end, Sigma_X  has to be vectorizes, such that F_Ad and Id are usual matrices


[d l]=size(B);
q=l/d;

%%% 

G=zeros(d,d,q);
for i=1:q
    G(:,:,i)=B(:,(i-1)*d+1:i*d);
end

for j=1:q
    p(j)=q-j+1;
end
G_reflect=G(:,:,p);


% B_reflect=[Bq,...,B1]
B_reflect=reshape(G,d,d*q);


F=zeros(l,l);
for i=0:q-1
    for j=1:q-i
       F((j-1+i)*d+1:(j+i)*d,(j-1)*d+1:j*d)=G_reflect(:,:,i+1);
    end
end

F_Ad=kron(F,F);

F_Ad

H=inv(eye(l^2)-F_Ad);

H

Sigma_E_gesamt=kron(Sigma_E,eye(q))

Sigma_E

vec_E=reshape(Sigma_E_gesamt,l^2,1);

Sigma_X_given_vec=H*vec_E


Sigma_X_given=reshape(Sigma_X_given_vec,l,l)
K=[eye(l);B_reflect]

Sigma_X=K*Sigma_X_given*K'+ [zeros(q*d,(q+1)*d);[zeros(d,q*d),Sigma_E]];

end
