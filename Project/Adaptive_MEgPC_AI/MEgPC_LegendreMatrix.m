function P = MEgPC_LegendreMatrix(Y,lo,hi,A)
% Vectorized version of BuildPC_LegendreBasis, with element-local mapping.
% Y: d x N, global normalized coordinates. P: N x nBasis.
Z=2*(Y-lo)./(hi-lo)-1; n=size(Y,2); p=max(A(:));
P=ones(n,size(A,1));
if n==0, return; end
for j=1:size(A,2)
    z=Z(j,:)'; L=ones(n,p+1);
    if p>=1, L(:,2)=z; end
    for k=2:p
        L(:,k+1)=((2*k-1)*z.*L(:,k)-(k-1)*L(:,k-1))/k;
    end
    % E[P_k^2]=1/(2*k+1) for uniform probability density 1/2.
    L=L.*sqrt(2*(0:p)+1);
    P=P.*L(:,A(:,j)+1);
end
end
