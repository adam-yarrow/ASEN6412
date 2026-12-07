function x = EvaluateMEgPC(Y,Cmatrix,pceData,timeIdx)
% Evaluate on new global normalized inputs Y (d x N).
% x: N x numel(timeIdx) x nStates. Default: all fitted times.
if nargin<4, timeIdx=1:numel(Cmatrix); end
assert(size(Y,1)==size(pceData.basisOrders_jk,2),'Wrong input dimension.');
assert(all(isfinite(Y(:))) && all(abs(Y(:))<=1+1e-10),'Inputs outside [-1,1].');
Y=max(-1,min(1,Y));
assert(all(timeIdx>=1 & timeIdx<=numel(Cmatrix) & timeIdx==floor(timeIdx)),'Invalid time indices.');
N=size(Y,2); S=size(Cmatrix{1},2); x=nan(N,numel(timeIdx),S);
for j=1:numel(timeIdx)
    it=timeIdx(j); E=pceData.elements{it};
    for k=1:numel(E)
        idx=find(MEgPC_Membership(Y,E(k).lo,E(k).hi));
        if isempty(idx), continue; end
        P=MEgPC_LegendreMatrix(Y(:,idx),E(k).lo,E(k).hi,pceData.basisOrders_jk);
        x(idx,j,:)=reshape(P*Cmatrix{it}(:,:,k),numel(idx),1,S);
    end
end
assert(all(isfinite(x(:))),'Incomplete element coverage or nonfinite predictions.');
end
