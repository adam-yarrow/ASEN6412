function TestMEgPC()
% Synthetic regression test; no aircraft simulation or plotting required.
% Uses both static and GP inputs through the original normalization helpers.
rng(42,'twister');
N=4000; NT=1500; times=0:0.25:6; p=3; d=2;
sp={struct('min',2,'max',6,'path','testStatic')};
gp=struct('YtruncSigma',3); const=struct('nStates',3);
train=makeData(2*rand(d,N)-1,times,gp);
test=makeData(2*rand(d,NT)-1,times,gp);
o=struct('theta1',0.03,'refineEvery',1,'maxElements',16);
[C,D]=FitMEgPC_ToMC(train,p,times,true,d,sp,gp,const,0,test,o);
assert(D.nElements(1)==1 && D.nElements(end)>1);
assert(all(diff(D.nElements)>=0));
assert(isequal(size(D.xEst),[3,numel(times),N]));
assert(isequal(size(D.xEst_TEST),[NT,numel(times),3]));
assert(isequal(size(D.RMSE_TEST),[3,NT]));
assert(max(abs(D.mean(2,:)-2))<1e-10);
assert(max(abs(D.variance(2,:)-5/3))<1e-10);
assert(max(abs(D.mean(3,:)-7))<1e-10);
assert(max(abs(D.variance(3,:)))<1e-20);
for it=1:numel(times)
    assert(abs(sum([D.elements{it}.weight])-1)<1e-12);
end
est=EvaluateMEgPC(D.yNorm_TEST,C,D);
assert(max(abs(est(:)-D.xEst_TEST(:)))<1e-10);
% Check the evaluation at boundaries and exact linear state.
Y=[-1,0,1,0.5;1,0,-1,0];
edge=EvaluateMEgPC(Y,C,D,numel(times));
assert(max(abs(edge(:,1,2)-(2+Y(1,:)'+2*Y(2,:)')))<1e-10);
% Compare against a single-element fit at the same polynomial order.
o.maxElements=1;
[~,G]=FitMEgPC_ToMC(train,p,times,true,d,sp,gp,const,0,test,o);
assert(all(G.nElements==1));
% Reshape avoids transpose of an N-D slice in MATLAB.
truth=reshape(test.x(1,end,:),NT,1);
rmseME=sqrt(mean((D.xEst_TEST(:,end,1)-truth).^2));
rmseGlobal=sqrt(mean((G.xEst_TEST(:,end,1)-truth).^2));
assert(rmseME<rmseGlobal);
fprintf('TestMEgPC passed: %d final elements, final RMSE %g vs %g global.\n',D.nElements(end),rmseME,rmseGlobal);
end

function raw=makeData(Y,times,gp)
N=size(Y,2); T=numel(times);
raw.x=zeros(3,T,N);
raw.x(1,:,:)=reshape(tanh(times(:)*Y(1,:)),1,T,N);
raw.x(2,:,:)=reshape(repmat(2+Y(1,:)+2*Y(2,:),T,1),1,T,N);
raw.x(3,:,:)=7;
% Matches GetNormalizedStdVariables: [rawStochasticValues{:}]' is d x N.
raw.rawStochasticValues={4+2*Y(1,:)'};
raw.Ygp=gp.YtruncSigma*Y(2,:);
end
