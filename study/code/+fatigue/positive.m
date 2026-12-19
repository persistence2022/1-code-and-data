function out=positive(r,n,a,c,order)
r=r(:);n=n(:);if nargin<5,order=(1:numel(r)).';end
assert(all(n>0)&&all(r>0)&&all(isfinite([r;n])));
t=tic;C=sum(n);G=fatigue.kernel(r,a,c);D=G*n;
assert(all(D>0));A=[ones(1,numel(r));C*G./D];
rowScale=sqrt(sum(A.^2,2));As=A./rowScale;
w=n/C;active=order(:);iterations=0;roundingMass=0;rankTol=1e-13;
while numel(active)>1
 B=As(:,active);[~,S,V]=svd(B);sv=diag(S);
 numericalRank=sum(sv>rankTol*max(sv(1),realmin));
 if numericalRank>=numel(active),break;end
 v=V(:,end);if max(v)<-min(v),v=-v;end
 pos=find(v>max(abs(v))*1e-14);assert(~isempty(pos));
 [theta,j]=min(w(active(pos))./v(pos));remove=pos(j);
 candidate=w(active)-theta*v;
 negative=candidate<0;
 assert(all(candidate(negative)>-1e-12),'Unexpected negative reduction weight.');
 roundingMass=roundingMass+sum(abs(candidate(negative)));
 candidate(negative)=0;candidate(remove)=0;
 w(active)=candidate;active=active(candidate>0);iterations=iterations+1;
end
weights=w(active)*C;d=G(:,active)*weights;
fitError=max(abs(d./D-1));countError=abs(sum(weights)/C-1);
out=struct('range',r(active),'weights',weights,'indices',active,'nodes',numel(active),...
 'relativeResidual',fitError,'countRelativeError',countError,'iterations',iterations,...
 'rankTolerance',rankTol,'roundingMassNormalized',roundingMass,...
 'accepted',all(weights>=0)&&fitError<=1e-8&&countError<=1e-10,...
 'seconds',toc(t),'method','classical_positive_nullspace');
end
