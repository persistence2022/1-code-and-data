function o=build_index(method,s,b,c)
method=string(method);o=struct('method',method);r=s.r(:);n=s.n(:);
assert(all(isfinite(r)&r>0)&all(isfinite(n)&n>0)&all(diff(r)>0));
if method=="PooledDense",o.r=r;o.n=n;return;end
if method=="FullPrefix",o.index=index(r,n,c);return;end
assert(0<b(1)&&b(1)<b(2)&&all(isfinite(b)));
L=r<=c.KneeStress/b(2);H=r>=c.KneeStress/b(1);I=~L&~H;o.b=b;
if startsWith(method,"DomainDense")
 [rl,nl]=tail(r(L),n(L),c.LowSlope);[rh,nh]=tail(r(H),n(H),c.HighSlope);
 o.r=[rl;r(I);rh];o.n=[nl;n(I);nh];
elseif startsWith(method,"DomainIndex")
 o.index=index(r(I),n(I),c,max(r));
 o.index.P=o.index.P+sum(n(L).*(r(L)/max(r)).^c.LowSlope);
 o.index.S=o.index.S+sum(n(H).*(r(H)/max(r)).^c.HighSlope);
elseif startsWith(method,"DomainMomentDense")
 o.r=r(I);o.n=n(I);o.scale=max(r);
 o.low=sum(n(L).*(r(L)/o.scale).^c.LowSlope);
 o.high=sum(n(H).*(r(H)/o.scale).^c.HighSlope);
else,error('Unknown method');end
if endsWith(method,"Pooled"),o.backup=struct('r',r,'n',n);
elseif endsWith(method,"Prefix"),o.backup=index(r,n,c);end
end
function z=index(r,n,c,scale)
if nargin<4,scale=max(r);end
z=struct('r',r,'scale',scale,'P',[0;cumsum(n.*(r/scale).^c.LowSlope)],...
 'S',[flipud(cumsum(flipud(n.*(r/scale).^c.HighSlope)));0]);
end
function [r,n]=tail(r,n,p)
if numel(r)<2,return;end
C=sum(n);z=(r/r(end)).^p;f=(sum(n.*z)/C-z(1))/(1-z(1));
assert(f>=-1e-14&&f<=1+1e-14);f=min(1,max(0,f));r=r([1,end]);n=C*[1-f;f];
keep=n>0;r=r(keep);n=n(keep);
end
