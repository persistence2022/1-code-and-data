function [d,outside]=evaluate_index(o,a,c)
a=a(:);assert(all(isfinite(a)&a>=0),'Index:InvalidQuery','Queries must be finite and nonnegative.');
outside=false(size(a));m=o.method;
if m=="PooledDense",d=index_kernel(o.r,o.n,a,c);return;end
if m=="FullPrefix",d=idxeval(o.index,a,c);return;end
outside=a<o.b(1)|a>o.b(2);inside=~outside;d=zeros(size(a));
if startsWith(m,"DomainDense"),d(inside)=index_kernel(o.r,o.n,a(inside),c);
elseif startsWith(m,"DomainIndex"),d(inside)=idxeval(o.index,a(inside),c);
else
 q=a(inside)*o.scale/c.KneeStress;
 d(inside)=index_kernel(o.r,o.n,a(inside),c)+(q.^c.LowSlope*o.low+q.^c.HighSlope*o.high)/c.KneeCycles;
end
if endsWith(m,"Pooled"),d(outside)=index_kernel(o.backup.r,o.backup.n,a(outside),c);
elseif endsWith(m,"Prefix"),d(outside)=idxeval(o.backup,a(outside),c);
else,d(outside)=NaN;end
end
function D=idxeval(o,a,c)
D=zeros(size(a));positive=a>0;if ~any(positive),return;end
ap=a(positive);[~,~,b]=histcounts(c.KneeStress./ap,[-Inf;o.r;Inf]);
q=ap*o.scale/c.KneeStress;p=o.P(b);s=o.S(b);v=zeros(size(q));
has=p>0;v(has)=q(has).^c.LowSlope.*p(has);
has=s>0;v(has)=v(has)+q(has).^c.HighSlope.*s(has);D(positive)=v/c.KneeCycles;
assert(all(isfinite(D)),'Index:NumericalRange','Damage overflow; rescale or bound the input.');
end
