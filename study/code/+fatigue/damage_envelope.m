function out=damage_envelope(r,n,rhat,nhat,bounds,c)
assert(isvector(bounds)&&numel(bounds)==2&&all(isfinite(bounds))&&0<bounds(1)&&bounds(1)<bounds(2));
assert(isscalar(c.KneeStress)&&isfinite(c.KneeStress)&&c.KneeStress>0);
assert(isscalar(c.KneeCycles)&&isfinite(c.KneeCycles)&&c.KneeCycles>0);
assert(isscalar(c.LowSlope)&&isscalar(c.HighSlope)&&all(isfinite([c.LowSlope,c.HighSlope]))&&min(c.LowSlope,c.HighSlope)>0);
[r,n]=pool(r,n);[rhat,nhat]=pool(rhat,nhat);
a=c.KneeStress./r;b=c.KneeStress./rhat;
a=a(a>bounds(1)&a<bounds(2));b=b(b>bounds(1)&b<bounds(2));
x=unique([bounds(:);a;b]);leftRight=x==bounds(1)|x==bounds(2);
f=ismember(x,a);h=ismember(x,b);
D=fatigue.kernel(r,x,c)*n;Dhat=fatigue.kernel(rhat,x,c)*nhat;
assert(all(isfinite(D)&isfinite(Dhat)&D>0&Dhat>0));
e=Dhat./D-1;
[emin,imin]=min(e);[emax,imax]=max(e);
[abserr,iw]=max(abs(e));
if c.LowSlope>=c.HighSlope
    lower=f|leftRight;upper=h|leftRight;
else
    lower=h|leftRight;upper=f|leftRight;
end
assert(abs(min(e(lower))-emin)<=5e-13*max(1,abs(emin)));
assert(abs(max(e(upper))-emax)<=5e-13*max(1,abs(emax)));
out=struct('coefficient',x,'error',e,'endpoint',leftRight,'full',f,'other',h,...
    'minimum',emin,'maximum',emax,'minAt',x(imin),'maxAt',x(imax),'maxAbsolute',abserr,'worstAt',x(iw),...
    'atEnd',max(abs(e(leftRight))),'fullOnlyMax',max(e(f|leftRight)),'fullOnlyMin',min(e(f|leftRight)));
end
function [r,n]=pool(r,n)
r=r(:);n=n(:);
assert(numel(r)==numel(n)&&all(isfinite(r)&r>0&isfinite(n)&n>=0)&&any(n>0));
pos=n>0;[r,~,link]=unique(r(pos));n=accumarray(link,n(pos));
assert(all(isfinite(n)));
end
