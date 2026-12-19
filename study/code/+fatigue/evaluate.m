function [d,used]=evaluate(p,s,a,c,policy)
a=a(:);used=false(size(a));
if p.method=="Prefix",d=fatigue.prefix_eval(s.prefix,a,c);return;end
if p.method=="Domain"
 used=a<p.b(1)|a>p.b(2);
 if policy=="direct",d=fatigue.kernel(p.r,a,c)*p.n;
 else
  d=zeros(size(a));d(~used)=fatigue.kernel(p.r,a(~used),c)*p.n;
  if policy=="pooled",d(used)=fatigue.kernel(s.r,a(used),c)*s.n;
  elseif policy=="prefix",d(used)=fatigue.prefix_eval(s.prefix,a(used),c);
  end
 end
else,d=fatigue.kernel(p.r,a,c)*p.n;
end
end
