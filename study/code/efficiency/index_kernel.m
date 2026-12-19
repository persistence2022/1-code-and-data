function d=index_kernel(r,n,a,c)
a=a(:);assert(all(isfinite(a)&a>=0),'Index:InvalidQuery','Queries must be finite and nonnegative.');
q=a*r(:)'/c.KneeStress;g=q.^c.HighSlope/c.KneeCycles;
lo=q<1;g(lo)=q(lo).^c.LowSlope/c.KneeCycles;d=g*n(:);
end
