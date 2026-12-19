function G=kernel(r,a,c)
r=r(:).';a=a(:);q=a*r/c.KneeStress;
G=q.^c.HighSlope/c.KneeCycles;
lo=q<1;G(lo)=q(lo).^c.LowSlope/c.KneeCycles;
end
