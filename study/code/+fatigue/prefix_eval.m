function D=prefix_eval(o,a,c)
a=a(:);threshold=c.KneeStress./a;
[~,~,b]=histcounts(threshold,[-Inf;o.r;Inf]);k=b-1;
P=o.P;S=o.S;q=a*o.scale/c.KneeStress;
D=(q.^c.LowSlope.*P(k+1)+q.^c.HighSlope.*S(k+1))/c.KneeCycles;
end
