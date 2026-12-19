function o=prefix(r,n,c)
r=r(:);n=n(:);scale=max(r);z=r/scale;
o=struct('r',r,'scale',scale,'P',[0;cumsum(n.*z.^c.LowSlope)],...
 'S',[flipud(cumsum(flipud(n.*z.^c.HighSlope)));0]);
end
