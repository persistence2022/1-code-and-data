function o=uniform(r,n,K)
e=linspace(min(r),max(r),K+1);[~,~,bin]=histcounts(r,e);
w=accumarray(bin,n,[K 1],@sum,0);v=accumarray(bin,n.*r,[K 1],@sum,0);
keep=w>0;o=struct('r',v(keep)./w(keep),'n',w(keep));
end
