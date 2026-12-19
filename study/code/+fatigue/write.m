function write(T,p)
for k=1:width(T)
 if isnumeric(T.(k)),T.(k)=compose('%.17g',T.(k));end
end
writetable(T,p,'Encoding','UTF-8');
end
