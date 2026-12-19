function geo_json(path,x)
f=fopen(path,'w','n','UTF-8');assert(f>=0);clean=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(x,PrettyPrint=true));
end
