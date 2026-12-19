function h=sha(path)
fid=fopen(path,'rb');assert(fid>0);cl=onCleanup(@()fclose(fid));b=fread(fid,Inf,'*uint8');
d=java.security.MessageDigest.getInstance('SHA-256');d.update(b);
h=lower(reshape(dec2hex(typecast(d.digest(),'uint8'),2).',1,[]));
end
