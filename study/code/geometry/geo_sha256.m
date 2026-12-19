function h=geo_sha256(path)
f=fopen(path,'rb');assert(f>=0);b=fread(f,Inf,'*uint8');fclose(f);
md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
