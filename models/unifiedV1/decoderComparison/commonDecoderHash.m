function value=commonDecoderHash(input)
% SHA256 of a named file or numeric IEEE double vector; no state substitution.
digest=java.security.MessageDigest.getInstance('SHA-256');
if isnumeric(input)
    bytes=typecast(double(input(:)),'uint8'); digest.update(typecast(bytes,'int8'));
else
    fid=fopen(char(input),'rb'); assert(fid>=0,'Cannot read hash source: %s',input);
    closeFile=onCleanup(@() fclose(fid));
    while true
        bytes=fread(fid,1048576,'*uint8'); if isempty(bytes), break; end
        digest.update(typecast(bytes(:),'int8'));
    end
end
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2)',1,[]));
end
