function [d,cl]=evaluated_code(P)
%EVALUATED_CODE Access to the local functions of the evaluated code, unchanged.
% A temporary copy of the evaluated code, with one added line that gives access to
% its local functions. The source must have the hash of the frozen file.
src=fullfile(P.src,'KI_SSDM_v19.m');rec=jsondecode(fileread(P.rec));md=java.security.MessageDigest.getInstance('SHA-256');q=fopen(src,'r');b=fread(q,Inf,'*uint8');fclose(q);
hash=lower(reshape(dec2hex(typecast(md.digest(b),'uint8'))',1,[]));want=struct2cell(rec.files);assert(any(strcmp(hash,want)),'The code differs from the frozen file');
d=tempname;mkdir(d);t=native2unicode(b','UTF-8');t=strrep(t,'function R=KI_SSDM_v19(mode,overrides)',sprintf('function varargout=KI_states_copy(mode,varargin)\nif iscell(mode),[varargout{1:nargout}]=feval(mode{1},mode{2:end});return;end\nerror(''copy for figures only'');\nend\n\nfunction R=unused_main(mode,overrides)'));
q=fopen(fullfile(d,'KI_states_copy.m'),'w');fwrite(q,unicode2native(t,'UTF-8'));fclose(q);addpath(d);cl=onCleanup(@()drop(d));
end

function drop(d),if contains(path,d),rmpath(d);end,if isfolder(d),rmdir(d,'s');end,end
