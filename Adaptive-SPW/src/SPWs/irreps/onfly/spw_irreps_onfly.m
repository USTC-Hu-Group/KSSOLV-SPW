function info = spw_irreps_onfly(cry,ik,varargin)
%SPW_IRREPS_ONFLY Query the operation-driven backend in the Crystal setting.
assert(isa(cry,'Crystal') && isscalar(ik) && isfinite(ik) && ik==fix(ik) ...
    && ik>=1 && ik<=cry.nkpts,'SPWs:Onfly:Input','Invalid Crystal/k index.');
assert(cry.nspin==1 && ~cry.lspinorb,'SPWs:ScalarOnly', ...
    'This public SPW implementation supports scalar nspin=1 without SOC.');
sector = 'single';
p = inputParser;
addParameter(p,'PythonExecutable','');
addParameter(p,'OnflyRoot','');
addParameter(p,'Symprec',1e-5,@(x)isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>0);
addParameter(p,'Tolerance',1e-7,@(x)isnumeric(x)&&isscalar(x)&&isfinite(x)&&x>0);
addParameter(p,'Operations',[]);
parse(p,varargin{:}); o = p.Results;
payload = struct('lattice',double(cry.supercell), ...
    'fractional_positions',double(cry.xyzlist/cry.supercell), ...
    'species',double(cry.alist(:).'), ...
    'kpoint',double(cry.kpts(ik,:)*cry.supercell.'/(2*pi)), ...
    'symprec',o.Symprec,'tol',o.Tolerance,'onfly_root',char(o.OnflyRoot), ...
    'sector',sector);
if ~isempty(o.Operations)
    payload.rotations = o.Operations.rotations;
    payload.translations = o.Operations.translations;
end
executable = char(o.PythonExecutable);
if isempty(executable), executable = getenv('KSSOLV_ONFLY_PYTHON'); end
if isempty(executable)
    try, env = pyenv; executable = char(env.Executable); catch, executable = ''; end
end
if isempty(executable), executable = 'python'; end
persistent cache_keys cache_values;
key = [executable,jsonencode(payload)];
if isempty(cache_keys), cache_keys={}; cache_values={}; end
hit=find(strcmp(cache_keys,key),1);
if ~isempty(hit), info=cache_values{hit}; return; end
bridge = fullfile(fileparts(mfilename('fullpath')),'spw_onfly_bridge.py');
infile = [tempname,'.json']; outfile = [tempname,'.mat'];
cleanup = onCleanup(@()cleanup_files(infile,outfile));
% All numerical data and source-root options travel as data, not shell code.
for path = {executable,bridge,infile,outfile}
    assert(isempty(regexp(path{1},'["%!$`\r\n&|<>^]','once')), ...
        'SPWs:Onfly:ShellPath','Unsupported shell metacharacter in path.');
end
fid = fopen(infile,'w','n','UTF-8');
assert(fid>0,'SPWs:Onfly:IO','Cannot create backend input file.');
closefile = onCleanup(@()fclose(fid));
fprintf(fid,'%s',jsonencode(payload)); clear closefile;
[status,output] = system(sprintf('"%s" "%s" "%s" "%s"',executable,bridge,infile,outfile));
assert(status==0,'SPWs:Onfly:Backend','On-the-fly backend failed:\n%s',output);
info = load(outfile);
info.dimensions = double(info.dimensions);
info.diagnostics = jsondecode(info.diagnostics_json);
info.metadata = jsondecode(info.metadata_json);
info = rmfield(info,{'diagnostics_json','metadata_json'});
cache_keys{end+1}=key; cache_values{end+1}=info;
if numel(cache_keys)>32, cache_keys(1)=[]; cache_values(1)=[]; end
end

function cleanup_files(varargin)
for i = 1:nargin
    if isfile(varargin{i}), delete(varargin{i}); end
end
end
