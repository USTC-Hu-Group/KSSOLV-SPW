function KSSOLV_startup()
% Initialize only this implementation. Use a fresh MATLAB session to switch.
root=fileparts(mfilename('fullpath'));other='Adaptive-SPW';
if endsWith(root,'Adaptive-SPW'),other='Pilot-SPW';end
paths=strsplit(path,pathsep);
for j=1:numel(paths)
 if contains(strrep(paths{j},'\','/'),['/' other '/'])
  error('SPW:PathIsolation','Start a fresh MATLAB session before switching implementations.');
 end
end
addpath(fullfile(root,'util'));addpath(genpath(fullfile(root,'src')));
addpath(genpath(fullfile(root,'external')));addpath(fullfile(root,'examples'));
switchver('CPU');
end
