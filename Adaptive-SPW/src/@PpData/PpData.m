classdef PpData
    % PPDATA  Class for storing pseudopotential data.
    %    pp = PPDATA(ATOM) reads the pseudopotential provided by users,
    %    which should be in the path 'RootToKSSOLV/ppdata', if user
    %    do not provide the file, it will load the default pseudopotential
    %    file provided by KSSOLV corresponding to the ATOM, which can also
    %    be found in the path 'RootToKSSOLV/ppdata/default'.
    %
    %    pp = PPDATA(asym) reads the pseudopotential corresponding to the
    %    atom symbol asym.
    %
    %    pp = PPDATA(num) reads the pseudopotential corresponding to the
    %    atom number num.
    %
    %    Note: Currently only UPF files are supported.
    %
    %      >> pp = PpData('H')
    %
    %         pp =
    %
    %           PpData with properties:
    %
    %                  anum: 1
    %                  info: [1x1 struct]
    %                 venum: 1
    %                     r: [602x1 double]
    %                   rab: [602x1 double]
    %                  vloc: [602x1 double]
    %               rho_atc: []
    %             semilocal: []
    %                nonloc: [1x1 struct]
    %               rhoatom: [602x1 double]
    %
    %    See also upfread.
    %
    %    Reference page in Help browser
    %       doc PspData
    
    %  Copyright (c) 2016-2017 Yingzhou Li and Chao Yang,
    %                          Stanford University and Lawrence Berkeley
    %                          National Laboratory
    %  This file is distributed under the terms of the MIT License.
    properties
        anum
        info
        venum
        r
        rab
        vloc
        rho_atc
        semilocal
        nonloc
        rhoatom
        drhoc
        spinorb % needed for FR calculation, jjj is the quantum number of orbital-spin angle function
    end
    methods
        function pp = PpData(varargin)
            persistent scalarFallbackWarned;
            
            if nargin < 1
                return;
            end
            
            if ischar(varargin{1})
                asym = varargin{1};
            elseif isa(varargin{1},'Atom')
                atom = varargin{1};
                num = atom.anum;
                asym = num2sym(num);
            elseif isnumeric(varargin{1})
                num = varargin{1};
                asym = num2sym(num);
            end
            
            isfr = varargin{2}; % whether full relativistic pseudopotential
            
            [pptype,ppext] = kssolvpptype();
            
            % ppregexp = [asym '[._-]' pptype '[\w.-]*(?i)(' ppext ')(?-i)'];
            % Correction in Case of 'V'. Liangyu Wang. 2026/05/26. 
            % Same Below.
            ppregexp = ['^' asym '[._-]' pptype '[\w.-]*(?i)(' ppext ')(?-i)'];

            pppath = [kssolvroot 'ppdata/'];
            ppfile = dirregexp(pppath,ppregexp);
            if isempty(ppfile) || strcmpi(pptype,'default')
                % the file path is assigned here according to isfr
                if ~isfr
                    pppath = [kssolvroot 'ppdata/default/'];
                else
                    pppath = [kssolvroot 'ppdata/default_FR/'];
                end
                % ppregexp = [asym '[._-][\w.-]*(?i)(' ppext ')(?-i)'];
                ppregexp = ['^' asym '[._-][\w.-]*(?i)(' ppext ')(?-i)'];
                ppfile = dirregexp(pppath,ppregexp);
                if isempty(ppfile) && isfr
                    % A scalar-relativistic species contributes a spin-diagonal
                    % nonlocal term in a mixed-PP SOC calculation.
                    pppath = [kssolvroot 'ppdata/default/'];
                    ppfile = dirregexp(pppath,ppregexp);
                    if ~isempty(ppfile)
                        if isempty(scalarFallbackWarned)
                            scalarFallbackWarned = {};
                        end
                        if ~any(strcmp(scalarFallbackWarned,asym))
                            warning('KSSOLV:PpData:ScalarFallback', ...
                                ['No FR pseudopotential for %s; using its ' ...
                                 'scalar-relativistic PP without an atomic SOC term.'],asym);
                            scalarFallbackWarned{end+1} = asym;
                        end
                    end
                end
            end
            if isempty(ppfile)
                error('The pseudopotential file does not exist.');
            end
            
            switch lower(ppext)
                case 'upf'
                    pp = upfread(pp,ppfile);
                case 'psp8'
                    pp = psp8read(pp,ppfile);
                otherwise
                    error(['The pseudopotential file type'...
                        ' is not supported.']);
            end
            
            fprintf('The pseudopotential for %s is loaded from %s\n',...
                num2sym(pp.anum),ppfile);
            
        end
    end
end
