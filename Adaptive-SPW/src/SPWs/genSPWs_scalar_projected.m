function M = genSPWs_scalar_projected(cry,ik,info,method)
%GENSPWS_SCALAR_PROJECTED Scalar SPWs from orbit-local matrix projectors.
%   METHOD='columns' projects standard PW columns until the character rank
%   is reached. METHOD='svd' assembles full projectors as a reference.
if nargin<4, method='columns'; end
assert(ismember(method,{'columns','svd'}),'SPWs:Scalar:Method', ...
    'Method must be columns or svd.');
assert(strcmp(info.sector,'single'),'SPWs:Scalar:Sector', ...
    'Scalar projectors require single-valued irreps.');
grid=Ggrid(ik,cry); rec=2*pi*inv(cry.supercell).';
G=round([grid.gkx,grid.gky,grid.gkz]/rec); q=G+cry.kpts(ik,:)/rec;
N=size(G,1); nops=numel(info.Xtc); dims=info.dimensions(:); na=numel(dims);
perm=zeros(N,nops); phase=complex(zeros(N,nops));
for g=1:nops
    qt=q/info.Xtc{g}(1:3,1:3); labels=qt-cry.kpts(ik,:)/rec;
    assert(max(abs(labels-round(labels)),[],'all')<1e-7, ...
        'SPWs:Scalar:NotLittle','Operation does not preserve k.');
    [found,perm(:,g)]=ismember(round(labels),G,'rows');
    assert(all(found),'SPWs:Scalar:GridNotClosed','PW grid is not symmetry closed.');
    phase(:,g)=exp(-2*pi*1i*(qt*info.translations(g,:).'));
end
chars=cellfun(@trace,info.Xrep);
coeff=cell(na,1);
for a=1:na
    coeff{a}=complex(zeros(dims(a),nops));
    for g=1:nops
        coeff{a}(:,g)=(dims(a)/nops)*conj(info.Xrep{a,g}(:,1));
    end
end
rows=cell(na,max(dims)); cols=rows; values=rows; counts=zeros(na,1);
seen=false(N,1);
for seed=1:N
    if seen(seed),continue;end
    orbit=unique(perm(seed,:)); seen(orbit)=true; L=numel(orbit);
    local_perm=zeros(L,nops); orbit_phase=phase(orbit,:);
    chi=complex(zeros(1,nops));
    for g=1:nops
        [found,loc]=ismember(perm(orbit,g),orbit);
        assert(all(found),'SPWs:Scalar:Orbit','Incomplete PW orbit.');
        local_perm(:,g)=loc;
        chi(g)=sum(orbit_phase(loc==(1:L)',g));
    end
    mult_complex=conj(chars)*chi.'/nops; mult=round(real(mult_complex));
    assert(max(abs(mult_complex-mult))<1e-7 && all(mult>=0) && sum(dims.*mult)==L, ...
        'SPWs:Scalar:Character','Irrep table or orbital phases disagree.');
    global_rows=orbit(:);
    for a=1:na
        m=mult(a); if m==0,continue;end
        if strcmp(method,'columns')
            Q=complex(zeros(L,m)); rankQ=0;
            for source=1:L
                targets=local_perm(source,:).';
                weights=coeff{a}(1,:).*orbit_phase(source,:);
                v=accumarray(targets,weights.',[L,1]);
                if rankQ>0
                    v=v-Q(:,1:rankQ)*(Q(:,1:rankQ)'*v);
                    v=v-Q(:,1:rankQ)*(Q(:,1:rankQ)'*v);
                end
                length_v=norm(v);
                if length_v>1e-8
                    rankQ=rankQ+1; Q(:,rankQ)=v/length_v;
                    if rankQ==m,break;end
                end
            end
            assert(rankQ==m,'SPWs:Scalar:Rank','Projector rank mismatch.');
        else
            P=complex(zeros(L));
            for g=1:nops
                O=full(sparse(local_perm(:,g),1:L,orbit_phase(:,g),L,L));
                P=P+coeff{a}(1,g)*O;
            end
            [Q,S,~]=svd(P,'econ');
            assert(sum(diag(S)>1e-7)==m,'SPWs:Scalar:Rank', ...
                'Projector rank mismatch.');
            Q=Q(:,1:m);
        end
        blocks=cell(dims(a),1); blocks{1}=Q;
        for j=2:dims(a),blocks{j}=complex(zeros(L,m));end
        for g=1:nops
            loc=local_perm(:,g); action=orbit_phase(:,g).*Q;
            for j=2:dims(a)
                block=blocks{j};
                block(loc,:)=block(loc,:)+coeff{a}(j,g)*action;
                blocks{j}=block;
            end
        end
        for j=1:dims(a)
            block=blocks{j}; block(abs(block)<1e-13)=0;
            [rr,cc,vv]=find(block);
            rows{a,j}{end+1}=global_rows(rr);
            cols{a,j}{end+1}=counts(a)+cc;
            values{a,j}{end+1}=vv;
        end
        counts(a)=counts(a)+m;
    end
end
M=cell(na,max(dims));
for a=1:na
    for j=1:dims(a)
        if counts(a)>0
            M{a,j}=sparse(vertcat(rows{a,j}{:}),vertcat(cols{a,j}{:}), ...
                vertcat(values{a,j}{:}),N,counts(a));
        else
            M{a,j}=sparse(N,0);
        end
    end
end
assert(sum(dims.*counts)==N,'SPWs:Scalar:Completeness', ...
    'Incomplete scalar basis.');
end
