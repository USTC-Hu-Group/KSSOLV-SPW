function [Y,ev,prof] = diag_spw_small(H,Y)
% Exact Ritz solve when a LOBPCG three-block search exceeds reduced dimension.
start=tic; n=size(Y.gpsi,1); bands=ncols(Y); V=Y; V.gpsi=eye(n);
t=tic; HV=H*V; apply_time=toc(t); h=HV.gpsi;
t=tic; [Q,D]=eig((h+h')/2); [ev,idx]=sort(real(diag(D)));
eig_time=toc(t); ev=ev(1:bands); Y.gpsi=Q(:,idx(1:bands));
prof=struct('t_total',toc(start),'t_hpsi',apply_time,'t_proj',0, ...
 't_eig',eig_time,'t_upd',0,'n_hpsi_ops',n,'n_restarts',0,'restart_dims',[]);
end
