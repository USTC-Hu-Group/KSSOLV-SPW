function rho_err_report(cry,m)
reference=m.rho_1; candidate=m.rho_3;
if ~iscell(reference),reference={reference};candidate={candidate};end
labels={'charge','mx','my','mz'}; dV=cry.vol/(cry.n1*cry.n2*cry.n3);
for j=1:numel(reference)
    delta=reference{j}-candidate{j}; scale=norm(reference{j}(:));
    fprintf('Density %s: L2 %.3e, relative L2 %.3e, max %.3e, integrated abs %.3e\n', ...
        labels{j},norm(delta(:)),norm(delta(:))/max(scale,eps),max(abs(delta(:))),sum(abs(delta(:)))*dV);
end
end
