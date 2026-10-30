function potential = sympotential(cry,potential,S)
%SYMPOTENTIAL Project SOC scalar/axial local fields onto retained symmetries.
% FFT/GGA discretization can otherwise break invariance despite symmetric rho.
if iscell(potential)
    potential = symcharge(cry,potential,S);
else
    z=zeros(size(potential));
    fields=symcharge(cry,{potential,z,z,z},S);
    potential=fields{1};
end
end
