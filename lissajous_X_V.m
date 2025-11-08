% syms A_zeta_s beta3_s  tau_s phi_s A_neta_s s_s new_s sci_s
% 
% % subcript _s stands for symbolic
% Eta_s=-(A_neta_s/beta3_s)*cos(s_s*tau_s+phi_s);
% Neta_s=A_neta_s*sin(s_s*tau_s+phi_s);
% Zeta_s=A_zeta_s*sin(new_s*tau_s+sci_s);
% 
% V=jacobian([Eta;Neta;Zeta],tau_s);          % returns[Edot;Ndot;Zdot]
% matlabFunction(V,'File', 'Vel_E_N_Z','Vars',{A_zeta_s beta3_s  tau_s phi_s A_neta_s s_s new_s sci_s});