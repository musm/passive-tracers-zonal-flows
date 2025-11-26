function varr = conditional_var_multiplemodes(u,alpha,E_v,gamma_T,c,d)

varr = zeros(size(u));
for i = 1:length(u)
    varr(i) =  2*sum(alpha^2*E_v./(gamma_T.^2 + (c*u(i) + d).^2),2);
end

end