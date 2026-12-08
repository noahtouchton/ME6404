function U_opt = optimal_inputs(in1,in2)

ddlmax = in2(14,:);
ddthmax = in2(15,:);
ddxmax = in2(13,:);
l = in1(2,:);
l_off = in2(2,:);
pdl = in1(18,:);
pdphi = in1(20,:);
pdpsi = in1(21,:);
pdth = in1(19,:);
pdx = in1(17,:);
phi = in1(4,:);
psi = in1(5,:);
r1 = in2(3,:);
r2 = in2(4,:);
r3 = in2(5,:);
x = in1(1,:);
t2 = cos(phi);
t3 = cos(psi);
t4 = sin(phi);
t5 = sin(psi);
t6 = l+l_off;
t7 = 1.0./t3;
t8 = 1.0./t6;
U_opt = [-ddxmax.*tanh((ddxmax.*(pdx-pdphi.*t2.*t7.*t8+pdpsi.*t4.*t5.*t8))./r1);-ddlmax.*tanh((ddlmax.*pdl)./r2);-ddthmax.*tanh((ddthmax.*(pdth-(pdpsi.*t8.*(l.*t4.*2.0+l_off.*t4.*2.0+t3.*x.*2.0))./2.0+pdphi.*t7.*t8.*(l.*t2.*t5+l_off.*t2.*t5)))./r3)];
end
