function U_opt = optimal_inputs(in1,in2)

ddlmax = in2(11,:);
ddthmax = in2(12,:);
ddxmax = in2(10,:);
l = in1(2,:);
pdl = in1(18,:);
pdphi = in1(20,:);
pdpsi = in1(21,:);
pdth = in1(19,:);
pdx = in1(17,:);
phi = in1(4,:);
psi = in1(5,:);
r1 = in2(2,:);
r2 = in2(3,:);
r3 = in2(4,:);
x = in1(1,:);
t2 = cos(phi);
t3 = cos(psi);
t4 = sin(phi);
t5 = sin(psi);
t6 = 1.0./l;
t7 = 1.0./t3;
U_opt = [-ddxmax.*tanh((ddxmax.*(pdx-pdphi.*t2.*t6.*t7+pdpsi.*t4.*t5.*t6))./r1);-ddlmax.*tanh((ddlmax.*pdl)./r2);-ddthmax.*tanh((ddthmax.*(pdth-(pdpsi.*t6.*(l.*t4.*2.0+t3.*x.*2.0))./2.0+pdphi.*t2.*t5.*t7))./r3)];
end
