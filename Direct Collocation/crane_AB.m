function [A,B] = crane_AB(in1,g)

dl = in1(7,:);
dphi = in1(9,:);
dpsi = in1(10,:);
dth = in1(8,:);
dx = in1(6,:);
l = in1(2,:);
phi = in1(4,:);
psi = in1(5,:);
x = in1(1,:);
t2 = cos(phi);
t3 = cos(psi);
t4 = sin(phi);
t5 = sin(psi);
t6 = dth.^2;
t7 = 1.0./l;
t8 = 1.0./t3;
A = [dx;dl;dth;dphi;dpsi;0.0;0.0;0.0;t7.*t8.*(-g.*t4-dl.*dphi.*t3.*2.0+t2.*t6.*x+dphi.*dpsi.*l.*t5.*2.0+dl.*dth.*t2.*t5.*2.0+dpsi.*dth.*l.*t2.*t3.*2.0+l.*t2.*t3.*t4.*t6);t7.*(dl.*dpsi.*4.0+dl.*dth.*t4.*4.0+dth.*dx.*t3.*4.0+g.*t2.*t5.*2.0+dphi.^2.*l.*sin(psi.*2.0)+t4.*t5.*t6.*x.*2.0+dphi.*dth.*l.*t2.*1.0./t8.^2.*4.0-l.*t2.^2.*t3.*t5.*t6.*2.0).*(-1.0./2.0)];
if nargout > 1
    B = reshape([0.0,0.0,0.0,0.0,0.0,1.0,0.0,0.0,-t2.*t7.*t8,t4.*t5.*t7,0.0,0.0,0.0,0.0,0.0,0.0,1.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,1.0,t2.*t5.*t8,-t7.*(l.*t4+t3.*x)],[10,3]);
end
end
