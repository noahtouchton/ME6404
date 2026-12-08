function out1 = payload_position(in1,in2)

l = in1(2,:);
l_off = in2(2,:);
phi = in1(4,:);
psi = in1(5,:);
th = in1(3,:);
x = in1(1,:);
t2 = cos(psi);
t3 = cos(th);
t4 = sin(phi);
t5 = sin(psi);
t6 = sin(th);
t7 = l+l_off;
t8 = t2.*t4.*t7;
t9 = t8+x;
out1 = [t3.*t9-t5.*t6.*t7;t6.*t9+t3.*t5.*t7;-t2.*t7.*cos(phi)];
end
